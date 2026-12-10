#!/usr/bin/env python3
"""Compare two threshold-count rows on a circular Zoonomia tree.

Species categories:

  TF1 only: blue
  TF2 only: red
  both:     purple
  neither:  gray

Input count files should come from count_species_alignment.py with
--include-species-indices.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from plot_threshold_tree import (
    assign_layout,
    color_group_palette,
    display_label,
    draw_color_group_ring,
    normalize_label,
    parse_indices,
    parse_newick,
    polar_to_xy,
    read_counts_row,
    read_leaf_order,
    read_metadata_json,
)


MATRIX_METADATA_COLUMNS = {"chrom", "start", "end", "name", "length", "metric", "reference_species_index"}


def category_for_leaf(normalized_leaf: str, tf1_names: set[str], tf2_names: set[str]) -> str:
    in_tf1 = normalized_leaf in tf1_names
    in_tf2 = normalized_leaf in tf2_names
    if in_tf1 and in_tf2:
        return "both"
    if in_tf1:
        return "tf1_only"
    if in_tf2:
        return "tf2_only"
    return "neither"


def passing_leaf_names(row: dict[str, str], metric: str, species_map: dict[int, str]) -> set[str]:
    column = {
        "alignment": "aligned_species_indices",
        "sequence": "sequence_identity_species_indices",
    }[metric]
    if column not in row:
        raise ValueError(
            f"Counts row does not have {column!r}. "
            "Rerun count_species_alignment.py with --include-species-indices."
        )

    indices = parse_indices(row[column])
    return {normalize_label(species_map[index]) for index in indices if index in species_map}


def read_matrix_scores(path: Path, row_index: int, region_name: str | None) -> dict[str, str]:
    row = read_counts_row(path, row_index, region_name)
    return {
        normalize_label(column): value
        for column, value in row.items()
        if column not in MATRIX_METADATA_COLUMNS
    }


def write_score_report(
    output: Path,
    tf1_scores: dict[str, str],
    tf2_scores: dict[str, str],
    species_order: list[str],
    common_names: dict[str, str],
    label_style: str,
    tf1_label: str,
    tf2_label: str,
) -> None:
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["species", f"{tf1_label}_score", f"{tf2_label}_score"])
        for species in species_order:
            normalized = normalize_label(species)
            if normalized not in tf1_scores and normalized not in tf2_scores:
                continue
            writer.writerow(
                [
                    display_label(species, common_names, label_style),
                    tf1_scores.get(normalized, "NA"),
                    tf2_scores.get(normalized, "NA"),
                ]
            )


def draw_comparison_tree(
    root,
    leaves,
    tf1_names: set[str],
    tf2_names: set[str],
    output: Path,
    pdf_output: Path | None,
    title: str,
    colors: dict[str, str],
    common_names: dict[str, str],
    color_groups: dict[str, str],
    label_style: str,
    leader_lines: bool,
    color_group_ring: bool,
    color_group_ring_legend: bool,
    group_ring_linewidth: float,
    label_fontsize: float,
    highlight_linewidth: float,
    branch_linewidth: float,
    figsize: tuple[float, float],
) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    fig, ax = plt.subplots(figsize=figsize)
    ax.set_aspect("equal")
    ax.axis("off")

    def draw_node(node) -> None:
        if node.children:
            child_angles = sorted(child.angle for child in node.children)
            if child_angles[-1] - child_angles[0] > math.pi:
                child_angles = sorted((angle + math.pi) % (2 * math.pi) for angle in child_angles)
                start, end = child_angles[0] - math.pi, child_angles[-1] - math.pi
            else:
                start, end = child_angles[0], child_angles[-1]
            arc_angles = [start + (end - start) * i / 48 for i in range(49)]
            xs, ys = zip(*(polar_to_xy(node.radius, angle) for angle in arc_angles))
            ax.plot(xs, ys, color=colors["neither"], lw=branch_linewidth, solid_capstyle="round")

        for child in node.children:
            category = "neither"
            if child.is_leaf:
                category = category_for_leaf(normalize_label(child.name), tf1_names, tf2_names)
            linewidth = highlight_linewidth if category != "neither" else branch_linewidth
            x0, y0 = polar_to_xy(node.radius, child.angle)
            x1, y1 = polar_to_xy(child.radius, child.angle)
            ax.plot([x0, x1], [y0, y1], color=colors[category], lw=linewidth, solid_capstyle="round")
            draw_node(child)

    draw_node(root)

    max_radius = max(leaf.radius for leaf in leaves)
    label_radius = max_radius * 1.04
    leader_end_radius = label_radius * 0.99
    if color_group_ring:
        present_groups = [color_groups[normalize_label(leaf.name)] for leaf in leaves if normalize_label(leaf.name) in color_groups]
        group_colors = color_group_palette(present_groups)
        draw_color_group_ring(
            ax=ax,
            leaves=leaves,
            color_groups=color_groups,
            group_colors=group_colors,
            radius=max_radius * 1.012,
            linewidth=group_ring_linewidth,
        )
    else:
        group_colors = {}

    for leaf in leaves:
        normalized = normalize_label(leaf.name)
        category = category_for_leaf(normalized, tf1_names, tf2_names)
        color = colors[category]
        weight = "bold" if category != "neither" else "normal"
        linewidth = highlight_linewidth if category != "neither" else branch_linewidth

        if leader_lines:
            x0, y0 = polar_to_xy(leaf.radius, leaf.angle)
            x1, y1 = polar_to_xy(leader_end_radius, leaf.angle)
            ax.plot([x0, x1], [y0, y1], color=color, lw=linewidth, linestyle=(0, (1, 3)))

        x, y = polar_to_xy(label_radius, leaf.angle)
        rotation = math.degrees(leaf.angle)
        ha = "left"
        if 90 < rotation < 270:
            rotation += 180
            ha = "right"
        ax.text(
            x,
            y,
            display_label(leaf.name, common_names, label_style),
            rotation=rotation,
            rotation_mode="anchor",
            ha=ha,
            va="center",
            fontsize=label_fontsize,
            fontweight=weight,
            color=color,
        )

    ax.set_title(title, fontsize=13, pad=20)
    category_legend = [
        Line2D([0], [0], color=colors["tf1_only"], lw=highlight_linewidth, label="TF1 only"),
        Line2D([0], [0], color=colors["tf2_only"], lw=highlight_linewidth, label="TF2 only"),
        Line2D([0], [0], color=colors["both"], lw=highlight_linewidth, label="both"),
        Line2D([0], [0], color=colors["neither"], lw=branch_linewidth, label="neither"),
    ]
    first_legend = ax.legend(handles=category_legend, loc="lower right", frameon=False)
    ax.add_artist(first_legend)
    if color_group_ring and color_group_ring_legend:
        group_handles = [Patch(facecolor=color, edgecolor="none", label=group) for group, color in group_colors.items()]
        ax.legend(handles=group_handles, loc="lower left", frameon=False, fontsize=7, ncol=2)

    fig.savefig(output, bbox_inches="tight", dpi=300)
    if pdf_output is not None:
        fig.savefig(pdf_output, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare two counts TSV rows on a circular Zoonomia tree.")
    parser.add_argument("tree", type=Path, help="Newick tree with species tip labels")
    parser.add_argument("tf1_counts", type=Path)
    parser.add_argument("tf2_counts", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--metadata-json", type=Path, required=True)
    parser.add_argument("--tf1-row", type=int, default=0)
    parser.add_argument("--tf2-row", type=int, default=0)
    parser.add_argument("--tf1-region-name")
    parser.add_argument("--tf2-region-name")
    parser.add_argument("--tf1-label", default="TF1")
    parser.add_argument("--tf2-label", default="TF2")
    parser.add_argument("--metric", choices=["alignment", "sequence"], default="sequence")
    parser.add_argument("--pdf-output", type=Path, help="Optional additional vector PDF output")
    parser.add_argument("--report-output", type=Path, help="Optional TSV report: species, TF1 score, TF2 score")
    parser.add_argument("--tf1-matrix", type=Path, help="Matrix TSV from count_species_alignment.py for TF1")
    parser.add_argument("--tf2-matrix", type=Path, help="Matrix TSV from count_species_alignment.py for TF2")
    parser.add_argument("--leaf-order", type=Path, help="Optional leaf order override")
    parser.add_argument("--label-style", choices=["scientific", "common", "both"], default="common")
    parser.add_argument(
        "--leader-lines",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Draw dotted radial leader lines from terminal branches to labels. Enabled by default.",
    )
    parser.add_argument("--color-group-ring", action="store_true")
    parser.add_argument("--color-group-ring-legend", action="store_true")
    parser.add_argument("--tf1-color", default="#0057b8")
    parser.add_argument("--tf2-color", default="#d62728")
    parser.add_argument("--both-color", default="#7b2cbf")
    parser.add_argument("--neither-color", default="#b8b8b8")
    parser.add_argument("--label-fontsize", type=float, default=5.0)
    parser.add_argument("--highlight-linewidth", type=float, default=1.8)
    parser.add_argument("--branch-linewidth", type=float, default=0.55)
    parser.add_argument("--group-ring-linewidth", type=float, default=5.0)
    parser.add_argument("--figsize", default="12,12", help="Figure size in inches as width,height")
    args = parser.parse_args()

    species_map, json_leaf_order, common_names, color_groups = read_metadata_json(args.metadata_json)
    root = parse_newick(args.tree.read_text())
    leaf_order = read_leaf_order(args.leaf_order) if args.leaf_order else json_leaf_order
    leaves = assign_layout(root, leaf_order=leaf_order)

    tf1_row = read_counts_row(args.tf1_counts, args.tf1_row, args.tf1_region_name)
    tf2_row = read_counts_row(args.tf2_counts, args.tf2_row, args.tf2_region_name)
    tf1_names = passing_leaf_names(tf1_row, args.metric, species_map)
    tf2_names = passing_leaf_names(tf2_row, args.metric, species_map)

    if args.report_output:
        if args.tf1_matrix is None or args.tf2_matrix is None:
            raise ValueError("--report-output requires --tf1-matrix and --tf2-matrix score matrix TSVs")
        tf1_scores = read_matrix_scores(args.tf1_matrix, args.tf1_row, args.tf1_region_name)
        tf2_scores = read_matrix_scores(args.tf2_matrix, args.tf2_row, args.tf2_region_name)
        write_score_report(
            output=args.report_output,
            tf1_scores=tf1_scores,
            tf2_scores=tf2_scores,
            species_order=json_leaf_order,
            common_names=common_names,
            label_style=args.label_style,
            tf1_label=args.tf1_label,
            tf2_label=args.tf2_label,
        )

    tree_leaf_names = {normalize_label(leaf.name) for leaf in leaves}
    missing = sorted((tf1_names | tf2_names) - tree_leaf_names)
    if missing:
        print(f"Warning: {len(missing)} passing species labels were not found in the tree")

    colors = {
        "tf1_only": args.tf1_color,
        "tf2_only": args.tf2_color,
        "both": args.both_color,
        "neither": args.neither_color,
    }
    width, height = (float(value) for value in args.figsize.split(",", 1))
    title = f"{args.tf1_label} vs {args.tf2_label} - {args.metric}"

    draw_comparison_tree(
        root=root,
        leaves=leaves,
        tf1_names=tf1_names,
        tf2_names=tf2_names,
        output=args.output,
        pdf_output=args.pdf_output,
        title=title,
        colors=colors,
        common_names=common_names,
        color_groups=color_groups,
        label_style=args.label_style,
        leader_lines=args.leader_lines,
        color_group_ring=args.color_group_ring,
        color_group_ring_legend=args.color_group_ring_legend,
        group_ring_linewidth=args.group_ring_linewidth,
        label_fontsize=args.label_fontsize,
        highlight_linewidth=args.highlight_linewidth,
        branch_linewidth=args.branch_linewidth,
        figsize=(width, height),
    )


if __name__ == "__main__":
    main()
