#!/usr/bin/env python3
"""Plot threshold-passing species on a circular Newick dendrogram.

This consumes output from count_species_alignment.py run with
--include-species-indices. The tree tip labels are matched through a species
map, or by tree leaf order if no map is supplied.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable


@dataclass
class Node:
    name: str = ""
    length: float | None = None
    children: list["Node"] = field(default_factory=list)
    parent: "Node | None" = None
    radius: float = 0.0
    angle: float = 0.0

    @property
    def is_leaf(self) -> bool:
        return not self.children


def tokenize_newick(text: str) -> list[str]:
    return re.findall(r"\(|\)|,|:|;|[^\s(),:;]+", text)


def parse_newick(text: str) -> Node:
    tokens = tokenize_newick(text)
    pos = 0

    def parse_subtree() -> Node:
        nonlocal pos
        node = Node()
        if tokens[pos] == "(":
            pos += 1
            while True:
                child = parse_subtree()
                child.parent = node
                node.children.append(child)
                if tokens[pos] == ",":
                    pos += 1
                    continue
                if tokens[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"unexpected token while parsing children: {tokens[pos]!r}")

        if pos < len(tokens) and tokens[pos] not in {",", ")", ":", ";"}:
            node.name = tokens[pos].strip("'\"")
            pos += 1
        if pos < len(tokens) and tokens[pos] == ":":
            pos += 1
            node.length = float(tokens[pos])
            pos += 1
        return node

    root = parse_subtree()
    if pos < len(tokens) and tokens[pos] == ";":
        pos += 1
    if pos != len(tokens):
        raise ValueError(f"unexpected trailing Newick tokens: {tokens[pos:pos + 5]}")
    return root


def iter_leaves(node: Node) -> Iterable[Node]:
    if node.is_leaf:
        yield node
    else:
        for child in node.children:
            yield from iter_leaves(child)


def assign_layout(root: Node, leaf_order: list[str] | None = None) -> list[Node]:
    leaves = list(iter_leaves(root))
    if leaf_order is not None:
        order_index = {normalize_label(label): i for i, label in enumerate(leaf_order)}
        missing = [leaf.name for leaf in leaves if normalize_label(leaf.name) not in order_index]
        if missing:
            raise ValueError(f"--leaf-order is missing {len(missing)} tree leaves, first few: {missing[:10]}")
        leaves = sorted(leaves, key=lambda leaf: order_index[normalize_label(leaf.name)])

    for i, leaf in enumerate(leaves):
        leaf.angle = (2 * math.pi * i) / len(leaves)

    def set_radius(node: Node, radius: float) -> None:
        node.radius = radius
        for child in node.children:
            step = child.length if child.length is not None else 1.0
            set_radius(child, radius + step)

    def set_internal_angles(node: Node) -> float:
        if node.is_leaf:
            return node.angle
        child_angles = [set_internal_angles(child) for child in node.children]
        node.angle = circular_mean(child_angles)
        return node.angle

    set_radius(root, 0.0)
    set_internal_angles(root)
    return leaves


def circular_mean(angles: list[float]) -> float:
    y = sum(math.sin(angle) for angle in angles)
    x = sum(math.cos(angle) for angle in angles)
    return math.atan2(y, x) % (2 * math.pi)


def polar_to_xy(radius: float, angle: float) -> tuple[float, float]:
    return radius * math.cos(angle), radius * math.sin(angle)


def normalize_label(label: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", label.lower())


def read_species_map(path: Path | None, leaves: list[Node], append_human: bool) -> dict[int, str]:
    if path is None:
        return {i: leaf.name for i, leaf in enumerate(leaves)}

    with path.open() as handle:
        sample = handle.readline()
        handle.seek(0)
        has_header = any(name in sample.lower().split() for name in ["index", "species", "name", "label"])
        if has_header:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise ValueError("empty species map")
            label_col = first_present(reader.fieldnames, ["species", "name", "label", "tree_label"])
            try:
                index_col = first_present(reader.fieldnames, ["index", "species_index", "row", "row_index"])
            except ValueError:
                rows = list(reader)
                mapping = {i: row[label_col] for i, row in enumerate(rows)}
            else:
                mapping = {int(row[index_col]): row[label_col] for row in reader}
            if append_human and "Homo_sapiens" not in set(mapping.values()):
                mapping[max(mapping) + 1 if mapping else 0] = "Homo_sapiens"
            return mapping

        mapping = {}
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 1 or not fields[0]:
                raise ValueError(f"{path}:{line_number}: expected at least one tab-separated column")
            try:
                index = int(fields[0])
            except ValueError:
                # Zoonomia metadata format: species, common_name, order.
                index = line_number - 1
                label = fields[0]
            else:
                if len(fields) < 2:
                    raise ValueError(f"{path}:{line_number}: indexed map needs index and species columns")
                label = fields[1]
            mapping[index] = label
        if append_human and "Homo_sapiens" not in set(mapping.values()):
            mapping[max(mapping) + 1 if mapping else 0] = "Homo_sapiens"
        return mapping


def first_present(fieldnames: list[str], candidates: list[str]) -> str:
    lowered = {field.lower(): field for field in fieldnames}
    for candidate in candidates:
        if candidate in lowered:
            return lowered[candidate]
    raise ValueError(f"could not find any of {candidates} in columns {fieldnames}")


def read_counts_row(path: Path, row_index: int | None, region_name: str | None) -> dict[str, str]:
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"{path} has no data rows")
    if region_name is not None:
        matches = [row for row in rows if row.get("name") == region_name]
        if not matches:
            raise ValueError(f"no row with name={region_name!r}")
        if len(matches) > 1:
            raise ValueError(f"multiple rows with name={region_name!r}; use --row instead")
        return matches[0]
    return rows[row_index or 0]


def parse_indices(raw: str) -> set[int]:
    return {int(item) for item in raw.split(",") if item.strip()}


def read_leaf_order(path: Path) -> list[str]:
    with path.open() as handle:
        first = handle.readline()
        handle.seek(0)
        fields = first.rstrip("\n").split("\t")
        if "species" in [field.lower() for field in fields]:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise ValueError(f"{path} is empty")
            species_col = first_present(reader.fieldnames, ["species", "name", "label", "tree_label"])
            return [row[species_col] for row in reader]
        return [line.rstrip("\n").split("\t")[0] for line in handle if line.strip()]


def read_common_name_map(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}

    common_names: dict[str, str] = {}
    with path.open() as handle:
        first = handle.readline()
        handle.seek(0)
        fields = first.rstrip("\n").split("\t")
        has_header = any(field.lower() in {"species", "common_name", "common", "name"} for field in fields)
        if has_header:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None:
                raise ValueError(f"{path} is empty")
            species_col = first_present(reader.fieldnames, ["species", "scientific_name", "label", "tree_label"])
            common_col = first_present(reader.fieldnames, ["common_name", "common", "name"])
            for row in reader:
                common_names[normalize_label(row[species_col])] = row[common_col].replace("-", " ")
            return common_names

        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"{path}:{line_number}: expected species and common-name columns")
            common_names[normalize_label(fields[0])] = fields[1].replace("-", " ")
    common_names[normalize_label("Homo_sapiens")] = common_names.get(normalize_label("Homo_sapiens"), "Human")
    common_names[normalize_label("Pan_paniscus")] = common_names.get(normalize_label("Pan_paniscus"), "Bonobo")
    common_names[normalize_label("Macaca_mulatta")] = common_names.get(
        normalize_label("Macaca_mulatta"), "Rhesus Macaque"
    )
    return common_names


def read_metadata_json(path: Path) -> tuple[dict[int, str], list[str], dict[str, str], dict[str, str]]:
    records = json.loads(path.read_text())
    if not isinstance(records, list):
        raise ValueError(f"{path} must contain a JSON list of species metadata records")

    sorted_records = sorted(records, key=lambda record: int(record["rank"]))
    species_map: dict[int, str] = {}
    leaf_order: list[str] = []
    common_names: dict[str, str] = {}
    color_groups: dict[str, str] = {}
    for expected_index, record in enumerate(sorted_records):
        rank = int(record["rank"])
        if rank != expected_index + 1:
            raise ValueError(f"{path}: expected contiguous 1-based rank, got rank={rank} at row {expected_index + 1}")
        species = record["species"]
        species_map[expected_index] = species
        leaf_order.append(species)
        if record.get("common_name"):
            common_names[normalize_label(species)] = str(record["common_name"]).replace("-", " ")
        if record.get("color_group"):
            color_groups[normalize_label(species)] = str(record["color_group"])
    return species_map, leaf_order, common_names, color_groups


def color_group_palette(groups: list[str]) -> dict[str, str]:
    palette = [
        "#1f77b4",
        "#ff7f0e",
        "#2ca02c",
        "#d62728",
        "#9467bd",
        "#8c564b",
        "#e377c2",
        "#7f7f7f",
        "#bcbd22",
        "#17becf",
        "#3366cc",
        "#dc3912",
        "#109618",
        "#990099",
        "#0099c6",
        "#dd4477",
        "#66aa00",
        "#b82e2e",
        "#316395",
        "#994499",
        "#22aa99",
        "#aaaa11",
        "#6633cc",
        "#e67300",
    ]
    return {group: palette[i % len(palette)] for i, group in enumerate(sorted(set(groups)))}


def draw_color_group_ring(
    ax,
    leaves: list[Node],
    color_groups: dict[str, str],
    group_colors: dict[str, str],
    radius: float,
    linewidth: float,
) -> None:
    n_leaves = len(leaves)
    half_step = math.pi / n_leaves
    for leaf in leaves:
        group = color_groups.get(normalize_label(leaf.name))
        if not group:
            continue
        start = leaf.angle - half_step * 0.86
        end = leaf.angle + half_step * 0.86
        arc_angles = [start + (end - start) * i / 8 for i in range(9)]
        xs, ys = zip(*(polar_to_xy(radius, angle) for angle in arc_angles))
        ax.plot(xs, ys, color=group_colors[group], lw=linewidth, solid_capstyle="butt")


def display_label(scientific_name: str, common_names: dict[str, str], label_style: str) -> str:
    scientific = scientific_name.replace("_", " ")
    common = common_names.get(normalize_label(scientific_name))
    if label_style == "scientific" or not common:
        return scientific
    if label_style == "common":
        return common
    if label_style == "both":
        return f"{common} ({scientific})"
    raise ValueError(f"unknown label style: {label_style}")


def draw_tree(
    root: Node,
    leaves: list[Node],
    passing_leaf_names: set[str],
    output: Path,
    pdf_output: Path | None,
    title: str,
    pass_color: str,
    fail_color: str,
    branch_color: str,
    common_names: dict[str, str],
    color_groups: dict[str, str],
    label_style: str,
    leader_lines: bool,
    color_group_ring: bool,
    color_group_ring_legend: bool,
    group_ring_linewidth: float,
    label_fontsize: float,
    pass_linewidth: float,
    branch_linewidth: float,
    figsize: tuple[float, float],
) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    fig, ax = plt.subplots(figsize=figsize)
    ax.set_aspect("equal")
    ax.axis("off")

    def draw_node(node: Node) -> None:
        if node.children:
            child_angles = sorted(child.angle for child in node.children)
            if child_angles[-1] - child_angles[0] > math.pi:
                child_angles = sorted((angle + math.pi) % (2 * math.pi) for angle in child_angles)
                start, end = child_angles[0] - math.pi, child_angles[-1] - math.pi
            else:
                start, end = child_angles[0], child_angles[-1]
            arc_angles = [start + (end - start) * i / 48 for i in range(49)]
            xs, ys = zip(*(polar_to_xy(node.radius, angle) for angle in arc_angles))
            ax.plot(xs, ys, color=branch_color, lw=branch_linewidth, solid_capstyle="round")

        for child in node.children:
            child_is_passing = child.is_leaf and normalize_label(child.name) in passing_leaf_names
            color = pass_color if child_is_passing else branch_color
            x0, y0 = polar_to_xy(node.radius, child.angle)
            x1, y1 = polar_to_xy(child.radius, child.angle)
            linewidth = pass_linewidth if child_is_passing else branch_linewidth
            ax.plot([x0, x1], [y0, y1], color=color, lw=linewidth, solid_capstyle="round")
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
        is_passing = normalized in passing_leaf_names
        color = pass_color if is_passing else fail_color
        weight = "bold" if is_passing else "normal"
        line_width = pass_linewidth if is_passing else branch_linewidth

        if leader_lines:
            x0, y0 = polar_to_xy(leaf.radius, leaf.angle)
            x1, y1 = polar_to_xy(leader_end_radius, leaf.angle)
            ax.plot(
                [x0, x1],
                [y0, y1],
                color=color,
                lw=line_width,
                linestyle=(0, (1, 3)),
                solid_capstyle="round",
            )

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
    legend = [
        Line2D([0], [0], color=pass_color, lw=pass_linewidth, label="meets threshold"),
        Line2D([0], [0], color=fail_color, lw=branch_linewidth, label="does not meet threshold"),
    ]
    first_legend = ax.legend(handles=legend, loc="lower right", frameon=False)
    ax.add_artist(first_legend)
    if color_group_ring and color_group_ring_legend:
        group_handles = [Patch(facecolor=color, edgecolor="none", label=group) for group, color in group_colors.items()]
        ax.legend(handles=group_handles, loc="lower left", frameon=False, fontsize=7, ncol=2)
    fig.savefig(output, bbox_inches="tight", dpi=300)
    if pdf_output is not None:
        fig.savefig(pdf_output, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Color a circular Newick tree from threshold-count TSV output.")
    parser.add_argument("tree", type=Path, help="Newick tree with species tip labels")
    parser.add_argument("counts_tsv", type=Path, help="Output from count_species_alignment.py")
    parser.add_argument("output", type=Path, help="Output image path, e.g. tree.png or tree.pdf")
    parser.add_argument(
        "--pdf-output",
        type=Path,
        help="Optional additional vector PDF output for figure editing.",
    )
    parser.add_argument(
        "--species-map",
        type=Path,
        help=(
            "TSV species map. Accepted forms: index<TAB>species_label; headered index/species; "
            "or Zoonomia metadata species<TAB>common_name<TAB>order."
        ),
    )
    parser.add_argument(
        "--append-human",
        action="store_true",
        help="Append Homo_sapiens after the final species-map row if missing, matching the provided metadata file.",
    )
    parser.add_argument(
        "--leaf-order",
        type=Path,
        help="Optional species order file, e.g. species_tree_order.txt from plot_zoonomia_tree_final.R.",
    )
    parser.add_argument(
        "--h5-species-order",
        type=Path,
        help=(
            "Species order file whose row order matches H5 species indices. "
            "Also used as --leaf-order unless --leaf-order is provided. "
            "Use species_tree_order.txt here if it came from plot_zoonomia_tree_final.R."
        ),
    )
    parser.add_argument(
        "--metadata-json",
        type=Path,
        help=(
            "Species metadata JSON containing rank/species/common_name. "
            "This replaces --h5-species-order and --common-name-metadata for metadata tasks."
        ),
    )
    parser.add_argument(
        "--common-name-metadata",
        type=Path,
        help="Metadata TSV containing species and common-name columns, e.g. 241-mammals-metadata.txt.",
    )
    parser.add_argument(
        "--label-style",
        choices=["scientific", "common", "both"],
        default="scientific",
        help="Tip label style. Use --metadata-json or --common-name-metadata for common or both.",
    )
    parser.add_argument(
        "--leader-lines",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Draw dotted radial leader lines from terminal branches to labels. Enabled by default.",
    )
    parser.add_argument(
        "--color-group-ring",
        action="store_true",
        help="Draw an outer colored ring using the color_group field from --metadata-json.",
    )
    parser.add_argument(
        "--color-group-ring-legend",
        action="store_true",
        help="Add a legend for the color_group outer ring.",
    )
    parser.add_argument("--metric", choices=["alignment", "sequence"], default="sequence")
    parser.add_argument("--row", type=int, default=0, help="0-based row in counts TSV to plot")
    parser.add_argument("--region-name", help="Use the row whose BED name column matches this value")
    parser.add_argument("--pass-color", default="#0057b8")
    parser.add_argument("--fail-color", default="#b8b8b8")
    parser.add_argument("--branch-color", default="#d6d6d6")
    parser.add_argument("--label-fontsize", type=float, default=5.0)
    parser.add_argument("--pass-linewidth", type=float, default=1.8)
    parser.add_argument("--branch-linewidth", type=float, default=0.55)
    parser.add_argument("--group-ring-linewidth", type=float, default=5.0)
    parser.add_argument("--figsize", default="12,12", help="Figure size in inches as width,height")
    args = parser.parse_args()

    root = parse_newick(args.tree.read_text())
    if args.metadata_json:
        species_map, json_leaf_order, json_common_names, color_groups = read_metadata_json(args.metadata_json)
        leaf_order = read_leaf_order(args.leaf_order) if args.leaf_order else json_leaf_order
        common_names = json_common_names
        leaves = assign_layout(root, leaf_order=leaf_order)
    else:
        species_map_path = args.species_map or args.h5_species_order
        leaf_order_path = args.leaf_order or args.h5_species_order
        leaf_order = read_leaf_order(leaf_order_path) if leaf_order_path else None
        leaves = assign_layout(root, leaf_order=leaf_order)
        species_map = read_species_map(species_map_path, leaves, append_human=args.append_human)
        common_names = read_common_name_map(args.common_name_metadata)
        color_groups = {}
    row = read_counts_row(args.counts_tsv, args.row, args.region_name)

    column = {
        "alignment": "aligned_species_indices",
        "sequence": "sequence_identity_species_indices",
    }[args.metric]
    if column not in row:
        raise ValueError(
            f"{args.counts_tsv} does not have {column!r}. "
            "Rerun count_species_alignment.py with --include-species-indices."
        )

    passing_indices = parse_indices(row[column])
    index_to_tree_label = {index: normalize_label(label) for index, label in species_map.items()}
    passing_leaf_names = {index_to_tree_label[index] for index in passing_indices if index in index_to_tree_label}
    tree_leaf_names = {normalize_label(leaf.name) for leaf in leaves}
    missing = sorted(passing_leaf_names - tree_leaf_names)
    if missing:
        print(f"Warning: {len(missing)} passing species labels were not found in the tree")

    region = row.get("name", ".")
    if region == ".":
        region = f"{row.get('chrom', '')}:{row.get('start', '')}-{row.get('end', '')}"
    threshold = row.get("min_fraction", "?")
    title = f"{region} - {args.metric} >= {threshold}"
    width, height = (float(value) for value in args.figsize.split(",", 1))

    draw_tree(
        root=root,
        leaves=leaves,
        passing_leaf_names=passing_leaf_names,
        output=args.output,
        pdf_output=args.pdf_output,
        title=title,
        pass_color=args.pass_color,
        fail_color=args.fail_color,
        branch_color=args.branch_color,
        common_names=common_names,
        color_groups=color_groups,
        label_style=args.label_style,
        leader_lines=args.leader_lines,
        color_group_ring=args.color_group_ring,
        color_group_ring_legend=args.color_group_ring_legend,
        group_ring_linewidth=args.group_ring_linewidth,
        label_fontsize=args.label_fontsize,
        pass_linewidth=args.pass_linewidth,
        branch_linewidth=args.branch_linewidth,
        figsize=(width, height),
    )


if __name__ == "__main__":
    main()
