#!/usr/bin/env python3
"""Check overlap between a Newick tree and a Zoonomia species metadata/map file."""

from __future__ import annotations

import argparse
from pathlib import Path

from plot_threshold_tree import assign_layout, normalize_label, parse_newick, read_metadata_json, read_species_map


def main() -> None:
    parser = argparse.ArgumentParser(description="Check species-map labels against Newick tree leaves.")
    parser.add_argument("tree", type=Path)
    parser.add_argument("species_map", type=Path)
    parser.add_argument("--append-human", action="store_true")
    parser.add_argument("--metadata-json", action="store_true", help="Interpret species_map as species_metadata.json")
    args = parser.parse_args()

    root = parse_newick(args.tree.read_text())
    leaves = assign_layout(root)
    if args.metadata_json:
        mapping, _, _, _ = read_metadata_json(args.species_map)
    else:
        mapping = read_species_map(args.species_map, leaves, append_human=args.append_human)

    tree_labels = {normalize_label(leaf.name): leaf.name for leaf in leaves}
    mapped_labels = {normalize_label(label): label for label in mapping.values()}
    missing_from_tree = sorted(mapped_labels[key] for key in mapped_labels.keys() - tree_labels.keys())
    missing_from_map = sorted(tree_labels[key] for key in tree_labels.keys() - mapped_labels.keys())

    print(f"tree leaves: {len(leaves)}")
    print(f"mapped species: {len(mapping)}")
    print(f"matched labels: {len(set(tree_labels) & set(mapped_labels))}")
    print(f"missing from tree: {len(missing_from_tree)}")
    for label in missing_from_tree[:20]:
        print(f"  map_only: {label}")
    print(f"missing from map: {len(missing_from_map)}")
    for label in missing_from_map[:20]:
        print(f"  tree_only: {label}")

    print("\nfirst 10 mapped indices:")
    for index in sorted(mapping)[:10]:
        print(f"  {index}\t{mapping[index]}")
    print("\nlast 10 mapped indices:")
    for index in sorted(mapping)[-10:]:
        print(f"  {index}\t{mapping[index]}")


if __name__ == "__main__":
    main()
