#!/usr/bin/env python3
"""Summarize uint8 sequence codes in Zoonomia HDF5 regions.

Use this on the remote server to learn which integer codes occur in /chr*/seq,
especially after an encoding update that distinguishes gaps, blanks, and bases.
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
from typing import Any, Iterable


def parse_region(region: str) -> tuple[str, int, int]:
    chrom, interval = region.replace(",", "").split(":", 1)
    start_s, end_s = interval.split("-", 1)
    start = int(start_s)
    end = int(end_s)
    if start < 1 or end < start:
        raise ValueError("Region must look like chr17:7560000-7565000 with 1-based closed coordinates")
    return chrom, start - 1, end


def read_bed(path: Path) -> Iterable[tuple[str, int, int, str]]:
    with path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line or line.startswith("#") or line.startswith("track ") or line.startswith("browser "):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{line_number}: BED line has fewer than 3 columns")
            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            name = fields[3] if len(fields) >= 4 else f"{chrom}:{start}-{end}"
            yield chrom, start, end, name


def resolve_chrom(h5: Any, chrom: str) -> str | None:
    if chrom in h5:
        return chrom
    if chrom.startswith("chr") and chrom[3:] in h5:
        return chrom[3:]
    with_chr = f"chr{chrom}"
    if with_chr in h5:
        return with_chr
    return None


def code_counts_for_slice(seq: Any, start: int, end: int, chunk_size: int) -> Counter[int]:
    import numpy as np

    if end > seq.shape[1]:
        raise ValueError(f"interval end {end} exceeds chromosome length {seq.shape[1]}")

    counts: Counter[int] = Counter()
    for chunk_start in range(start, end, chunk_size):
        chunk_end = min(chunk_start + chunk_size, end)
        values, value_counts = np.unique(seq[:, chunk_start:chunk_end], return_counts=True)
        counts.update({int(value): int(count) for value, count in zip(values, value_counts)})
    return counts


def print_counts(label: str, counts: Counter[int]) -> None:
    total = sum(counts.values())
    print(f"# {label}")
    print("code\tcount\tfraction")
    for code, count in sorted(counts.items()):
        print(f"{code}\t{count}\t{count / total:.6g}")
    print()


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect integer sequence-code frequencies in HDF5 regions.")
    parser.add_argument("h5", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--region", help="1-based closed region, e.g. chr17:7560000-7565000")
    group.add_argument("--bed", type=Path, help="BED file with 0-based half-open intervals")
    parser.add_argument("--chunk-size", type=int, default=100_000)
    parser.add_argument("--combined", action="store_true", help="For BED input, print one combined summary")
    args = parser.parse_args()

    import h5py

    with h5py.File(args.h5, "r") as h5:
        if args.region:
            chrom, start, end = parse_region(args.region)
            h5_chrom = resolve_chrom(h5, chrom)
            if h5_chrom is None:
                raise KeyError(f"chromosome {chrom!r} not found in HDF5")
            counts = code_counts_for_slice(h5[f"{h5_chrom}/seq"], start, end, args.chunk_size)
            print_counts(f"{chrom}:{start + 1}-{end}", counts)
            return

        combined_counts: Counter[int] = Counter()
        for chrom, start, end, name in read_bed(args.bed):
            h5_chrom = resolve_chrom(h5, chrom)
            if h5_chrom is None:
                raise KeyError(f"chromosome {chrom!r} not found in HDF5")
            counts = code_counts_for_slice(h5[f"{h5_chrom}/seq"], start, end, args.chunk_size)
            combined_counts.update(counts)
            if not args.combined:
                print_counts(name, counts)

        if args.combined:
            print_counts(str(args.bed), combined_counts)


if __name__ == "__main__":
    main()
