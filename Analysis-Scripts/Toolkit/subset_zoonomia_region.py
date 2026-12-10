#!/usr/bin/env python3
"""Extract one genomic region from the Zoonomia alignment HDF5.

The observed layout is:

  /chrN/seq     uint8 matrix with shape (species, genomic_position)
  /chrN/phyloP  float32 vector with shape (genomic_position,)

Coordinates are 1-based closed on input, matching normal genome-browser
notation, and converted to 0-based half-open slices for HDF5.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py


def parse_region(region: str) -> tuple[str, int, int]:
    chrom, interval = region.replace(",", "").split(":", 1)
    start_s, end_s = interval.split("-", 1)
    start = int(start_s)
    end = int(end_s)
    if start < 1 or end < start:
        raise ValueError("Region must look like chr17:7560000-7565000 with 1-based closed coordinates")
    return chrom, start, end


def copy_attrs(src: h5py.Group | h5py.Dataset, dst: h5py.Group | h5py.Dataset) -> None:
    for key, value in src.attrs.items():
        dst.attrs[key] = value


def extract_region(input_h5: Path, output_h5: Path, region: str) -> None:
    chrom, start_1based, end_1based = parse_region(region)
    start0 = start_1based - 1
    end0 = end_1based

    with h5py.File(input_h5, "r") as src, h5py.File(output_h5, "w") as dst:
        if chrom not in src:
            available = ", ".join(list(src.keys())[:8])
            raise KeyError(f"{chrom!r} not found. First available groups: {available}")

        src_group = src[chrom]
        seq = src_group["seq"]
        phylop = src_group["phyloP"]

        chrom_len = int(src_group.attrs.get("length", seq.shape[1]))
        if end0 > chrom_len:
            raise ValueError(f"{region} extends past {chrom} length {chrom_len}")

        copy_attrs(src, dst)
        dst.attrs["source_h5"] = str(input_h5)
        dst.attrs["region"] = region
        dst.attrs["chrom"] = chrom
        dst.attrs["start_1based"] = start_1based
        dst.attrs["end_1based"] = end_1based
        dst.attrs["start0"] = start0
        dst.attrs["end0"] = end0

        out_group = dst.create_group(chrom)
        copy_attrs(src_group, out_group)
        out_group.attrs["region"] = region
        out_group.attrs["start_1based"] = start_1based
        out_group.attrs["end_1based"] = end_1based

        seq_out = out_group.create_dataset(
            "seq",
            data=seq[:, start0:end0],
            compression="gzip",
            compression_opts=4,
            shuffle=True,
        )
        copy_attrs(seq, seq_out)

        phylop_out = out_group.create_dataset(
            "phyloP",
            data=phylop[start0:end0],
            compression="gzip",
            compression_opts=4,
            shuffle=True,
        )
        copy_attrs(phylop, phylop_out)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_h5", type=Path)
    parser.add_argument("output_h5", type=Path)
    parser.add_argument("--region", required=True, help="Genome-browser style region, e.g. chr17:7560000-7565000")
    args = parser.parse_args()

    extract_region(args.input_h5, args.output_h5, args.region)


if __name__ == "__main__":
    main()
