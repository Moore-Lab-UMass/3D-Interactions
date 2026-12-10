#!/usr/bin/env python3
"""Extract a rectangular slice from one HDF5 dataset into a small HDF5 file.

This is intentionally generic. Run tools/inspect_h5.py first, then provide:

  --dataset /path/to/dataset
  --axis genomic_axis_index
  --start start_column_or_base_offset
  --end end_column_or_base_offset

All non-genomic dimensions are copied in full by default. For a 2D alignment
matrix shaped like (species, alignment_columns), use --axis 1.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import h5py


def copy_root_attrs(src: h5py.File, dst: h5py.File) -> None:
    for key, value in src.attrs.items():
        dst.attrs[key] = value


def copy_attrs(src: h5py.Dataset, dst: h5py.Dataset) -> None:
    for key, value in src.attrs.items():
        dst.attrs[key] = value


def parse_json_index(value: str | None) -> Any:
    if not value:
        return None
    return json.loads(value)


def build_selection(ndim: int, axis: int, start: int, end: int, fixed: Any = None) -> tuple[Any, ...]:
    selection: list[Any] = [slice(None)] * ndim
    selection[axis] = slice(start, end)

    if fixed:
        for raw_axis, raw_index in fixed.items():
            selection[int(raw_axis)] = raw_index

    return tuple(selection)


def subset_dataset(
    src_path: Path,
    dst_path: Path,
    dataset_name: str,
    axis: int,
    start: int,
    end: int,
    fixed: Any = None,
) -> None:
    with h5py.File(src_path, "r") as src, h5py.File(dst_path, "w") as dst:
        source = src[dataset_name]
        if not isinstance(source, h5py.Dataset):
            raise TypeError(f"{dataset_name!r} is not a dataset")

        if axis < 0:
            axis += source.ndim
        if axis < 0 or axis >= source.ndim:
            raise ValueError(f"axis must be in [0, {source.ndim - 1}], got {axis}")
        if start < 0 or end <= start or end > source.shape[axis]:
            raise ValueError(f"bad interval [{start}, {end}) for axis length {source.shape[axis]}")

        selection = build_selection(source.ndim, axis, start, end, fixed)
        data = source[selection]

        copy_root_attrs(src, dst)
        dst.attrs["source_h5"] = str(src_path)
        dst.attrs["source_dataset"] = dataset_name
        dst.attrs["source_axis"] = axis
        dst.attrs["source_start"] = start
        dst.attrs["source_end"] = end

        out = dst.create_dataset(
            "alignment",
            data=data,
            compression="gzip",
            compression_opts=4,
            shuffle=True,
        )
        copy_attrs(source, out)
        out.attrs["source_dataset"] = dataset_name
        out.attrs["source_selection"] = repr(selection)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_h5", type=Path)
    parser.add_argument("output_h5", type=Path)
    parser.add_argument("--dataset", required=True, help="HDF5 dataset path, e.g. /chr17/alignment")
    parser.add_argument("--axis", type=int, required=True, help="Axis containing genomic/alignment columns")
    parser.add_argument("--start", type=int, required=True, help="0-based inclusive start on that axis")
    parser.add_argument("--end", type=int, required=True, help="0-based exclusive end on that axis")
    parser.add_argument(
        "--fixed",
        help='Optional JSON mapping of axis to fixed index, e.g. \'{"0": 16}\' for chr index in a 3D array',
    )
    args = parser.parse_args()

    subset_dataset(
        src_path=args.input_h5,
        dst_path=args.output_h5,
        dataset_name=args.dataset,
        axis=args.axis,
        start=args.start,
        end=args.end,
        fixed=parse_json_index(args.fixed),
    )


if __name__ == "__main__":
    main()
