#!/usr/bin/env python3
"""Print a compact inventory of an HDF5 file without loading datasets."""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py


def describe_h5(path: Path, max_attrs: int = 8) -> None:
    with h5py.File(path, "r") as h5:
        print(f"# {path}")
        for i, (key, value) in enumerate(h5.attrs.items()):
            if i >= max_attrs:
                print("    ...")
                break
            print(f"@{key}={value!r}")

        def visitor(name: str, obj: h5py.Group | h5py.Dataset) -> None:
            indent = "  " * name.count("/")
            label = name or "/"
            if isinstance(obj, h5py.Dataset):
                chunks = f", chunks={obj.chunks}" if obj.chunks else ""
                compression = f", compression={obj.compression}" if obj.compression else ""
                print(f"{indent}- DATASET {label}: shape={obj.shape}, dtype={obj.dtype}{chunks}{compression}")
            else:
                print(f"{indent}- GROUP   {label}")

            for i, (key, value) in enumerate(obj.attrs.items()):
                if i >= max_attrs:
                    print(f"{indent}    ...")
                    break
                print(f"{indent}    @{key}={value!r}")

        h5.visititems(visitor)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("h5", type=Path, help="Path to the HDF5 file")
    parser.add_argument("--max-attrs", type=int, default=8)
    args = parser.parse_args()
    describe_h5(args.h5, max_attrs=args.max_attrs)


if __name__ == "__main__":
    main()
