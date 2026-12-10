#!/usr/bin/env python3
"""Count species with sufficient alignment coverage or identity across BED regions.

For each BED interval, this reads /chrom/seq from the Zoonomia HDF5 layout:

  /chrN/seq  uint8 matrix with shape (species, genomic_position)

It can count three related metrics:

  alignment: fraction of interval positions with a nucleotide base
  sequence:  fraction of reference-base positions that exactly match reference
  both:      both metrics in one output table

By default, compact codes 1/2/3/4 are treated as A/C/G/T. Codes 0/5/6/7
are documented as blank/N/N/gap for the v2 H5, and every non-base code is
treated as not aligned for these summaries. Adjust --base-codes if the H5
encoding differs.

BED input is interpreted as standard 0-based, half-open coordinates.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable


@dataclass(frozen=True)
class BedRegion:
    chrom: str
    start: int
    end: int
    fields: list[str]
    line_number: int

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def name(self) -> str:
        return self.fields[3] if len(self.fields) >= 4 else "."


def parse_int_set(raw: str) -> set[int]:
    return {int(item.strip()) for item in raw.split(",") if item.strip()}


def parse_base_codes(raw: str) -> dict[int, str]:
    base_codes: dict[int, str] = {}
    for item in raw.split(","):
        item = item.strip()
        if not item:
            continue
        code_s, base = item.split(":", 1)
        base = base.strip().upper()
        if base not in {"A", "C", "G", "T"}:
            raise ValueError(f"base code must map to A/C/G/T, got {item!r}")
        base_codes[int(code_s)] = base
    return base_codes


def read_metadata_species_order(path: Path) -> list[str]:
    records = json.loads(path.read_text())
    if not isinstance(records, list):
        raise ValueError(f"{path} must contain a JSON list of species metadata records")
    sorted_records = sorted(records, key=lambda record: int(record["rank"]))
    species_order = []
    for expected_index, record in enumerate(sorted_records):
        rank = int(record["rank"])
        if rank != expected_index + 1:
            raise ValueError(f"{path}: expected contiguous 1-based rank, got rank={rank} at row {expected_index + 1}")
        species_order.append(record["species"])
    return species_order


def resolve_reference_from_metadata(metadata_json: Path | None, reference_species: str | None) -> int | None:
    if metadata_json is None or reference_species is None:
        return None
    species_order = read_metadata_species_order(metadata_json)
    try:
        return species_order.index(reference_species)
    except ValueError as exc:
        raise ValueError(f"{reference_species!r} not found in {metadata_json}") from exc


def species_labels_from_metadata(metadata_json: Path | None, n_species: int) -> list[str]:
    if metadata_json is None:
        return [f"species_{index}" for index in range(n_species)]
    labels = read_metadata_species_order(metadata_json)
    if len(labels) != n_species:
        raise ValueError(f"{metadata_json} has {len(labels)} species, but HDF5 has {n_species}")
    return labels


def matrix_species_indices(
    n_species: int,
    reference_index: int,
    include_reference: bool,
) -> list[int]:
    if include_reference:
        return list(range(n_species))
    return [index for index in range(n_species) if index != reference_index]


def read_bed(path: Path) -> Iterable[BedRegion]:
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
            if start < 0 or end <= start:
                raise ValueError(f"{path}:{line_number}: invalid interval {chrom}:{start}-{end}")

            yield BedRegion(chrom=chrom, start=start, end=end, fields=fields, line_number=line_number)


def resolve_chrom(h5: Any, chrom: str) -> str | None:
    if chrom in h5:
        return chrom
    if chrom.startswith("chr") and chrom[3:] in h5:
        return chrom[3:]
    with_chr = f"chr{chrom}"
    if with_chr in h5:
        return with_chr
    return None


def resolve_reference_index(reference_index: int, n_species: int) -> int:
    if reference_index < 0:
        reference_index += n_species
    if reference_index < 0 or reference_index >= n_species:
        raise ValueError(f"reference index {reference_index} is outside species axis length {n_species}")
    return reference_index


def metrics_for_region(
    seq: Any,
    start: int,
    end: int,
    base_codes: dict[int, str],
    chunk_size: int,
    reference_index: int,
) -> tuple[np.ndarray, np.ndarray]:
    import numpy as np

    n_species, chrom_length = seq.shape
    if end > chrom_length:
        raise ValueError(f"interval end {end} exceeds chromosome length {chrom_length}")
    reference_index = resolve_reference_index(reference_index, n_species)

    aligned_counts = np.zeros(n_species, dtype=np.int64)
    matching_counts = np.zeros(n_species, dtype=np.int64)
    comparable_reference_bases = 0
    base_code_array = np.array(sorted(base_codes), dtype=seq.dtype)

    for chunk_start in range(start, end, chunk_size):
        chunk_end = min(chunk_start + chunk_size, end)
        block = seq[:, chunk_start:chunk_end]
        is_base = np.isin(block, base_code_array)
        aligned_counts += is_base.sum(axis=1)

        reference = block[reference_index]
        reference_is_base = np.isin(reference, base_code_array)
        comparable_reference_bases += int(reference_is_base.sum())
        matching_counts += ((block == reference) & reference_is_base).sum(axis=1)

    alignment_fractions = aligned_counts / float(end - start)
    if comparable_reference_bases == 0:
        sequence_identity_fractions = np.zeros(n_species, dtype=float)
    else:
        sequence_identity_fractions = matching_counts / float(comparable_reference_bases)
    return alignment_fractions, sequence_identity_fractions


def summarize(values: np.ndarray, min_fraction: float) -> tuple[int, float, float, float, np.ndarray]:
    import numpy as np

    passing = values >= min_fraction
    count = int(passing.sum())
    total = int(values.size)
    return (
        count,
        count / total,
        float(np.mean(values)),
        float(np.median(values)),
        np.flatnonzero(passing),
    )


def count_regions(
    h5_path: Path,
    bed_path: Path,
    output_path: Path,
    min_fraction: float,
    mode: str,
    base_codes: dict[int, str],
    missing_codes: set[int],
    chunk_size: int,
    include_species_indices: bool,
    reference_index: int,
    metadata_json: Path | None = None,
    matrix_output_path: Path | None = None,
    matrix_metric: str = "sequence",
    matrix_include_reference: bool = False,
) -> None:
    import h5py

    if not (0 <= min_fraction <= 1):
        raise ValueError("--min-fraction must be between 0 and 1")
    if mode not in {"alignment", "sequence", "both"}:
        raise ValueError("--mode must be one of: alignment, sequence, both")
    if matrix_metric not in {"alignment", "sequence"}:
        raise ValueError("--matrix-metric must be one of: alignment, sequence")
    overlap = set(base_codes) & missing_codes
    if overlap:
        raise ValueError(f"codes cannot be both base and missing/non-base: {sorted(overlap)}")

    with h5py.File(h5_path, "r") as h5, output_path.open("w", newline="") as out_handle:
        writer = csv.writer(out_handle, delimiter="\t")
        matrix_handle = matrix_output_path.open("w", newline="") if matrix_output_path else None
        matrix_writer = csv.writer(matrix_handle, delimiter="\t") if matrix_handle else None
        matrix_columns_initialized = False

        header = [
            "chrom",
            "start",
            "end",
            "name",
            "length",
            "min_fraction",
            "total_species",
        ]
        if mode in {"alignment", "both"}:
            header.extend(
                [
                    "aligned_species_count",
                    "aligned_species_fraction",
                    "mean_alignment_fraction",
                    "median_alignment_fraction",
                ]
            )
        if mode in {"sequence", "both"}:
            header.extend(
                [
                    "sequence_identity_species_count",
                    "sequence_identity_species_fraction",
                    "mean_sequence_identity_fraction",
                    "median_sequence_identity_fraction",
                    "reference_species_index",
                ]
            )
        if include_species_indices and mode in {"alignment", "both"}:
            header.append("aligned_species_indices")
        if include_species_indices and mode in {"sequence", "both"}:
            header.append("sequence_identity_species_indices")
        writer.writerow(header)

        try:
            for region in read_bed(bed_path):
                h5_chrom = resolve_chrom(h5, region.chrom)
                if h5_chrom is None:
                    raise KeyError(f"{bed_path}:{region.line_number}: chromosome {region.chrom!r} not found in HDF5")

                seq = h5[f"{h5_chrom}/seq"]
                resolved_reference_index = resolve_reference_index(reference_index, seq.shape[0])
                alignment_fractions, sequence_identity_fractions = metrics_for_region(
                    seq=seq,
                    start=region.start,
                    end=region.end,
                    base_codes=base_codes,
                    chunk_size=chunk_size,
                    reference_index=resolved_reference_index,
                )
                total_species = int(alignment_fractions.size)

                if matrix_writer and not matrix_columns_initialized:
                    species_labels = species_labels_from_metadata(metadata_json, total_species)
                    selected_indices = matrix_species_indices(
                        total_species,
                        resolved_reference_index,
                        include_reference=matrix_include_reference,
                    )
                    matrix_writer.writerow(
                        ["chrom", "start", "end", "name", "length", "metric", "reference_species_index"]
                        + [species_labels[index] for index in selected_indices]
                    )
                    matrix_columns_initialized = True

                row = [
                    region.chrom,
                    region.start,
                    region.end,
                    region.name,
                    region.length,
                    f"{min_fraction:.6g}",
                    total_species,
                ]
                aligned_indices: np.ndarray | None = None
                identity_indices: np.ndarray | None = None

                if mode in {"alignment", "both"}:
                    aligned_count, aligned_fraction, mean_alignment, median_alignment, aligned_indices = summarize(
                        alignment_fractions, min_fraction
                    )
                    row.extend(
                        [
                            aligned_count,
                            f"{aligned_fraction:.6g}",
                            f"{mean_alignment:.6g}",
                            f"{median_alignment:.6g}",
                        ]
                    )

                if mode in {"sequence", "both"}:
                    identity_count, identity_fraction, mean_identity, median_identity, identity_indices = summarize(
                        sequence_identity_fractions, min_fraction
                    )
                    row.extend(
                        [
                            identity_count,
                            f"{identity_fraction:.6g}",
                            f"{mean_identity:.6g}",
                            f"{median_identity:.6g}",
                            resolved_reference_index,
                        ]
                    )

                if include_species_indices and mode in {"alignment", "both"}:
                    row.append(",".join(map(str, aligned_indices.tolist() if aligned_indices is not None else [])))
                if include_species_indices and mode in {"sequence", "both"}:
                    row.append(",".join(map(str, identity_indices.tolist() if identity_indices is not None else [])))
                writer.writerow(row)

                if matrix_writer:
                    values = alignment_fractions if matrix_metric == "alignment" else sequence_identity_fractions
                    matrix_writer.writerow(
                        [
                            region.chrom,
                            region.start,
                            region.end,
                            region.name,
                            region.length,
                            matrix_metric,
                            resolved_reference_index,
                        ]
                        + [f"{float(values[index]):.6g}" for index in selected_indices]
                    )
        finally:
            if matrix_handle:
                matrix_handle.close()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Count species whose alignment coverage or sequence identity meets a threshold for BED intervals."
    )
    parser.add_argument("h5", type=Path, help="Zoonomia HDF5 file")
    parser.add_argument("bed", type=Path, help="BED file with 0-based, half-open intervals")
    parser.add_argument("output_tsv", type=Path, help="Output TSV path")
    parser.add_argument(
        "--min-fraction",
        type=float,
        default=0.8,
        help="Minimum fraction per species required to count it, e.g. 0.8 for 80%%",
    )
    parser.add_argument(
        "--mode",
        choices=["alignment", "sequence", "both"],
        default="alignment",
        help="Metric to report. sequence compares each species to the selected reference species/index.",
    )
    parser.add_argument(
        "--base-codes",
        default="1:A,2:C,3:G,4:T",
        help="Comma-separated code:base mapping for true nucleotide bases. Default: 1:A,2:C,3:G,4:T",
    )
    parser.add_argument(
        "--missing-codes",
        default="0,5,6,7",
        help=(
            "Comma-separated non-base codes for validation/documentation. "
            "Zoonomia v2 default: 0 blank, 5/6 N classes, 7 gap. "
            "Any code not listed in --base-codes is treated as non-base."
        ),
    )
    parser.add_argument(
        "--reference-index",
        type=int,
        default=-1,
        help=(
            "Species row index to use as the reference for --mode sequence or both. "
            "Negative values count from the end. Ignored when --metadata-json and --reference-species are used. "
            "Default without metadata: -1."
        ),
    )
    parser.add_argument(
        "--metadata-json",
        type=Path,
        help="Species metadata JSON containing rank/species; used to resolve --reference-species.",
    )
    parser.add_argument(
        "--reference-species",
        default="Homo_sapiens",
        help="Species name to use as sequence reference when --metadata-json is provided. Default: Homo_sapiens.",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=100_000,
        help="Number of genomic columns to read per chunk for long intervals",
    )
    parser.add_argument(
        "--include-species-indices",
        action="store_true",
        help="Add a comma-separated list of 0-based species row indices that pass the threshold",
    )
    parser.add_argument(
        "--matrix-output",
        type=Path,
        help=(
            "Optional TSV matrix output: one row per BED region and one column per species, "
            "containing per-species fractions for --matrix-metric."
        ),
    )
    parser.add_argument(
        "--matrix-metric",
        choices=["alignment", "sequence"],
        default="sequence",
        help="Metric to write to --matrix-output. Default: sequence.",
    )
    parser.add_argument(
        "--matrix-include-reference",
        action="store_true",
        help="Include the reference species column in --matrix-output. By default it is excluded.",
    )
    args = parser.parse_args()
    metadata_reference_index = resolve_reference_from_metadata(args.metadata_json, args.reference_species)

    count_regions(
        h5_path=args.h5,
        bed_path=args.bed,
        output_path=args.output_tsv,
        min_fraction=args.min_fraction,
        mode=args.mode,
        base_codes=parse_base_codes(args.base_codes),
        missing_codes=parse_int_set(args.missing_codes),
        chunk_size=args.chunk_size,
        include_species_indices=args.include_species_indices,
        reference_index=metadata_reference_index if metadata_reference_index is not None else args.reference_index,
        metadata_json=args.metadata_json,
        matrix_output_path=args.matrix_output,
        matrix_metric=args.matrix_metric,
        matrix_include_reference=args.matrix_include_reference,
    )


if __name__ == "__main__":
    main()
