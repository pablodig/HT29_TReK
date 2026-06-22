#!/usr/bin/env python3
"""Summarize HT29 TReK aggregate 10x matrices and legacy assignments."""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from collections import Counter
from pathlib import Path
from typing import Iterable


DEFAULT_DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data/HT29_TReK")
DEFAULT_OUTPUT = Path("analysis/results/matrix_inventory.tsv")
TIMEPOINTS = ("1d", "4d")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-root",
        type=Path,
        default=DEFAULT_DATA_ROOT,
        help=f"Root containing HT29_1d and HT29_4d outputs. Default: {DEFAULT_DATA_ROOT}",
    )
    parser.add_argument(
        "--timepoint",
        choices=TIMEPOINTS,
        action="append",
        help="Timepoint to summarize. Can be passed more than once. Default: both.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help=f"Output TSV path. Default: {DEFAULT_OUTPUT}",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Fail if an expected matrix or assignment file is missing.",
    )
    return parser.parse_args()


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open(newline="")


def count_rows(path: Path) -> int:
    with open_text(path) as handle:
        return sum(1 for line in handle if line.strip())


def matrix_market_shape(path: Path) -> tuple[int, int, int]:
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("%"):
                continue
            n_features, n_cells, n_entries = line.strip().split()[:3]
            return int(n_features), int(n_cells), int(n_entries)
    raise ValueError(f"Could not read Matrix Market shape from {path}")


def resolve_matrix_dir(data_root: Path, output_id: str) -> Path:
    candidates = [
        data_root / output_id / "outs" / "count" / "filtered_feature_bc_matrix",
        data_root / output_id / "outs" / "filtered_feature_bc_matrix",
        data_root / output_id / "filtered_feature_bc_matrix",
    ]
    for candidate in candidates:
        if (candidate / "matrix.mtx.gz").is_file() or (candidate / "matrix.mtx").is_file():
            return candidate
    return candidates[0]


def read_summary_metrics(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {
            row.get("metric", ""): row.get("value", "")
            for row in reader
            if row.get("metric")
        }


def top_counts(counter: Counter[str], n: int = 10) -> str:
    return ";".join(f"{key}:{value}" for key, value in counter.most_common(n))


def summarize_assignments(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}

    status_counts: Counter[str] = Counter()
    sample_counts: Counter[str] = Counter()
    singlet_gene_counts: Counter[str] = Counter()
    n_rows = 0

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            n_rows += 1
            status = row.get("legacy_assignment_status", "")
            sample = row.get("cellranger_id", "")
            gene = row.get("legacy_silenced_gene", "")
            if status:
                status_counts[status] += 1
            if sample:
                sample_counts[sample] += 1
            if status == "SINGLET" and gene:
                singlet_gene_counts[gene] += 1

    out = {
        "assignment_rows": str(n_rows),
        "assignment_status_counts": top_counts(status_counts),
        "assignment_sample_counts": top_counts(sample_counts, n=20),
        "top_singlet_silenced_genes": top_counts(singlet_gene_counts, n=20),
    }
    return out


def summarize_timepoint(data_root: Path, timepoint: str, strict: bool) -> dict[str, str]:
    output_id = f"HT29_{timepoint}"
    matrix_dir = resolve_matrix_dir(data_root, output_id)
    matrix_path = matrix_dir / "matrix.mtx.gz"
    if not matrix_path.is_file():
        matrix_path = matrix_dir / "matrix.mtx"
    barcodes_path = matrix_dir / "barcodes.tsv.gz"
    if not barcodes_path.is_file():
        barcodes_path = matrix_dir / "barcodes.tsv"
    features_path = matrix_dir / "features.tsv.gz"
    if not features_path.is_file():
        features_path = matrix_dir / "features.tsv"

    assignment_path = data_root / output_id / f"{output_id}_legacy_guide_assignments.tsv"
    summary_path = data_root / output_id / f"{output_id}_legacy_guide_assignment_summary.tsv"

    required_paths = [matrix_path, barcodes_path, features_path, assignment_path, summary_path]
    missing = [str(path) for path in required_paths if not path.is_file()]
    if strict and missing:
        raise FileNotFoundError("Missing expected input(s): " + ", ".join(missing))

    row: dict[str, str] = {
        "timepoint": timepoint,
        "output_id": output_id,
        "matrix_dir": str(matrix_dir),
        "matrix_exists": str(matrix_path.is_file()),
        "barcodes_exists": str(barcodes_path.is_file()),
        "features_exists": str(features_path.is_file()),
        "assignments_exists": str(assignment_path.is_file()),
        "summary_exists": str(summary_path.is_file()),
    }

    if matrix_path.is_file():
        n_features, n_cells, n_entries = matrix_market_shape(matrix_path)
        row.update(
            {
                "mtx_features": str(n_features),
                "mtx_cells": str(n_cells),
                "mtx_nonzero_entries": str(n_entries),
            }
        )
    if barcodes_path.is_file():
        row["barcode_rows"] = str(count_rows(barcodes_path))
    if features_path.is_file():
        row["feature_rows"] = str(count_rows(features_path))

    for metric, value in read_summary_metrics(summary_path).items():
        row[f"summary_{metric}"] = value

    row.update(summarize_assignments(assignment_path))
    return row


def write_table(rows: list[dict[str, str]], output: Path) -> None:
    columns: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for column in row:
            if column not in seen:
                seen.add(column)
                columns.append(column)

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    writer = csv.DictWriter(sys.stdout, fieldnames=columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def main() -> None:
    args = parse_args()
    timepoints: Iterable[str] = args.timepoint or TIMEPOINTS
    rows = [
        summarize_timepoint(args.data_root, timepoint, strict=args.strict)
        for timepoint in timepoints
    ]
    write_table(rows, args.output)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
