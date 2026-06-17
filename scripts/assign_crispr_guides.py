#!/usr/bin/env python3
"""Call the dominant CRISPR guide per cell from a Cell Ranger matrix."""

from __future__ import annotations

import argparse
import csv
import gzip
import pathlib
import re
import sys
from dataclasses import dataclass


DEFAULT_FEATURE_TYPE = "CRISPR Guide Capture"


@dataclass
class Feature:
    feature_id: str
    name: str
    feature_type: str


@dataclass
class CellStats:
    total: int = 0
    detected: int = 0
    top_feature_id: str = ""
    top_count: int = 0
    second_feature_id: str = ""
    second_count: int = 0
    top_tie: bool = False


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Assign CRISPR guides from a Cell Ranger filtered_feature_bc_matrix "
            "without using archived R/RDA objects."
        )
    )
    parser.add_argument("--matrix-dir", required=True, help="Cell Ranger matrix directory.")
    parser.add_argument("--feature-ref", required=True, help="Feature reference CSV.")
    parser.add_argument("--output", required=True, help="Output cell assignment TSV.")
    parser.add_argument("--summary-output", help="Optional summary TSV.")
    parser.add_argument("--output-id", required=True, help="Dataset/output identifier.")
    parser.add_argument("--timepoint", required=True, help="Timepoint label.")
    parser.add_argument("--feature-type", default=DEFAULT_FEATURE_TYPE)
    parser.add_argument("--min-count", type=int, default=1)
    parser.add_argument("--min-ratio", type=float, default=1.0)
    return parser.parse_args()


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


def open_text(path: pathlib.Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open(newline="")


def read_feature_reference(path: pathlib.Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        fail(f"feature reference does not exist: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"id", "name", "feature_type", "read", "pattern", "sequence"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            fail(f"feature reference missing required columns: {', '.join(sorted(missing))}")
        return {row["id"]: row for row in reader}


def read_features(path: pathlib.Path) -> list[Feature]:
    if not path.is_file():
        fail(f"features file does not exist: {path}")
    features: list[Feature] = []
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) < 3:
                fail(f"features file has a row with fewer than three columns: {path}")
            features.append(Feature(row[0], row[1], row[2]))
    return features


def read_barcodes(path: pathlib.Path) -> list[str]:
    if not path.is_file():
        fail(f"barcodes file does not exist: {path}")
    with open_text(path) as handle:
        return [line.rstrip("\n") for line in handle if line.strip()]


def target_from_name(name: str, feature_id: str) -> str:
    match = re.match(r"^(.+)-[0-9]+$", name)
    if match:
        return match.group(1)
    return name or feature_id


def update_stats(stats: CellStats, feature_id: str, count: int) -> None:
    if count <= 0:
        return
    stats.total += count
    stats.detected += 1
    if count > stats.top_count:
        stats.second_feature_id = stats.top_feature_id
        stats.second_count = stats.top_count
        stats.top_feature_id = feature_id
        stats.top_count = count
        stats.top_tie = False
    elif count == stats.top_count and feature_id != stats.top_feature_id:
        stats.second_feature_id = feature_id
        stats.second_count = count
        stats.top_tie = True
    elif count > stats.second_count:
        stats.second_feature_id = feature_id
        stats.second_count = count


def read_crispr_counts(
    matrix_path: pathlib.Path,
    crispr_row_to_feature: dict[int, str],
    barcode_count: int,
) -> list[CellStats]:
    if not matrix_path.is_file():
        fail(f"matrix file does not exist: {matrix_path}")

    stats = [CellStats() for _ in range(barcode_count)]
    with open_text(matrix_path) as handle:
        dimensions_seen = False
        for line in handle:
            line = line.strip()
            if not line or line.startswith("%"):
                continue
            parts = line.split()
            if not dimensions_seen:
                if len(parts) != 3:
                    fail(f"invalid Matrix Market dimension line: {line}")
                dimensions_seen = True
                continue
            if len(parts) != 3:
                fail(f"invalid Matrix Market entry: {line}")
            row_index = int(parts[0])
            feature_id = crispr_row_to_feature.get(row_index)
            if feature_id is None:
                continue
            col_index = int(parts[1])
            count = int(float(parts[2]))
            if col_index < 1 or col_index > barcode_count:
                fail(f"matrix column index out of barcode range: {col_index}")
            update_stats(stats[col_index - 1], feature_id, count)
    return stats


def call_status(stats: CellStats, min_count: int, min_ratio: float) -> str:
    if stats.total == 0:
        return "UNASSIGNED"
    if stats.top_count < min_count:
        return "LOW_COUNT"
    if stats.top_tie:
        return "MULTIPLE_TOP"
    if stats.second_count > 0 and min_ratio > 0 and (stats.top_count / stats.second_count) < min_ratio:
        return "AMBIGUOUS"
    return "SINGLET"


def main() -> None:
    args = parse_args()
    matrix_dir = pathlib.Path(args.matrix_dir)
    feature_ref = read_feature_reference(pathlib.Path(args.feature_ref))
    features = read_features(matrix_dir / "features.tsv.gz")
    barcodes = read_barcodes(matrix_dir / "barcodes.tsv.gz")

    crispr_row_to_feature: dict[int, str] = {}
    features_by_id: dict[str, Feature] = {}
    for index, feature in enumerate(features, start=1):
        features_by_id[feature.feature_id] = feature
        if feature.feature_type == args.feature_type:
            crispr_row_to_feature[index] = feature.feature_id

    if not crispr_row_to_feature:
        available = sorted({feature.feature_type for feature in features})
        fail(
            f"no '{args.feature_type}' rows found in {matrix_dir / 'features.tsv.gz'}; "
            f"available feature types: {', '.join(available)}"
        )

    matrix_path = matrix_dir / "matrix.mtx.gz"
    stats_by_barcode = read_crispr_counts(matrix_path, crispr_row_to_feature, len(barcodes))

    output_path = pathlib.Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    summary_counts = {
        "UNASSIGNED": 0,
        "LOW_COUNT": 0,
        "MULTIPLE_TOP": 0,
        "AMBIGUOUS": 0,
        "SINGLET": 0,
    }

    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "cell_id",
                "barcode",
                "output_id",
                "timepoint",
                "assignment_status",
                "assigned_feature_id",
                "assigned_feature_name",
                "silenced_gene",
                "top_feature_id",
                "top_feature_name",
                "top_count",
                "second_feature_id",
                "second_feature_name",
                "second_count",
                "total_crispr_umis",
                "detected_guide_count",
            ]
        )
        for barcode, stats in zip(barcodes, stats_by_barcode):
            status = call_status(stats, args.min_count, args.min_ratio)
            summary_counts[status] += 1
            top_feature = features_by_id.get(stats.top_feature_id, Feature("", "", ""))
            second_feature = features_by_id.get(stats.second_feature_id, Feature("", "", ""))
            assigned_feature_id = stats.top_feature_id if status == "SINGLET" else status
            assigned_feature_name = top_feature.name if status == "SINGLET" else status
            silenced_gene = (
                target_from_name(top_feature.name, stats.top_feature_id)
                if status == "SINGLET"
                else status
            )
            if status == "SINGLET" and stats.top_feature_id in feature_ref:
                assigned_feature_name = feature_ref[stats.top_feature_id].get("name") or assigned_feature_name
                silenced_gene = target_from_name(assigned_feature_name, stats.top_feature_id)
            writer.writerow(
                [
                    f"{args.output_id}:{barcode}",
                    barcode,
                    args.output_id,
                    args.timepoint,
                    status,
                    assigned_feature_id,
                    assigned_feature_name,
                    silenced_gene,
                    stats.top_feature_id,
                    top_feature.name,
                    stats.top_count,
                    stats.second_feature_id,
                    second_feature.name,
                    stats.second_count,
                    stats.total,
                    stats.detected,
                ]
            )

    if args.summary_output:
        summary_path = pathlib.Path(args.summary_output)
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        with summary_path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["metric", "value"])
            writer.writerow(["output_id", args.output_id])
            writer.writerow(["timepoint", args.timepoint])
            writer.writerow(["matrix_dir", str(matrix_dir)])
            writer.writerow(["feature_ref", str(pathlib.Path(args.feature_ref))])
            writer.writerow(["feature_type", args.feature_type])
            writer.writerow(["min_count", args.min_count])
            writer.writerow(["min_ratio", args.min_ratio])
            writer.writerow(["cells", len(barcodes)])
            writer.writerow(["crispr_features", len(crispr_row_to_feature)])
            for status, count in summary_counts.items():
                writer.writerow([f"cells_{status.lower()}", count])

    print(f"Wrote {output_path}")
    if args.summary_output:
        print(f"Wrote {args.summary_output}")


if __name__ == "__main__":
    main()
