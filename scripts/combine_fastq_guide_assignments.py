#!/usr/bin/env python3
"""Map per-sample FASTQ-derived TREK guide assignments onto aggr barcodes."""

from __future__ import annotations

import argparse
import csv
import gzip
import pathlib
import sys


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--timepoint", required=True)
    parser.add_argument("--output-id", required=True)
    parser.add_argument("--aggr-outs-dir", required=True)
    parser.add_argument("--per-sample-dir", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary-output", required=True)
    return parser.parse_args()


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


def open_text(path: pathlib.Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def manifest_samples(path: pathlib.Path, timepoint: str) -> set[str]:
    samples: set[str] = set()
    with path.open(newline="") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            row = line.rstrip("\n").split("\t")
            if row[0] == "cellranger_id":
                continue
            if len(row) < 2:
                continue
            if row[1] == timepoint:
                samples.add(row[0])
    if not samples:
        fail(f"no manifest samples found for timepoint {timepoint}")
    return samples


def read_gem_group_map(path: pathlib.Path) -> dict[str, str]:
    if not path.is_file():
        fail(f"aggregation.csv does not exist: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            fail(f"empty aggregation.csv: {path}")
        sample_col = "library_id" if "library_id" in reader.fieldnames else "sample_id"
        if sample_col not in reader.fieldnames:
            fail(f"aggregation.csv must contain library_id or sample_id: {path}")
        rows = list(reader)

    if not rows:
        fail(f"aggregation.csv has no sample rows: {path}")

    if "gem_group" in (reader.fieldnames or []):
        return {row["gem_group"].strip(): row[sample_col].strip() for row in rows}

    return {str(index): row[sample_col].strip() for index, row in enumerate(rows, start=1)}


def read_barcodes(path: pathlib.Path) -> list[str]:
    if not path.is_file():
        fail(f"aggr barcodes file does not exist: {path}")
    with open_text(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def aggr_filtered_matrix_dir(aggr_outs_dir: pathlib.Path) -> pathlib.Path:
    candidates = [
        aggr_outs_dir / "filtered_feature_bc_matrix",
        aggr_outs_dir / "count" / "filtered_feature_bc_matrix",
    ]
    for candidate in candidates:
        if (candidate / "barcodes.tsv.gz").is_file():
            return candidate
    fail(
        "aggr filtered matrix directory does not exist. Tried: "
        + ", ".join(str(candidate) for candidate in candidates)
    )


def read_sample_assignments(path: pathlib.Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        fail(f"per-sample assignment file does not exist: {path}")
    by_raw: dict[str, dict[str, str]] = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "raw_cell_barcode" not in reader.fieldnames:
            fail(f"assignment file missing raw_cell_barcode column: {path}")
        for row in reader:
            by_raw[row["raw_cell_barcode"]] = row
    return by_raw


def split_aggr_barcode(barcode: str) -> tuple[str, str]:
    if "-" not in barcode:
        fail(f"aggr barcode does not contain gem-group suffix: {barcode}")
    raw, gem = barcode.rsplit("-", 1)
    return raw, gem


def main() -> None:
    args = parse_args()
    manifest = pathlib.Path(args.manifest)
    aggr_outs_dir = pathlib.Path(args.aggr_outs_dir)
    per_sample_dir = pathlib.Path(args.per_sample_dir)
    output = pathlib.Path(args.output)
    summary_output = pathlib.Path(args.summary_output)

    expected_samples = manifest_samples(manifest, args.timepoint)
    gem_to_sample = read_gem_group_map(aggr_outs_dir / "aggregation.csv")
    matrix_dir = aggr_filtered_matrix_dir(aggr_outs_dir)
    barcodes = read_barcodes(matrix_dir / "barcodes.tsv.gz")

    assignments_by_sample: dict[str, dict[str, dict[str, str]]] = {}
    for sample in expected_samples:
        assignment_path = per_sample_dir / f"{sample}_crispr_guide_assignments.tsv"
        assignments_by_sample[sample] = read_sample_assignments(assignment_path)

    output.parent.mkdir(parents=True, exist_ok=True)
    status_counts: dict[str, int] = {}
    missing = 0
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "cell_id",
                "barcode",
                "raw_cell_barcode",
                "gem_group",
                "cellranger_id",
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
        for barcode in barcodes:
            raw_barcode, gem_group = split_aggr_barcode(barcode)
            sample = gem_to_sample.get(gem_group, "")
            row = assignments_by_sample.get(sample, {}).get(raw_barcode)
            if row is None:
                missing += 1
                status = "NO_GUIDE_DATA"
                status_counts[status] = status_counts.get(status, 0) + 1
                writer.writerow(
                    [
                        f"{args.output_id}:{barcode}",
                        barcode,
                        raw_barcode,
                        gem_group,
                        sample,
                        args.output_id,
                        args.timepoint,
                        status,
                        status,
                        status,
                        status,
                        "",
                        "",
                        0,
                        "",
                        "",
                        0,
                        0,
                        0,
                    ]
                )
                continue

            status = row["assignment_status"]
            status_counts[status] = status_counts.get(status, 0) + 1
            writer.writerow(
                [
                    f"{args.output_id}:{barcode}",
                    barcode,
                    raw_barcode,
                    gem_group,
                    sample,
                    args.output_id,
                    args.timepoint,
                    status,
                    row["assigned_feature_id"],
                    row["assigned_feature_name"],
                    row["silenced_gene"],
                    row["top_feature_id"],
                    row["top_feature_name"],
                    row["top_count"],
                    row["second_feature_id"],
                    row["second_feature_name"],
                    row["second_count"],
                    row["total_crispr_umis"],
                    row["detected_guide_count"],
                ]
            )

    summary_output.parent.mkdir(parents=True, exist_ok=True)
    with summary_output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerow(["output_id", args.output_id])
        writer.writerow(["timepoint", args.timepoint])
        writer.writerow(["aggr_outs_dir", str(aggr_outs_dir)])
        writer.writerow(["aggr_matrix_dir", str(matrix_dir)])
        writer.writerow(["per_sample_dir", str(per_sample_dir)])
        writer.writerow(["aggr_cells", len(barcodes)])
        writer.writerow(["missing_guide_assignment_rows", missing])
        for status, count in sorted(status_counts.items()):
            writer.writerow([f"cells_{status.lower()}", count])

    print(f"Wrote {output}")
    print(f"Wrote {summary_output}")


if __name__ == "__main__":
    main()
