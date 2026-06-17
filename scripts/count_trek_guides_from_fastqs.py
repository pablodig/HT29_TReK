#!/usr/bin/env python3
"""Count TREK guide UMIs from FASTQ read pairs."""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import pathlib
import re
import sys
from dataclasses import dataclass


@dataclass(frozen=True)
class Feature:
    feature_id: str
    name: str
    sequence: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Extract TREK guide counts from FASTQ pairs using R1 cell barcode/UMI "
            "and the guide pattern in the feature reference CSV."
        )
    )
    parser.add_argument("--feature-ref", required=True)
    parser.add_argument("--fastq-dir", required=True)
    parser.add_argument("--fastq-sample", required=True)
    parser.add_argument("--cellranger-matrix-dir", required=True)
    parser.add_argument("--output-counts", required=True)
    parser.add_argument("--output-assignments", required=True)
    parser.add_argument("--summary-output", required=True)
    parser.add_argument("--diagnostics-output")
    parser.add_argument("--max-diagnostic-sequences", type=int, default=1000)
    parser.add_argument("--output-id", required=True)
    parser.add_argument("--timepoint", required=True)
    parser.add_argument("--cell-barcode-length", type=int, default=16)
    parser.add_argument("--umi-start", type=int, default=16)
    parser.add_argument("--umi-length", type=int, default=12)
    parser.add_argument("--min-count", type=int, default=1)
    parser.add_argument("--min-ratio", type=float, default=1.0)
    return parser.parse_args()


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


def open_text(path: pathlib.Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def target_from_name(name: str, feature_id: str) -> str:
    match = re.match(r"^(.+)-[0-9]+$", name)
    if match:
        return match.group(1)
    return name or feature_id


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_feature_ref(path: pathlib.Path) -> tuple[dict[str, Feature], str, str]:
    if not path.is_file():
        fail(f"feature reference does not exist: {path}")

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"id", "name", "pattern", "sequence"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            fail(f"feature reference missing columns: {', '.join(sorted(missing))}")
        rows = list(reader)

    if not rows:
        fail(f"feature reference is empty: {path}")

    patterns = {row["pattern"] for row in rows}
    if len(patterns) != 1:
        fail("expected exactly one guide-capture pattern in the feature reference")
    pattern = next(iter(patterns))
    if pattern.count("(BC)") != 1:
        fail(f"feature reference pattern must contain exactly one (BC): {pattern}")
    prefix, suffix = pattern.split("(BC)")

    by_sequence: dict[str, Feature] = {}
    for row in rows:
        sequence = row["sequence"].strip().upper()
        if sequence in by_sequence:
            fail(f"duplicate guide sequence in feature reference: {sequence}")
        by_sequence[sequence] = Feature(
            feature_id=row["id"].strip(),
            name=row["name"].strip(),
            sequence=sequence,
        )
    return by_sequence, prefix.upper(), suffix.upper()


def read_filtered_barcodes(matrix_dir: pathlib.Path) -> dict[str, str]:
    path = matrix_dir / "barcodes.tsv.gz"
    if not path.is_file():
        fail(f"Cell Ranger filtered barcodes file does not exist: {path}")

    barcode_by_raw: dict[str, str] = {}
    with open_text(path) as handle:
        for line in handle:
            barcode = line.strip()
            if not barcode:
                continue
            raw = barcode.rsplit("-", 1)[0]
            barcode_by_raw[raw] = barcode
    if not barcode_by_raw:
        fail(f"no filtered barcodes found in {path}")
    return barcode_by_raw


def fastq_pairs(fastq_dir: pathlib.Path, sample: str) -> list[tuple[pathlib.Path, pathlib.Path]]:
    if not fastq_dir.is_dir():
        fail(f"FASTQ directory does not exist: {fastq_dir}")
    r1_files = sorted(
        list(fastq_dir.glob(f"{sample}*_R1_*.fastq.gz"))
        + list(fastq_dir.glob(f"{sample}*_R1_*.fq.gz"))
    )
    if not r1_files:
        fail(f"no R1 FASTQs matched sample {sample} in {fastq_dir}")

    pairs: list[tuple[pathlib.Path, pathlib.Path]] = []
    for r1 in r1_files:
        candidates = [
            pathlib.Path(str(r1).replace("_R1_", "_R2_")),
        ]
        r2 = next((candidate for candidate in candidates if candidate.is_file()), None)
        if r2 is None:
            fail(f"missing R2 mate for {r1}")
        pairs.append((r1, r2))
    return pairs


def fastq_records(path: pathlib.Path):
    with gzip.open(path, "rt") as handle:
        while True:
            name = handle.readline()
            if not name:
                return
            seq = handle.readline().strip().upper()
            plus = handle.readline()
            qual = handle.readline()
            if not qual:
                fail(f"truncated FASTQ record in {path}")
            yield seq


def extract_guide(read2: str, prefix: str, suffix: str, guide_length: int) -> str | None:
    start = read2.find(prefix)
    if start < 0:
        return None
    guide_start = start + len(prefix)
    guide_end = guide_start + guide_length
    if guide_end + len(suffix) > len(read2):
        return None
    if read2[guide_end : guide_end + len(suffix)] != suffix:
        return None
    return read2[guide_start:guide_end]


def call_status(total: int, top_count: int, second_count: int, top_tie: bool, min_count: int, min_ratio: float) -> str:
    if total == 0:
        return "UNASSIGNED"
    if top_count < min_count:
        return "LOW_COUNT"
    if top_tie:
        return "MULTIPLE_TOP"
    if second_count > 0 and min_ratio > 0 and (top_count / second_count) < min_ratio:
        return "AMBIGUOUS"
    return "SINGLET"


def main() -> None:
    args = parse_args()
    feature_ref = pathlib.Path(args.feature_ref)
    fastq_dir = pathlib.Path(args.fastq_dir)
    matrix_dir = pathlib.Path(args.cellranger_matrix_dir)
    output_counts = pathlib.Path(args.output_counts)
    output_assignments = pathlib.Path(args.output_assignments)
    summary_output = pathlib.Path(args.summary_output)
    diagnostics_output = pathlib.Path(args.diagnostics_output) if args.diagnostics_output else None

    features_by_sequence, prefix, suffix = read_feature_ref(feature_ref)
    guide_lengths = {len(sequence) for sequence in features_by_sequence}
    if len(guide_lengths) != 1:
        fail("expected all guide sequences to have the same length")
    guide_length = next(iter(guide_lengths))

    filtered_barcodes = read_filtered_barcodes(matrix_dir)
    pairs = fastq_pairs(fastq_dir, args.fastq_sample)

    umi_sets: dict[tuple[str, str], set[str]] = collections.defaultdict(set)
    total_reads = 0
    filtered_cell_reads = 0
    pattern_reads = 0
    recognized_guide_reads = 0
    reverse_complement_known_reads = 0
    unknown_sequence_counts: collections.Counter[str] = collections.Counter()

    for r1_path, r2_path in pairs:
        print(f"Reading {r1_path.name} / {r2_path.name}", file=sys.stderr)
        for read1, read2 in zip(fastq_records(r1_path), fastq_records(r2_path)):
            total_reads += 1
            if len(read1) < args.umi_start + args.umi_length:
                continue
            raw_barcode = read1[: args.cell_barcode_length]
            barcode = filtered_barcodes.get(raw_barcode)
            if barcode is None:
                continue
            filtered_cell_reads += 1
            guide_sequence = extract_guide(read2, prefix, suffix, guide_length)
            if guide_sequence is None:
                continue
            pattern_reads += 1
            feature = features_by_sequence.get(guide_sequence)
            if feature is None:
                unknown_sequence_counts[guide_sequence] += 1
                if reverse_complement(guide_sequence) in features_by_sequence:
                    reverse_complement_known_reads += 1
                continue
            recognized_guide_reads += 1
            umi = read1[args.umi_start : args.umi_start + args.umi_length]
            umi_sets[(barcode, feature.feature_id)].add(umi)

    counts_by_cell: dict[str, list[tuple[str, int]]] = collections.defaultdict(list)
    for (barcode, feature_id), umis in umi_sets.items():
        counts_by_cell[barcode].append((feature_id, len(umis)))

    features_by_id = {feature.feature_id: feature for feature in features_by_sequence.values()}

    output_counts.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(output_counts, "wt", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["barcode", "feature_id", "feature_name", "silenced_gene", "umi_count"])
        for barcode in sorted(counts_by_cell):
            for feature_id, count in sorted(counts_by_cell[barcode], key=lambda item: (-item[1], item[0])):
                feature = features_by_id[feature_id]
                writer.writerow([barcode, feature_id, feature.name, target_from_name(feature.name, feature_id), count])

    status_counts = collections.Counter()
    output_assignments.parent.mkdir(parents=True, exist_ok=True)
    with output_assignments.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "cell_id",
                "barcode",
                "raw_cell_barcode",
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
        for raw_barcode, barcode in sorted(filtered_barcodes.items(), key=lambda item: item[1]):
            counts = sorted(counts_by_cell.get(barcode, []), key=lambda item: (-item[1], item[0]))
            total = sum(count for _, count in counts)
            detected = len(counts)
            top_feature_id = counts[0][0] if counts else ""
            top_count = counts[0][1] if counts else 0
            second_feature_id = counts[1][0] if len(counts) > 1 else ""
            second_count = counts[1][1] if len(counts) > 1 else 0
            top_tie = len(counts) > 1 and top_count == second_count
            status = call_status(total, top_count, second_count, top_tie, args.min_count, args.min_ratio)
            status_counts[status] += 1
            top_feature = features_by_id.get(top_feature_id, Feature("", "", ""))
            second_feature = features_by_id.get(second_feature_id, Feature("", "", ""))
            if status == "SINGLET":
                assigned_feature_id = top_feature_id
                assigned_feature_name = top_feature.name
                silenced_gene = target_from_name(top_feature.name, top_feature_id)
            else:
                assigned_feature_id = status
                assigned_feature_name = status
                silenced_gene = status
            writer.writerow(
                [
                    f"{args.output_id}:{barcode}",
                    barcode,
                    raw_barcode,
                    args.output_id,
                    args.timepoint,
                    status,
                    assigned_feature_id,
                    assigned_feature_name,
                    silenced_gene,
                    top_feature_id,
                    top_feature.name,
                    top_count,
                    second_feature_id,
                    second_feature.name,
                    second_count,
                    total,
                    detected,
                ]
            )

    summary_output.parent.mkdir(parents=True, exist_ok=True)
    with summary_output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerow(["output_id", args.output_id])
        writer.writerow(["timepoint", args.timepoint])
        writer.writerow(["fastq_dir", str(fastq_dir)])
        writer.writerow(["fastq_sample", args.fastq_sample])
        writer.writerow(["feature_ref", str(feature_ref)])
        writer.writerow(["cellranger_matrix_dir", str(matrix_dir)])
        writer.writerow(["fastq_pairs", len(pairs)])
        writer.writerow(["filtered_cells", len(filtered_barcodes)])
        writer.writerow(["total_reads", total_reads])
        writer.writerow(["reads_in_filtered_cells", filtered_cell_reads])
        writer.writerow(["reads_matching_guide_pattern", pattern_reads])
        writer.writerow(["reads_matching_known_guides", recognized_guide_reads])
        writer.writerow(["cells_with_guide_umis", len(counts_by_cell)])
        for status in ("SINGLET", "UNASSIGNED", "LOW_COUNT", "MULTIPLE_TOP", "AMBIGUOUS"):
            writer.writerow([f"cells_{status.lower()}", status_counts[status]])
        writer.writerow(["reads_matching_known_guides_reverse_complement", reverse_complement_known_reads])
        writer.writerow(["distinct_unknown_guide_sequences", len(unknown_sequence_counts)])

    if diagnostics_output is not None:
        diagnostics_output.parent.mkdir(parents=True, exist_ok=True)
        with diagnostics_output.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "guide_sequence",
                    "read_count",
                    "reverse_complement",
                    "reverse_complement_known_feature_id",
                    "reverse_complement_known_feature_name",
                    "reverse_complement_silenced_gene",
                ]
            )
            for sequence, count in unknown_sequence_counts.most_common(args.max_diagnostic_sequences):
                rc_sequence = reverse_complement(sequence)
                rc_feature = features_by_sequence.get(rc_sequence)
                writer.writerow(
                    [
                        sequence,
                        count,
                        rc_sequence,
                        rc_feature.feature_id if rc_feature else "",
                        rc_feature.name if rc_feature else "",
                        target_from_name(rc_feature.name, rc_feature.feature_id) if rc_feature else "",
                    ]
                )

    print(f"Wrote {output_counts}")
    print(f"Wrote {output_assignments}")
    print(f"Wrote {summary_output}")
    if diagnostics_output is not None:
        print(f"Wrote {diagnostics_output}")


if __name__ == "__main__":
    main()
