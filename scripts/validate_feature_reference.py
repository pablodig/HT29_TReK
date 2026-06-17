#!/usr/bin/env python3
"""Validate a Cell Ranger Feature Barcode reference CSV."""

from __future__ import annotations

import argparse
import collections
import csv
import pathlib
import re
import sys


REQUIRED_COLUMNS = ("id", "name", "feature_type", "read", "pattern", "sequence")
INVALID_TEXT = re.compile(r'[\s/",]')
DNA = re.compile(r"^[ACGTN]+$", re.IGNORECASE)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Validate the HT29 TReK Cell Ranger feature reference CSV."
    )
    parser.add_argument("feature_ref", help="Feature reference CSV to validate.")
    parser.add_argument(
        "--expected-feature-type",
        default="CRISPR Guide Capture",
        help="Expected feature_type value. Use an empty string to skip this check.",
    )
    return parser.parse_args()


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


def main() -> None:
    args = parse_args()
    path = pathlib.Path(args.feature_ref)
    if not path.is_file():
        fail(f"feature reference does not exist: {path}")

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)

    if not rows:
        fail(f"feature reference is empty: {path}")

    missing = [column for column in REQUIRED_COLUMNS if column not in reader.fieldnames]
    if missing:
        fail(f"missing required columns: {', '.join(missing)}")

    errors: list[str] = []
    counters = {column: collections.Counter() for column in REQUIRED_COLUMNS}
    feature_types = collections.Counter()
    reads = collections.Counter()
    patterns = collections.Counter()
    sequence_lengths = collections.Counter()

    for line_no, row in enumerate(rows, start=2):
        for column in REQUIRED_COLUMNS:
            value = (row.get(column) or "").strip()
            counters[column][value] += 1
            if not value:
                errors.append(f"line {line_no}: blank {column}")

        feature_id = (row.get("id") or "").strip()
        feature_name = (row.get("name") or "").strip()
        sequence = (row.get("sequence") or "").strip()
        read = (row.get("read") or "").strip()
        pattern = (row.get("pattern") or "").strip()
        feature_type = (row.get("feature_type") or "").strip()

        if feature_id and INVALID_TEXT.search(feature_id):
            errors.append(f"line {line_no}: id contains whitespace or forbidden punctuation")
        if feature_name and INVALID_TEXT.search(feature_name):
            errors.append(f"line {line_no}: name contains whitespace or forbidden punctuation")
        if read not in {"R1", "R2"}:
            errors.append(f"line {line_no}: read must be R1 or R2")
        if pattern.count("(BC)") != 1:
            errors.append(f"line {line_no}: pattern must contain exactly one (BC)")
        if sequence and not DNA.fullmatch(sequence):
            errors.append(f"line {line_no}: sequence contains characters outside A/C/G/T/N")

        feature_types[feature_type] += 1
        reads[read] += 1
        patterns[pattern] += 1
        sequence_lengths[len(sequence)] += 1

    for column in ("id", "name", "sequence"):
        duplicates = [value for value, count in counters[column].items() if value and count > 1]
        if duplicates:
            errors.append(
                f"{column} has {len(duplicates)} duplicate value(s), including {duplicates[:3]}"
            )

    if args.expected_feature_type:
        unexpected = [
            value
            for value in feature_types
            if value and value != args.expected_feature_type
        ]
        if unexpected:
            errors.append(
                "unexpected feature_type value(s): " + ", ".join(sorted(unexpected))
            )

    if errors:
        for error in errors[:50]:
            print(f"ERROR: {error}", file=sys.stderr)
        if len(errors) > 50:
            print(f"ERROR: ...and {len(errors) - 50} more", file=sys.stderr)
        raise SystemExit(1)

    target_genes = set()
    for row in rows:
        name = row["name"].strip()
        match = re.match(r"^(.+)-[0-9]+$", name)
        target_genes.add(match.group(1) if match else name)

    print(f"OK: {path}")
    print(f"features: {len(rows)}")
    print(f"target_name_groups: {len(target_genes)}")
    print("feature_type: " + ", ".join(f"{k}={v}" for k, v in feature_types.items()))
    print("read: " + ", ".join(f"{k}={v}" for k, v in reads.items()))
    print("sequence_lengths: " + ", ".join(f"{k}bp={v}" for k, v in sorted(sequence_lengths.items())))
    print(f"patterns: {len(patterns)} unique")


if __name__ == "__main__":
    main()
