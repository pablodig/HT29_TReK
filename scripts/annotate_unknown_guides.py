#!/usr/bin/env python3
"""Annotate unknown guide-like sequences against the feature reference."""

from __future__ import annotations

import argparse
import csv
import pathlib
import re


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--feature-ref", required=True)
    parser.add_argument("--unknown-guides", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def target_from_name(name: str, feature_id: str) -> str:
    match = re.match(r"^(.+)-[0-9]+$", name)
    if match:
        return match.group(1)
    return name or feature_id


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def hamming_distance(left: str, right: str) -> int:
    if len(left) != len(right):
        raise ValueError(f"cannot compare sequences with different lengths: {left}, {right}")
    return sum(a != b for a, b in zip(left, right))


def read_feature_ref(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"id", "name", "sequence"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: feature reference missing columns: {', '.join(sorted(missing))}")
        return [row for row in reader]


def nearest_feature(sequence: str, features: list[dict[str, str]]) -> tuple[dict[str, str], int]:
    best_feature: dict[str, str] | None = None
    best_distance: int | None = None
    for feature in features:
        distance = hamming_distance(sequence, feature["sequence"].strip().upper())
        if best_distance is None or distance < best_distance:
            best_feature = feature
            best_distance = distance
    if best_feature is None or best_distance is None:
        raise SystemExit("ERROR: empty feature reference")
    return best_feature, best_distance


def main() -> None:
    args = parse_args()
    feature_ref = pathlib.Path(args.feature_ref)
    unknown_guides = pathlib.Path(args.unknown_guides)
    output = pathlib.Path(args.output)

    features = read_feature_ref(feature_ref)
    output.parent.mkdir(parents=True, exist_ok=True)

    with unknown_guides.open(newline="") as in_handle, output.open("w", newline="") as out_handle:
        reader = csv.DictReader(in_handle, delimiter="\t")
        if not reader.fieldnames or "guide_sequence" not in reader.fieldnames:
            raise SystemExit(f"ERROR: unknown guide file missing guide_sequence column: {unknown_guides}")

        extra_fields = [
            "nearest_feature_id",
            "nearest_feature_name",
            "nearest_silenced_gene",
            "nearest_hamming_distance",
            "nearest_reverse_complement_feature_id",
            "nearest_reverse_complement_feature_name",
            "nearest_reverse_complement_silenced_gene",
            "nearest_reverse_complement_hamming_distance",
        ]
        writer = csv.DictWriter(
            out_handle,
            fieldnames=list(reader.fieldnames) + extra_fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()

        for row in reader:
            sequence = row["guide_sequence"].strip().upper()
            rc_sequence = reverse_complement(sequence)
            nearest, distance = nearest_feature(sequence, features)
            nearest_rc, distance_rc = nearest_feature(rc_sequence, features)
            row.update(
                {
                    "nearest_feature_id": nearest["id"],
                    "nearest_feature_name": nearest["name"],
                    "nearest_silenced_gene": target_from_name(nearest["name"], nearest["id"]),
                    "nearest_hamming_distance": distance,
                    "nearest_reverse_complement_feature_id": nearest_rc["id"],
                    "nearest_reverse_complement_feature_name": nearest_rc["name"],
                    "nearest_reverse_complement_silenced_gene": target_from_name(nearest_rc["name"], nearest_rc["id"]),
                    "nearest_reverse_complement_hamming_distance": distance_rc,
                }
            )
            writer.writerow(row)

    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
