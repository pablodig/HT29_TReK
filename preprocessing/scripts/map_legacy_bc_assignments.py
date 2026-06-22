#!/usr/bin/env python3
"""Map legacy HT29 TReK BC assignments onto generated matrix barcodes."""

from __future__ import annotations

import argparse
import csv
import gzip
import pathlib
import re
import struct
import sys
from dataclasses import dataclass


@dataclass(frozen=True)
class LegacyAssignment:
    barcode: str
    guides: tuple[str, ...]

    @property
    def status(self) -> str:
        if not self.guides:
            return "UNASSIGNED"
        if len(self.guides) == 1:
            return "SINGLET"
        return "MULTIPLE_GUIDES"

    @property
    def assigned_guide(self) -> str:
        return self.guides[0] if self.status == "SINGLET" else self.status

    @property
    def silenced_gene(self) -> str:
        if self.status != "SINGLET":
            return self.status
        return target_from_guide_name(self.guides[0])


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bc-rda", required=True, help="Legacy HT29_*_BCassignment.rda file.")
    parser.add_argument(
        "--matrix-dir",
        help=(
            "Cell Ranger filtered_feature_bc_matrix directory. The script also accepts "
            "the parent outs directory and resolves Cell Ranger 8/9 layouts."
        ),
    )
    parser.add_argument(
        "--barcode-file",
        help=(
            "Optional barcode file instead of --matrix-dir. May be a plain barcode list, "
            "barcodes.tsv.gz, or a TSV with a barcode column."
        ),
    )
    parser.add_argument("--feature-ref", help="Optional TREK feature reference CSV.")
    parser.add_argument(
        "--existing-assignments",
        help="Optional current guide assignment TSV to compare against legacy assignments.",
    )
    parser.add_argument(
        "--aggregation-csv",
        help=(
            "Optional Cell Ranger aggr aggregation.csv. When provided with "
            "--sample-to-legacy-gem, generated aggregate suffixes are translated "
            "back to legacy GEM groups before RDA lookup."
        ),
    )
    parser.add_argument(
        "--sample-to-legacy-gem",
        help=(
            "Optional TSV/CSV with cellranger_id and legacy_gem_group columns. "
            "Use this when an aggregate excludes one original GEM group."
        ),
    )
    parser.add_argument("--output", required=True, help="Output mapped/comparison TSV.")
    parser.add_argument("--summary-output", required=True, help="Output summary TSV.")
    parser.add_argument("--output-id", default="", help="Optional dataset identifier.")
    parser.add_argument("--timepoint", default="", help="Optional timepoint label.")
    return parser.parse_args()


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


def open_text(path: pathlib.Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open(newline="")


def target_from_guide_name(name: str) -> str:
    match = re.match(r"^(.+)-[0-9]+$", name)
    if match:
        return match.group(1)
    return name


class RdaReader:
    """Minimal R serialization reader for the legacy BC_assigned RDA object."""

    def __init__(self, data: bytes):
        self.data = data
        self.pos = self._object_start()

    def _object_start(self) -> int:
        if not self.data.startswith(b"RDX"):
            fail("BC assignment file is not an RDX .rda file")
        marker = b"CP1252"
        marker_pos = self.data.find(marker)
        if marker_pos < 0:
            fail("only RDX3 .rda files with CP1252 encoding are supported here")
        return marker_pos + len(marker)

    def read_int(self) -> int:
        if self.pos + 4 > len(self.data):
            raise EOFError(f"unexpected end of RDA at offset {self.pos}")
        value = struct.unpack(">i", self.data[self.pos : self.pos + 4])[0]
        self.pos += 4
        return value

    def read_bytes(self, length: int) -> bytes:
        if self.pos + length > len(self.data):
            raise EOFError(f"unexpected end of RDA at offset {self.pos}")
        value = self.data[self.pos : self.pos + length]
        self.pos += length
        return value

    def parse(self):
        info = self.read_int()
        sexp_type = info & 0xFF
        has_attr = bool(info & 0x200)
        has_tag = bool(info & 0x400)

        if sexp_type in {0, 254}:
            return None
        if sexp_type == 255:
            return ("REF", self.read_int())
        if sexp_type == 1:
            return ("SYM", self.parse())
        if sexp_type in {2, 6}:
            tag = self.parse() if has_tag else None
            car = self.parse()
            cdr = self.parse()
            attrs = self.parse() if has_attr else None
            return {"type": "pairlist", "tag": tag, "car": car, "cdr": cdr, "attrs": attrs}
        if sexp_type == 9:
            length = self.read_int()
            if length == -1:
                return None
            return self.read_bytes(length).decode("latin1", "replace")
        if sexp_type == 13:
            length = self.read_int()
            values = [self.read_int() for _ in range(length)]
            attrs = self.parse() if has_attr else None
            return {"type": "int", "values": values, "attrs": attrs} if attrs else values
        if sexp_type == 16:
            length = self.read_int()
            values = [self.parse() for _ in range(length)]
            attrs = self.parse() if has_attr else None
            return {"type": "str", "values": values, "attrs": attrs} if attrs else values
        if sexp_type == 19:
            length = self.read_int()
            values = [self.parse() for _ in range(length)]
            attrs = self.parse() if has_attr else None
            return {"type": "list", "values": values, "attrs": attrs}

        fail(f"unsupported R serialization type {sexp_type} at offset {self.pos - 4}")


def pairlist_to_dict(pairlist) -> dict[str, object]:
    out: dict[str, object] = {}
    node = pairlist
    while isinstance(node, dict) and node.get("type") == "pairlist":
        tag = node.get("tag")
        if isinstance(tag, tuple) and len(tag) == 2 and tag[0] == "SYM":
            key = str(tag[1])
        else:
            key = str(tag)
        out[key] = node.get("car")
        node = node.get("cdr")
    return out


def read_legacy_bc_assignments(path: pathlib.Path) -> dict[str, LegacyAssignment]:
    if not path.is_file():
        fail(f"BC assignment RDA does not exist: {path}")
    with gzip.open(path, "rb") as handle:
        data = handle.read()

    root = RdaReader(data).parse()
    if not isinstance(root, dict) or root.get("type") != "pairlist":
        fail(f"could not parse BC_assigned object from {path}")
    tag = root.get("tag")
    object_name = tag[1] if isinstance(tag, tuple) and len(tag) == 2 else ""
    if object_name != "BC_assigned":
        fail(f"expected BC_assigned object in {path}, found {object_name!r}")

    obj = root.get("car")
    if not isinstance(obj, dict) or obj.get("type") != "list":
        fail(f"BC_assigned object is not a list in {path}")
    values = obj.get("values")
    if not isinstance(values, list):
        fail(f"BC_assigned object has no values in {path}")

    attrs = pairlist_to_dict(obj.get("attrs"))
    names = attrs.get("names")
    if not isinstance(names, list):
        fail(f"BC_assigned object has no barcode names in {path}")
    if len(names) != len(values):
        fail(f"BC_assigned names and values have different lengths in {path}")

    assignments: dict[str, LegacyAssignment] = {}
    for barcode, guides in zip(names, values):
        if not isinstance(barcode, str):
            fail(f"non-string barcode encountered in {path}")
        if guides is None:
            guide_tuple: tuple[str, ...] = ()
        elif isinstance(guides, list):
            guide_tuple = tuple(str(guide) for guide in guides if guide is not None)
        else:
            fail(f"unexpected guide assignment for barcode {barcode}: {guides!r}")
        assignments[barcode] = LegacyAssignment(barcode=barcode, guides=guide_tuple)
    return assignments


def resolve_matrix_dir(path: pathlib.Path) -> pathlib.Path:
    candidates = [
        path,
        path / "filtered_feature_bc_matrix",
        path / "count" / "filtered_feature_bc_matrix",
        path / "outs" / "filtered_feature_bc_matrix",
        path / "outs" / "count" / "filtered_feature_bc_matrix",
    ]
    for candidate in candidates:
        if (candidate / "barcodes.tsv.gz").is_file() or (candidate / "barcodes.tsv").is_file():
            return candidate
    fail(
        "could not find barcodes.tsv(.gz). Tried: "
        + ", ".join(str(candidate) for candidate in candidates)
    )


def read_barcode_file(path: pathlib.Path) -> list[str]:
    if not path.is_file():
        fail(f"barcode file does not exist: {path}")
    with open_text(path) as handle:
        first = handle.readline()
        if not first:
            return []
        first = first.rstrip("\n")
        if "\t" not in first:
            return [first] + [line.strip() for line in handle if line.strip()]

        header = first.split("\t")
        if "barcode" in header:
            barcode_index = header.index("barcode")
            return [
                row[barcode_index]
                for row in csv.reader(handle, delimiter="\t")
                if len(row) > barcode_index and row[barcode_index]
            ]

        return [first] + [line.strip() for line in handle if line.strip()]


def read_matrix_barcodes(matrix_dir: pathlib.Path) -> list[str]:
    matrix_dir = resolve_matrix_dir(matrix_dir)
    barcode_path = matrix_dir / "barcodes.tsv.gz"
    if not barcode_path.is_file():
        barcode_path = matrix_dir / "barcodes.tsv"
    return read_barcode_file(barcode_path)


def read_feature_ref(path: pathlib.Path | None) -> dict[str, str]:
    if path is None:
        return {}
    if not path.is_file():
        fail(f"feature reference does not exist: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "name" not in reader.fieldnames or "id" not in reader.fieldnames:
            fail(f"feature reference must contain id and name columns: {path}")
        return {row["name"]: row["id"] for row in reader if row.get("name")}


def read_existing_assignments(path: pathlib.Path | None) -> dict[str, dict[str, str]]:
    if path is None:
        return {}
    if not path.is_file():
        fail(f"existing assignment file does not exist: {path}")

    assignments: dict[str, dict[str, str]] = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            fail(f"existing assignment file is empty: {path}")
        barcode_column = "barcode" if "barcode" in reader.fieldnames else ""
        if not barcode_column and "cell_id" not in reader.fieldnames:
            fail(f"existing assignment file must contain barcode or cell_id column: {path}")
        for row in reader:
            barcode = row.get(barcode_column, "") if barcode_column else ""
            if not barcode:
                cell_id = row.get("cell_id", "")
                barcode = cell_id.rsplit(":", 1)[-1] if cell_id else ""
            if barcode:
                assignments[barcode] = row
    return assignments


def split_barcode(barcode: str) -> tuple[str, str]:
    if "-" not in barcode:
        fail(f"barcode has no GEM-group suffix: {barcode}")
    return barcode.rsplit("-", 1)


def read_aggregation_csv(path: pathlib.Path | None) -> dict[str, str]:
    if path is None:
        return {}
    if not path.is_file():
        fail(f"aggregation CSV does not exist: {path}")

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            fail(f"aggregation CSV is empty: {path}")
        sample_col = "sample_id" if "sample_id" in reader.fieldnames else "library_id"
        if sample_col not in reader.fieldnames:
            fail(f"aggregation CSV must contain sample_id or library_id: {path}")
        has_gem_group = "gem_group" in reader.fieldnames

        gem_to_sample: dict[str, str] = {}
        for index, row in enumerate(reader, start=1):
            sample_id = (row.get(sample_col) or "").strip()
            if not sample_id:
                fail(f"aggregation CSV has blank {sample_col} on data row {index}: {path}")
            gem_group = (row.get("gem_group") or "").strip() if has_gem_group else str(index)
            if not gem_group:
                gem_group = str(index)
            gem_to_sample[gem_group] = sample_id

    return gem_to_sample


def read_sample_to_legacy_gem(path: pathlib.Path | None, timepoint: str) -> dict[str, str]:
    if path is None:
        return {}
    if not path.is_file():
        fail(f"sample-to-legacy-GEM map does not exist: {path}")

    delimiter = "," if path.suffix.lower() == ".csv" else "\t"
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        required = {"cellranger_id", "legacy_gem_group"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            fail(
                f"sample-to-legacy-GEM map missing required column(s): "
                f"{', '.join(sorted(missing))}"
            )

        sample_to_legacy: dict[str, str] = {}
        for row in reader:
            row_timepoint = (row.get("timepoint") or "").strip()
            if timepoint and row_timepoint and row_timepoint != timepoint:
                continue
            sample_id = (row.get("cellranger_id") or "").strip()
            legacy_gem = (row.get("legacy_gem_group") or "").strip()
            if sample_id and legacy_gem:
                sample_to_legacy[sample_id] = legacy_gem

    if not sample_to_legacy:
        fail(f"sample-to-legacy-GEM map has no usable rows for timepoint {timepoint}: {path}")
    return sample_to_legacy


def compare_assignments(
    legacy: LegacyAssignment | None,
    existing: dict[str, str] | None,
) -> str:
    if legacy is None:
        return "LEGACY_MISSING"
    if existing is None:
        return "NOT_COMPARED"

    existing_status = existing.get("assignment_status", "")
    existing_guide = existing.get("assigned_feature_name", "")
    existing_gene = existing.get("silenced_gene", "")

    if legacy.status == "SINGLET" and existing_status == "SINGLET":
        if legacy.assigned_guide == existing_guide or legacy.silenced_gene == existing_gene:
            return "BOTH_SINGLET_MATCH"
        return "BOTH_SINGLET_DIFFERENT"
    if legacy.status == "SINGLET" and existing_status != "SINGLET":
        return "LEGACY_RESCUES_SINGLET"
    if legacy.status != "SINGLET" and existing_status == "SINGLET":
        return "EXISTING_ONLY_SINGLET"
    if legacy.status == "UNASSIGNED" and existing_status == "UNASSIGNED":
        return "BOTH_UNASSIGNED"
    return "BOTH_NON_SINGLET"


def increment(counts: dict[str, int], key: str) -> None:
    counts[key] = counts.get(key, 0) + 1


def legacy_lookup_for_barcode(
    barcode: str,
    gem_to_sample: dict[str, str],
    sample_to_legacy_gem: dict[str, str],
) -> tuple[str, str, str, str]:
    raw_barcode, matrix_gem_group = split_barcode(barcode)
    if not gem_to_sample and not sample_to_legacy_gem:
        return barcode, raw_barcode, matrix_gem_group, matrix_gem_group
    if not gem_to_sample or not sample_to_legacy_gem:
        fail("provide both --aggregation-csv and --sample-to-legacy-gem, or neither")

    sample_id = gem_to_sample.get(matrix_gem_group)
    if not sample_id:
        fail(f"matrix GEM group {matrix_gem_group} is not present in aggregation CSV")
    legacy_gem_group = sample_to_legacy_gem.get(sample_id)
    if not legacy_gem_group:
        fail(f"sample {sample_id} is not present in sample-to-legacy-GEM map")
    return f"{raw_barcode}-{legacy_gem_group}", raw_barcode, matrix_gem_group, legacy_gem_group


def main() -> None:
    args = parse_args()
    if not args.matrix_dir and not args.barcode_file:
        fail("provide either --matrix-dir or --barcode-file")
    if args.matrix_dir and args.barcode_file:
        fail("provide only one of --matrix-dir or --barcode-file")

    bc_rda = pathlib.Path(args.bc_rda)
    feature_ref = read_feature_ref(pathlib.Path(args.feature_ref) if args.feature_ref else None)
    legacy_by_barcode = read_legacy_bc_assignments(bc_rda)
    existing_by_barcode = read_existing_assignments(
        pathlib.Path(args.existing_assignments) if args.existing_assignments else None
    )
    gem_to_sample = read_aggregation_csv(
        pathlib.Path(args.aggregation_csv) if args.aggregation_csv else None
    )
    sample_to_legacy_gem = read_sample_to_legacy_gem(
        pathlib.Path(args.sample_to_legacy_gem) if args.sample_to_legacy_gem else None,
        args.timepoint,
    )
    if bool(gem_to_sample) != bool(sample_to_legacy_gem):
        fail("provide both --aggregation-csv and --sample-to-legacy-gem, or neither")
    mapping_mode = "legacy_gem_map" if gem_to_sample else "direct_barcode"

    if args.matrix_dir:
        barcode_source = str(resolve_matrix_dir(pathlib.Path(args.matrix_dir)))
        matrix_barcodes = read_matrix_barcodes(pathlib.Path(args.matrix_dir))
    else:
        barcode_source = str(pathlib.Path(args.barcode_file))
        matrix_barcodes = read_barcode_file(pathlib.Path(args.barcode_file))

    output_path = pathlib.Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    legacy_status_counts: dict[str, int] = {}
    existing_status_counts: dict[str, int] = {}
    comparison_counts: dict[str, int] = {}
    feature_ref_missing = 0
    matrix_legacy_matches = 0
    legacy_lookup_barcodes_seen: set[str] = set()

    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "cell_id",
                "barcode",
                "raw_cell_barcode",
                "matrix_gem_group",
                "cellranger_id",
                "legacy_lookup_barcode",
                "legacy_gem_group",
                "output_id",
                "timepoint",
                "legacy_assignment_status",
                "legacy_assigned_feature_id",
                "legacy_assigned_feature_name",
                "legacy_silenced_gene",
                "legacy_detected_guide_count",
                "legacy_detected_guides",
                "existing_assignment_status",
                "existing_assigned_feature_name",
                "existing_silenced_gene",
                "comparison",
            ]
        )
        for barcode in matrix_barcodes:
            legacy_lookup_barcode, raw_barcode, matrix_gem_group, legacy_gem_group = (
                legacy_lookup_for_barcode(barcode, gem_to_sample, sample_to_legacy_gem)
            )
            sample_id = gem_to_sample.get(matrix_gem_group, "")
            legacy_lookup_barcodes_seen.add(legacy_lookup_barcode)

            legacy = legacy_by_barcode.get(legacy_lookup_barcode)
            existing = existing_by_barcode.get(barcode)
            comparison = compare_assignments(legacy, existing)
            increment(comparison_counts, comparison)

            existing_status = existing.get("assignment_status", "") if existing else ""
            if existing_status:
                increment(existing_status_counts, existing_status)

            if legacy is None:
                writer.writerow(
                    [
                        f"{args.output_id}:{barcode}" if args.output_id else barcode,
                        barcode,
                        raw_barcode,
                        matrix_gem_group,
                        sample_id,
                        legacy_lookup_barcode,
                        legacy_gem_group,
                        args.output_id,
                        args.timepoint,
                        "LEGACY_MISSING",
                        "LEGACY_MISSING",
                        "LEGACY_MISSING",
                        "LEGACY_MISSING",
                        0,
                        "",
                        existing_status,
                        existing.get("assigned_feature_name", "") if existing else "",
                        existing.get("silenced_gene", "") if existing else "",
                        comparison,
                    ]
                )
                continue

            matrix_legacy_matches += 1
            increment(legacy_status_counts, legacy.status)
            assigned_feature_id = feature_ref.get(legacy.assigned_guide, legacy.assigned_guide)
            if legacy.status == "SINGLET" and legacy.assigned_guide not in feature_ref:
                feature_ref_missing += 1

            writer.writerow(
                [
                    f"{args.output_id}:{barcode}" if args.output_id else barcode,
                    barcode,
                    raw_barcode,
                    matrix_gem_group,
                    sample_id,
                    legacy_lookup_barcode,
                    legacy_gem_group,
                    args.output_id,
                    args.timepoint,
                    legacy.status,
                    assigned_feature_id,
                    legacy.assigned_guide,
                    legacy.silenced_gene,
                    len(legacy.guides),
                    ";".join(legacy.guides),
                    existing_status,
                    existing.get("assigned_feature_name", "") if existing else "",
                    existing.get("silenced_gene", "") if existing else "",
                    comparison,
                ]
            )

    summary_path = pathlib.Path(args.summary_output)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    legacy_rows_not_in_matrix = len(set(legacy_by_barcode).difference(legacy_lookup_barcodes_seen))
    with summary_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerow(["bc_rda", str(bc_rda)])
        writer.writerow(["barcode_source", barcode_source])
        writer.writerow(["feature_ref", args.feature_ref or ""])
        writer.writerow(["existing_assignments", args.existing_assignments or ""])
        writer.writerow(["aggregation_csv", args.aggregation_csv or ""])
        writer.writerow(["sample_to_legacy_gem", args.sample_to_legacy_gem or ""])
        writer.writerow(["mapping_mode", mapping_mode])
        writer.writerow(["output_id", args.output_id])
        writer.writerow(["timepoint", args.timepoint])
        writer.writerow(["matrix_cells", len(matrix_barcodes)])
        writer.writerow(["legacy_assignment_cells", len(legacy_by_barcode)])
        writer.writerow(["matrix_cells_with_legacy_assignment", matrix_legacy_matches])
        writer.writerow(["legacy_assignment_cells_not_in_matrix", legacy_rows_not_in_matrix])
        writer.writerow(["legacy_singlet_feature_ref_missing", feature_ref_missing])
        for status, count in sorted(legacy_status_counts.items()):
            writer.writerow([f"legacy_cells_{status.lower()}", count])
        for status, count in sorted(existing_status_counts.items()):
            writer.writerow([f"existing_cells_{status.lower()}", count])
        for comparison, count in sorted(comparison_counts.items()):
            writer.writerow([f"comparison_{comparison.lower()}", count])

    print(f"Wrote {output_path}")
    print(f"Wrote {summary_path}")


if __name__ == "__main__":
    main()
