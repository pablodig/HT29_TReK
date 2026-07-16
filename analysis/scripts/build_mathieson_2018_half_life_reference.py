#!/usr/bin/env python3
"""Build a compact human protein half-life reference from Mathieson et al. 2018."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
import statistics
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET


MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG_REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"

SOURCE_SHEET = "protein half lives high qual"
SOURCE_DOI = "10.1038/s41467-018-03106-1"
SOURCE_URL = "https://www.nature.com/articles/s41467-018-03106-1"
SUPPLEMENT_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41467-018-03106-1/"
    "MediaObjects/41467_2018_3106_MOESM5_ESM.xlsx"
)

# Each pair identifies the two replicate half-life columns in Supplementary Data 2.
HUMAN_CELL_TYPE_REPLICATE_COLUMNS = {
    "bcells": (1, 4),
    "nk_cells": (7, 10),
    "hepatocytes": (13, 16),
    "monocytes": (19, 22),
}


def column_index(cell_reference: str) -> int:
    """Convert an Excel cell reference such as AE12 to a zero-based column index."""
    letters = re.match(r"[A-Z]+", cell_reference)
    if letters is None:
        raise ValueError(f"Invalid Excel cell reference: {cell_reference}")

    value = 0
    for letter in letters.group(0):
        value = value * 26 + ord(letter) - ord("A") + 1
    return value - 1


def read_shared_strings(archive: zipfile.ZipFile) -> list[str]:
    """Return the workbook shared-string lookup table."""
    root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
    values = []
    for item in root.findall(f"{{{MAIN_NS}}}si"):
        values.append("".join(node.text or "" for node in item.iter(f"{{{MAIN_NS}}}t")))
    return values


def workbook_sheets(archive: zipfile.ZipFile) -> dict[str, str]:
    """Map worksheet names to their XML paths inside the XLSX archive."""
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    targets = {
        relationship.attrib["Id"]: relationship.attrib["Target"]
        for relationship in relationships.findall(f"{{{PKG_REL_NS}}}Relationship")
    }

    return {
        sheet.attrib["name"]: f"xl/{targets[sheet.attrib[f'{{{REL_NS}}}id']]}"
        for sheet in workbook.findall(f".//{{{MAIN_NS}}}sheet")
    }


def iter_rows(
    archive: zipfile.ZipFile,
    sheet_path: str,
    shared_strings: list[str],
):
    """Yield worksheet rows while preserving blank positions between populated cells."""
    with archive.open(sheet_path) as source:
        for _, element in ET.iterparse(source, events=("end",)):
            if element.tag != f"{{{MAIN_NS}}}row":
                continue

            row: list[object] = []
            for cell in element.findall(f"{{{MAIN_NS}}}c"):
                index = column_index(cell.attrib["r"])
                while len(row) <= index:
                    row.append("")

                value_node = cell.find(f"{{{MAIN_NS}}}v")
                if value_node is None:
                    value: object = ""
                elif cell.attrib.get("t") == "s":
                    value = shared_strings[int(value_node.text)]
                else:
                    value = value_node.text or ""
                row[index] = value

            yield row
            element.clear()


def positive_float(value: object) -> float | None:
    """Return finite positive half-life values and discard missing Excel markers."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number) or number <= 0:
        return None
    return number


def rounded(value: float) -> float:
    """Keep the derived TSV compact while preserving sub-minute precision."""
    return round(value, 6)


def build_reference(input_xlsx: Path) -> list[dict[str, object]]:
    """Derive one gene-level reference row from each high-quality protein row."""
    with zipfile.ZipFile(input_xlsx) as archive:
        shared_strings = read_shared_strings(archive)
        sheets = workbook_sheets(archive)
        if SOURCE_SHEET not in sheets:
            raise ValueError(f"Worksheet '{SOURCE_SHEET}' was not found in {input_xlsx}.")

        rows = iter_rows(archive, sheets[SOURCE_SHEET], shared_strings)
        header = next(rows)
        if len(header) != 31 or header[0] != "gene_name":
            raise ValueError("Unexpected Mathieson Supplementary Data 2 column layout.")

        reference_rows = []
        for row in rows:
            gene_symbol = str(row[0]).strip()
            cell_type_means: dict[str, float] = {}
            replicate_values: list[float] = []

            # Average available high-quality replicates within each human cell type.
            for cell_type, replicate_columns in HUMAN_CELL_TYPE_REPLICATE_COLUMNS.items():
                values = [
                    positive_float(row[column])
                    for column in replicate_columns
                    if column < len(row)
                ]
                values = [value for value in values if value is not None]
                if values:
                    cell_type_means[cell_type] = statistics.fmean(values)
                    replicate_values.extend(values)

            # Mouse-neuron measurements are deliberately excluded from this human benchmark.
            if not cell_type_means:
                continue

            human_values = list(cell_type_means.values())
            record: dict[str, object] = {"gene_symbol": gene_symbol}
            for cell_type in HUMAN_CELL_TYPE_REPLICATE_COLUMNS:
                cell_type_value = cell_type_means.get(cell_type)
                record[f"{cell_type}_mean_half_life_hours"] = (
                    rounded(cell_type_value)
                    if cell_type_value is not None
                    else ""
                )

            record.update(
                {
                    "n_human_cell_types": len(human_values),
                    "n_human_replicates": len(replicate_values),
                    "human_median_half_life_hours": rounded(statistics.median(human_values)),
                    "human_min_half_life_hours": rounded(min(human_values)),
                    "human_max_half_life_hours": rounded(max(human_values)),
                    "human_half_life_fold_range": (
                        rounded(max(human_values) / min(human_values))
                        if len(human_values) >= 2
                        else ""
                    ),
                }
            )
            reference_rows.append(record)

    gene_symbols = [row["gene_symbol"] for row in reference_rows]
    if len(gene_symbols) != len(set(gene_symbols)):
        raise ValueError("Derived reference contains duplicate gene symbols.")
    return reference_rows


def write_reference(reference_rows: list[dict[str, object]], output_path: Path) -> None:
    """Write the compact reference as a reproducible gzip-compressed TSV."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "gene_symbol",
        "bcells_mean_half_life_hours",
        "nk_cells_mean_half_life_hours",
        "hepatocytes_mean_half_life_hours",
        "monocytes_mean_half_life_hours",
        "n_human_cell_types",
        "n_human_replicates",
        "human_median_half_life_hours",
        "human_min_half_life_hours",
        "human_max_half_life_hours",
        "human_half_life_fold_range",
    ]

    with gzip.open(output_path, "wt", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in reference_rows:
            writer.writerow(row)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Build a human protein half-life reference from Mathieson et al. "
            "Supplementary Data 2."
        )
    )
    parser.add_argument(
        "--input-xlsx",
        required=True,
        type=Path,
        help="Downloaded Mathieson et al. 2018 Supplementary Data 2 workbook.",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Output .tsv.gz reference path.",
    )
    args = parser.parse_args()

    if not args.input_xlsx.is_file():
        raise FileNotFoundError(args.input_xlsx)

    reference_rows = build_reference(args.input_xlsx)
    write_reference(reference_rows, args.output)

    cell_type_counts = {
        cell_type: sum(
            row[f"{cell_type}_mean_half_life_hours"] != ""
            for row in reference_rows
        )
        for cell_type in HUMAN_CELL_TYPE_REPLICATE_COLUMNS
    }

    print("Reference rows with at least one human cell type:", len(reference_rows))
    print("Rows per human cell type:", cell_type_counts)
    print("Source DOI:", SOURCE_DOI)
    print("Source article:", SOURCE_URL)
    print("Source supplement:", SUPPLEMENT_URL)
    print("Saved:", args.output)


if __name__ == "__main__":
    main()
