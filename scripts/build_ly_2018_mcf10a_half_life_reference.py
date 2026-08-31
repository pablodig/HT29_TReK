#!/usr/bin/env python3
"""Build a compact MCF10A basal protein half-life reference from Ly et al. 2018."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import statistics
import tarfile
from collections import defaultdict
from pathlib import Path
from typing import TextIO


SOURCE_DOI = "10.12688/wellcomeopenres.14392.1"
SOURCE_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC5989152/"
SUPPLEMENT_FILENAME = "wellcomeopenres-3-15665-s0006.tgz"
SUPPLEMENT_API_URL = (
    "https://www.ebi.ac.uk/europepmc/webservices/rest/"
    "PMC5989152/supplementaryFiles"
)


def positive_float(value: object) -> float | None:
    """Return finite positive fit values and discard missing or failed fits."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number) or number <= 0:
        return None
    return number


def rounded(value: float) -> float:
    """Keep the derived reference compact without losing useful precision."""
    return round(value, 6)


def open_supplement_table(input_path: Path) -> tuple[tarfile.TarFile | None, TextIO]:
    """Open either the original supplementary TGZ or its extracted TSV file."""
    if tarfile.is_tarfile(input_path):
        archive = tarfile.open(input_path, "r:gz")
        table_members = [
            member
            for member in archive.getmembers()
            if member.isfile() and member.name.endswith(".txt")
        ]
        if len(table_members) != 1:
            archive.close()
            raise ValueError("Expected exactly one TXT table inside the MCF10A supplement.")

        binary_table = archive.extractfile(table_members[0])
        if binary_table is None:
            archive.close()
            raise ValueError("Could not read the MCF10A supplementary table.")

        import io

        return archive, io.TextIOWrapper(binary_table, encoding="utf-8")

    return None, input_path.open("rt", encoding="utf-8", newline="")


def build_reference(input_path: Path) -> list[dict[str, object]]:
    """Aggregate protein/isoform rows into one basal half-life value per gene."""
    archive, input_table = open_supplement_table(input_path)
    try:
        reader = csv.reader(input_table, delimiter="\t")
        header = next(reader)
        expected_columns = {
            0: "Protein",
            1: "Gene",
            11: "half",
            15: "R2",
            25: "half",
            29: "R2",
        }
        if len(header) != 31 or any(header[index] != value for index, value in expected_columns.items()):
            raise ValueError("Unexpected Ly et al. Supplementary Table 4 column layout.")

        gene_records: dict[str, dict[str, list[object]]] = defaultdict(
            lambda: {
                "protein_accessions": [],
                "protein_half_lives": [],
                "fit_r_squared": [],
            }
        )

        for row in reader:
            gene_symbol = str(row[1]).strip()
            if not gene_symbol or gene_symbol.upper() == "NULL":
                continue

            # The table contains parallel degradation and synthesis curve fits.
            curve_half_lives = [
                value
                for value in [
                    positive_float(row[11]),
                    positive_float(row[25]),
                ]
                if value is not None
            ]
            if not curve_half_lives:
                continue

            protein_half_life = statistics.median(curve_half_lives)
            gene_records[gene_symbol]["protein_accessions"].append(str(row[0]).strip())
            gene_records[gene_symbol]["protein_half_lives"].append(protein_half_life)

            for half_column, r2_column in [(11, 15), (25, 29)]:
                if positive_float(row[half_column]) is not None:
                    r_squared = positive_float(row[r2_column])
                    if r_squared is not None:
                        gene_records[gene_symbol]["fit_r_squared"].append(r_squared)

        reference_rows = []
        for gene_symbol, values in sorted(gene_records.items()):
            half_lives = [float(value) for value in values["protein_half_lives"]]
            r_squared_values = [float(value) for value in values["fit_r_squared"]]
            reference_rows.append(
                {
                    "gene_symbol": gene_symbol,
                    "n_protein_entries": len(half_lives),
                    "uniprot_accessions": ";".join(sorted(set(values["protein_accessions"]))),
                    "mcf10a_basal_median_half_life_hours": rounded(statistics.median(half_lives)),
                    "mcf10a_basal_min_half_life_hours": rounded(min(half_lives)),
                    "mcf10a_basal_max_half_life_hours": rounded(max(half_lives)),
                    "mcf10a_basal_median_fit_r_squared": (
                        rounded(statistics.median(r_squared_values))
                        if r_squared_values
                        else ""
                    ),
                }
            )
    finally:
        input_table.close()
        if archive is not None:
            archive.close()

    return reference_rows


def write_reference(reference_rows: list[dict[str, object]], output_path: Path) -> None:
    """Write the gene-level reference as a gzip-compressed TSV."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "gene_symbol",
        "n_protein_entries",
        "uniprot_accessions",
        "mcf10a_basal_median_half_life_hours",
        "mcf10a_basal_min_half_life_hours",
        "mcf10a_basal_max_half_life_hours",
        "mcf10a_basal_median_fit_r_squared",
    ]

    with gzip.open(output_path, "wt", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(reference_rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Build a gene-level basal MCF10A protein half-life reference from "
            "Ly et al. Supplementary Table 4."
        )
    )
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Supplementary Table 4 TGZ or its extracted TXT table.",
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Output .tsv.gz reference path.",
    )
    args = parser.parse_args()

    if not args.input.is_file():
        raise FileNotFoundError(args.input)

    reference_rows = build_reference(args.input)
    write_reference(reference_rows, args.output)

    print("Gene-level MCF10A basal half-life rows:", len(reference_rows))
    print("Source DOI:", SOURCE_DOI)
    print("Source article:", SOURCE_URL)
    print("Europe PMC supplement archive:", SUPPLEMENT_API_URL)
    print("Supplement file:", SUPPLEMENT_FILENAME)
    print("Saved:", args.output)


if __name__ == "__main__":
    main()
