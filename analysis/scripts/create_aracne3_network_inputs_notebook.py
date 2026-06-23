#!/usr/bin/env python3
"""Create the HT29 TReK ARACNe3 network input and run-planning notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path("analysis/notebooks/03_ht29_trek_aracne3_network_inputs.ipynb")


def markdown(source: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": source.splitlines(keepends=True)}


def code(source: str) -> dict:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": source.splitlines(keepends=True),
    }


cells = [
    markdown(
        """# HT29 TReK ARACNe3 network inputs

This notebook follows `02_ht29_trek_metacell_generation_pyviper.ipynb` and prepares ARACNe3 jobs from the exported metacell matrices.

Workflow:

1. Discover metacell matrices exported by notebook 02.
2. Inspect matrix orientation and gene identifier style.
3. Optionally map gene identifiers to gene symbols using the notebook 01 AnnData metadata.
4. Normalize metacell counts to log1p CP10K expression matrices.
5. Build mutually exclusive pyVIPER regulator lists for each matrix.
6. Validate each expression/regulator pair and write a SLURM run manifest.
7. Optionally run a tiny local ARACNe3 smoke test if the binary is available.

The paired cluster runner is `analysis/scripts/run_aracne3.sh`.
"""
    ),
    markdown(
        """## 1. Imports and project setup
"""
    ),
    code(
        r"""from pathlib import Path
import sys

import pandas as pd


def find_repo_root(start: Path | None = None) -> Path:
    start = Path.cwd() if start is None else start
    for candidate in [start, *start.parents]:
        if (candidate / "analysis").is_dir() and (candidate / "preprocessing").is_dir():
            return candidate
    return Path.cwd()


REPO_ROOT = find_repo_root()
SCRIPTS_DIR = REPO_ROOT / "analysis" / "scripts"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from aracne3_utils import (
    sanitize_label,
    read_count_matrix,
    load_gene_symbol_map_from_h5ad,
    load_gene_symbol_map_from_tsv,
    map_gene_index_to_symbols,
    prepare_aracne_expression,
    write_expression_matrix,
    load_regulators_from_pyviper_groups,
    intersect_regulators_with_expression,
    make_balanced_exclusive_regulator_sets,
    write_regulator_list,
    validate_aracne_inputs,
    build_aracne3_command,
    format_command,
    run_aracne3,
    summarize_gene_identifier_style,
)

print("Repo root:", REPO_ROOT)
print("Scripts directory:", SCRIPTS_DIR)"""
    ),
    markdown(
        """## 2. Configure input and output paths

Large ARACNe3 artifacts are written under the HT29 data root. The repo keeps this notebook, helper scripts, and small text summaries.
"""
    ),
    code(
        r"""PROJECT_ROOT = Path("/groups/ac2248_gp/pd2853/projects/HT29_TReK")
DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data/HT29_TReK")

METACELL_INPUT_DIR = (
    DATA_ROOT
    / "analysis"
    / "02_metacell_generation_pyviper"
    / "aracne_input"
)

GENE_SYMBOL_MAP_H5AD = (
    DATA_ROOT
    / "analysis"
    / "initial_matrix_exploration"
    / "HT29_TReK_qc_gene_level_perturbation_cells.h5ad"
)

GENE_SYMBOL_MAP_TSV = None
GENE_SYMBOL_MAP_SOURCE_COLUMN = None
GENE_SYMBOL_MAP_SYMBOL_COLUMN = None

ARACNE3_BIN = Path(
    "/groups/ac2248_gp/pd2853/tools/ARACNe3/build/src/app/ARACNe3_app_release"
)

OUTDIR = DATA_ROOT / "analysis" / "03_aracne3_network_generation"
OUT_EXPR_DIR = OUTDIR / "expression"
OUT_REG_DIR = OUTDIR / "regulators"
OUT_NET_BASE_DIR = OUTDIR / "networks"
OUT_SUMMARY_DIR = OUTDIR / "summary"
OUT_JOB_DIR = OUTDIR / "jobs"
OUT_LOG_DIR = OUTDIR / "logs"

for directory in [
    OUTDIR,
    OUT_EXPR_DIR,
    OUT_REG_DIR,
    OUT_NET_BASE_DIR,
    OUT_SUMMARY_DIR,
    OUT_JOB_DIR,
    OUT_LOG_DIR,
]:
    directory.mkdir(parents=True, exist_ok=True)

MATRIX_ORIENTATION = "genes_by_samples"
METACELL_FILE_PATTERN = "HT29_TReK_*_metacells.tsv"

INCLUDE_GROUPS = None
EXCLUDE_GROUPS = set()

EXPRESSION_SUFFIX = "log1p_CP10K"

print("Metacell input directory:", METACELL_INPUT_DIR)
print("Metacell input directory exists:", METACELL_INPUT_DIR.exists())
print("Gene-symbol map AnnData:", GENE_SYMBOL_MAP_H5AD)
print("Gene-symbol map AnnData exists:", GENE_SYMBOL_MAP_H5AD.exists())
print("ARACNe3 binary:", ARACNE3_BIN)
print("ARACNe3 binary exists:", ARACNE3_BIN.exists())
print("Notebook 03 output directory:", OUTDIR)"""
    ),
    markdown(
        """## 3. Discover metacell matrices from notebook 02

Notebook 02 exports `HT29_TReK_<group>_metacells.tsv` files with genes as rows and metacells as columns. The default HT29 run should include `1d`, `4d`, and `all_exported`.
"""
    ),
    code(
        r"""if not METACELL_INPUT_DIR.exists():
    raise FileNotFoundError(
        f"Metacell input directory not found:\n{METACELL_INPUT_DIR}\n\n"
        "Run notebook 02 first, or update METACELL_INPUT_DIR."
    )

metacell_files = sorted(METACELL_INPUT_DIR.glob(METACELL_FILE_PATTERN))

if len(metacell_files) == 0:
    print("No files matched the expected pattern.")
    print("Directory searched:", METACELL_INPUT_DIR)
    print("Expected pattern:", METACELL_FILE_PATTERN)
    print("\nFiles actually present:")
    for path in sorted(METACELL_INPUT_DIR.glob("*")):
        print("-", path.name)
    raise FileNotFoundError(
        f"No metacell matrices found in {METACELL_INPUT_DIR} matching {METACELL_FILE_PATTERN}"
    )

include_groups = None if INCLUDE_GROUPS is None else set(INCLUDE_GROUPS)
exclude_groups = set(EXCLUDE_GROUPS)

run_records = []
prefix = "HT29_TReK_"
suffix = "_metacells"

for matrix_path in metacell_files:
    file_stem = matrix_path.stem
    if not file_stem.startswith(prefix) or not file_stem.endswith(suffix):
        print(f"Skipping unexpected filename: {matrix_path.name}")
        continue

    group_label = file_stem[len(prefix):-len(suffix)]
    safe_group = sanitize_label(group_label)

    if include_groups is not None and group_label not in include_groups and safe_group not in include_groups:
        continue
    if group_label in exclude_groups or safe_group in exclude_groups:
        continue

    run_label = sanitize_label(f"HT29_TReK_{safe_group}")

    run_records.append(
        {
            "project": "HT29_TReK",
            "metacell_group": group_label,
            "safe_group": safe_group,
            "run_label": run_label,
            "metacell_matrix_path": matrix_path,
        }
    )

if len(run_records) == 0:
    raise ValueError("No ARACNe3 run records were created after applying group filters.")

runs_df = pd.DataFrame(run_records).sort_values("run_label").reset_index(drop=True)

print(f"Discovered {runs_df.shape[0]} metacell matrices for ARACNe3:")
display(runs_df)"""
    ),
    markdown(
        """## 4. Inspect matrix shape and gene identifiers

This checks that the exported matrices are readable and flags whether row names look like Ensembl IDs. pyVIPER regulator lists are gene-symbol based, so Ensembl-like row names need mapping before regulator intersection.
"""
    ),
    code(
        r"""matrix_summary_records = []

for row in runs_df.itertuples(index=False):
    counts = read_count_matrix(
        row.metacell_matrix_path,
        orientation=MATRIX_ORIENTATION,
    )
    gene_style = summarize_gene_identifier_style(counts.index)
    matrix_summary_records.append(
        {
            "run_label": row.run_label,
            "metacell_group": row.metacell_group,
            "matrix_path": str(row.metacell_matrix_path),
            "n_genes_raw": counts.shape[0],
            "n_metacells_raw": counts.shape[1],
            **gene_style,
        }
    )

matrix_summary = pd.DataFrame(matrix_summary_records)
matrix_summary_path = OUT_SUMMARY_DIR / "HT29_TReK_metacell_matrix_discovery_summary.tsv"
matrix_summary.to_csv(matrix_summary_path, sep="\t", index=False)

print("Saved:", matrix_summary_path)
display(matrix_summary)"""
    ),
    markdown(
        """## 5. Build a gene-symbol lookup

The first choice is the notebook 01 AnnData object because it carries the same gene universe used by notebook 02. If that does not contain useful symbol metadata, set `GENE_SYMBOL_MAP_TSV` to a two-column TSV such as `ensembl_id<TAB>gene_symbol`.
"""
    ),
    code(
        r"""gene_symbol_map = {}
map_source_records = []

if GENE_SYMBOL_MAP_H5AD.is_file():
    h5ad_map = load_gene_symbol_map_from_h5ad(GENE_SYMBOL_MAP_H5AD)
    gene_symbol_map.update(h5ad_map)
    map_source_records.append(
        {
            "source_type": "h5ad",
            "source_path": str(GENE_SYMBOL_MAP_H5AD),
            "n_lookup_entries": len(h5ad_map),
        }
    )
else:
    print("AnnData gene-symbol map source not found:", GENE_SYMBOL_MAP_H5AD)

if GENE_SYMBOL_MAP_TSV is not None:
    tsv_map = load_gene_symbol_map_from_tsv(
        GENE_SYMBOL_MAP_TSV,
        source_column=GENE_SYMBOL_MAP_SOURCE_COLUMN,
        symbol_column=GENE_SYMBOL_MAP_SYMBOL_COLUMN,
    )
    gene_symbol_map.update(tsv_map)
    map_source_records.append(
        {
            "source_type": "tsv",
            "source_path": str(GENE_SYMBOL_MAP_TSV),
            "n_lookup_entries": len(tsv_map),
        }
    )

map_source_summary = pd.DataFrame(map_source_records)

if len(gene_symbol_map) == 0:
    print("No gene-symbol lookup was loaded. Matrix row names will be used as-is.")
else:
    print(f"Loaded {len(gene_symbol_map):,} total gene-symbol lookup entries.")

display(map_source_summary)"""
    ),
    markdown(
        """## 6. Prepare ARACNe3 expression matrices

Each metacell count matrix is mapped to gene symbols where possible, filtered, library-size normalized to CP10K, log1p transformed, and written as genes x metacells.
"""
    ),
    code(
        r"""TARGET_SUM = 1e4
LOG1P = True
MIN_NONZERO_SAMPLES = 5
MIN_TOTAL_COUNTS = 10
MIN_VARIANCE = 1e-12

expression_files = {}
expression_summary_records = []
mapping_summary_records = []

for row in runs_df.itertuples(index=False):
    print("=" * 80)
    print("Preparing expression matrix")
    print("Run label:", row.run_label)
    print("Metacell group:", row.metacell_group)
    print("Input:", row.metacell_matrix_path)

    counts = read_count_matrix(
        row.metacell_matrix_path,
        orientation=MATRIX_ORIENTATION,
    )

    mapped_counts, mapping_report = map_gene_index_to_symbols(
        counts,
        gene_symbol_map=gene_symbol_map,
        keep_unmapped=True,
        collapse="sum",
    )

    mapping_report_path = OUT_SUMMARY_DIR / f"{row.run_label}_gene_mapping_report.tsv"
    mapping_report.to_csv(mapping_report_path, sep="\t", index=False)

    expr = prepare_aracne_expression(
        counts_genes_by_samples=mapped_counts,
        target_sum=TARGET_SUM,
        log1p=LOG1P,
        min_nonzero_samples=MIN_NONZERO_SAMPLES,
        min_total_counts=MIN_TOTAL_COUNTS,
        min_variance=MIN_VARIANCE,
    )

    expr_path = OUT_EXPR_DIR / f"{row.run_label}_{EXPRESSION_SUFFIX}.tsv"
    write_expression_matrix(expr, expr_path)
    expression_files[row.run_label] = expr_path

    raw_gene_style = summarize_gene_identifier_style(counts.index)
    expression_gene_style = summarize_gene_identifier_style(expr.index)

    n_collapsed_duplicates = int(
        mapping_report.loc[mapping_report["retained"], "mapped_gene"].astype(str).duplicated().sum()
    )

    mapping_summary_records.append(
        {
            "run_label": row.run_label,
            "mapping_report_path": str(mapping_report_path),
            "n_input_genes": counts.shape[0],
            "n_retained_after_mapping": int(mapping_report["retained"].sum()),
            "n_mapped_reference": int((mapping_report["mapping_status"] == "mapped_reference").sum()),
            "n_identity": int((mapping_report["mapping_status"] == "identity").sum()),
            "n_collapsed_duplicate_gene_names": n_collapsed_duplicates,
            "n_genes_after_mapping": mapped_counts.shape[0],
        }
    )

    expression_summary_records.append(
        {
            "run_label": row.run_label,
            "metacell_group": row.metacell_group,
            "metacell_matrix_path": str(row.metacell_matrix_path),
            "expr_path": str(expr_path),
            "n_genes_raw": counts.shape[0],
            "n_metacells_raw": counts.shape[1],
            "n_genes_after_mapping": mapped_counts.shape[0],
            "n_genes_after_filtering": expr.shape[0],
            "n_metacells_after_filtering": expr.shape[1],
            "raw_ensembl_like_fraction": raw_gene_style["ensembl_like_fraction"],
            "expr_ensembl_like_fraction": expression_gene_style["ensembl_like_fraction"],
            "expr_example_genes": expression_gene_style["example_genes"],
        }
    )

    print("Raw matrix:", counts.shape)
    print("After gene-name mapping:", mapped_counts.shape)
    print("Normalized expression:", expr.shape)
    print("Saved:", expr_path)

expression_summary = pd.DataFrame(expression_summary_records)
mapping_summary = pd.DataFrame(mapping_summary_records)

expression_summary_path = OUT_SUMMARY_DIR / "HT29_TReK_expression_summary.tsv"
mapping_summary_path = OUT_SUMMARY_DIR / "HT29_TReK_gene_mapping_summary.tsv"

expression_summary.to_csv(expression_summary_path, sep="\t", index=False)
mapping_summary.to_csv(mapping_summary_path, sep="\t", index=False)

print("Expression summary saved:", expression_summary_path)
print("Gene mapping summary saved:", mapping_summary_path)

display(expression_summary)
display(mapping_summary)"""
    ),
    markdown(
        """## 7. Build regulator files

This creates one regulator file per expression matrix and regulator type. Genes that appear in multiple pyVIPER groups are assigned to one group only, using the same balanced de-duplication strategy as the template project.
"""
    ),
    code(
        r"""REGULATOR_GROUPS_BY_TYPE = {
    "tfs": ["tfs"],
    "cotfs": ["cotfs"],
    "sig": ["sig"],
    "surf": ["surf"],
}

REGULATOR_TYPE_ORDER = list(REGULATOR_GROUPS_BY_TYPE.keys())
REGULATOR_SPECIES = "human"
MIN_REGULATORS_PER_TYPE = 25

candidate_regulators_by_type = {}

for regulator_type, groups in REGULATOR_GROUPS_BY_TYPE.items():
    print("\n" + "=" * 80)
    print(f"Loading regulator type: {regulator_type}")
    print(f"pyVIPER groups: {groups}")
    candidate_regs = load_regulators_from_pyviper_groups(
        groups=groups,
        species=REGULATOR_SPECIES,
    )
    candidate_regulators_by_type[regulator_type] = sorted(set(candidate_regs))
    print("Candidate regulators:", len(candidate_regulators_by_type[regulator_type]))


regulator_files = {}
regulator_summary_records = []

for run_label, expr_path in expression_files.items():
    print("\n" + "#" * 80)
    print("Processing expression matrix:", run_label)
    print("Expression path:", expr_path)

    expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    print("Expression matrix shape:", expr.shape)

    intersected_regulators_by_type = {}
    overlap_records = []

    for regulator_type, candidate_regs in candidate_regulators_by_type.items():
        regs_in_expr = intersect_regulators_with_expression(
            regulators=candidate_regs,
            expr_genes_by_samples=expr,
            min_regulators=0,
        )
        intersected_regulators_by_type[regulator_type] = sorted(set(regs_in_expr))
        overlap_records.append(
            {
                "run_label": run_label,
                "regulator_type": regulator_type,
                "n_candidate_regulators": len(candidate_regs),
                "n_regulators_in_expression": len(regs_in_expr),
            }
        )

    overlap_df = pd.DataFrame(overlap_records)
    display(overlap_df)

    low_overlap = overlap_df.loc[
        overlap_df["n_regulators_in_expression"] < MIN_REGULATORS_PER_TYPE
    ]

    if not low_overlap.empty:
        display(low_overlap)
        gene_style = summarize_gene_identifier_style(expr.index)
        raise ValueError(
            f"Regulator overlap is too small for {run_label}. "
            "If expression row names are Ensembl IDs, provide a symbol map via "
            "GENE_SYMBOL_MAP_H5AD or GENE_SYMBOL_MAP_TSV. "
            f"Expression gene identifier summary: {gene_style}"
        )

    pre_counts = {
        regulator_type: len(genes)
        for regulator_type, genes in intersected_regulators_by_type.items()
    }

    gene_membership = {}
    for regulator_type, genes in intersected_regulators_by_type.items():
        for gene in genes:
            gene_membership.setdefault(gene, []).append(regulator_type)

    duplicated_genes = {
        gene: regulator_types
        for gene, regulator_types in gene_membership.items()
        if len(regulator_types) > 1
    }

    print("\nRegulators before de-duplication:")
    for regulator_type in REGULATOR_TYPE_ORDER:
        print(f"  {regulator_type}: {pre_counts[regulator_type]}")
    print("Unique genes across all groups before de-duplication:", len(gene_membership))
    print("Genes present in more than one regulator group:", len(duplicated_genes))

    exclusive_regulators_by_type, assignment_df = make_balanced_exclusive_regulator_sets(
        regulators_by_type=intersected_regulators_by_type,
        regulator_type_order=REGULATOR_TYPE_ORDER,
    )

    post_counts = {
        regulator_type: len(genes)
        for regulator_type, genes in exclusive_regulators_by_type.items()
    }

    all_final_genes = []
    for genes in exclusive_regulators_by_type.values():
        all_final_genes.extend(genes)

    n_final_duplicates = int(pd.Series(all_final_genes).duplicated().sum())

    print("\nRegulators after de-duplication and balancing:")
    for regulator_type in REGULATOR_TYPE_ORDER:
        print(f"  {regulator_type}: {post_counts[regulator_type]}")
    print("Final duplicated genes across regulator files:", n_final_duplicates)

    if n_final_duplicates > 0:
        raise ValueError(f"Duplicated genes remain after de-duplication for {run_label}.")

    regulator_files[run_label] = {}

    for regulator_type in REGULATOR_TYPE_ORDER:
        reg_path = OUT_REG_DIR / f"{run_label}_{regulator_type}_regulators.txt"
        write_regulator_list(
            regulators=exclusive_regulators_by_type[regulator_type],
            output_path=reg_path,
        )
        regulator_files[run_label][regulator_type] = reg_path
        print(f"Saved {regulator_type} regulators:", reg_path)

    assignment_path = OUT_REG_DIR / f"{run_label}_duplicated_regulator_assignments.tsv"
    assignment_df.to_csv(assignment_path, sep="\t", index=False)
    print("Saved duplicated regulator assignment report:", assignment_path)

    regulator_summary_records.append(
        {
            "run_label": run_label,
            "n_expression_genes": expr.shape[0],
            "n_expression_samples": expr.shape[1],
            "n_unique_regulators_before_dedup": len(gene_membership),
            "n_duplicated_regulators_before_dedup": len(duplicated_genes),
            "n_final_duplicates": n_final_duplicates,
            "assignment_path": str(assignment_path),
            **{f"pre_{key}": value for key, value in pre_counts.items()},
            **{f"post_{key}": value for key, value in post_counts.items()},
        }
    )

regulator_summary = pd.DataFrame(regulator_summary_records)
regulator_summary_path = OUT_SUMMARY_DIR / "HT29_TReK_regulator_summary.tsv"
regulator_summary.to_csv(regulator_summary_path, sep="\t", index=False)

print("Regulator summary saved:", regulator_summary_path)
display(regulator_summary)"""
    ),
    markdown(
        """## 8. Validate inputs and write the ARACNe3 run manifest

The manifest is a concrete checklist of every expression matrix x regulator type job. It should agree with the SLURM array mapping used by `run_aracne3.sh`.
"""
    ),
    code(
        r"""N_SUBNETWORKS = 100
THREADS = 8
SEED = 42
ALPHA = 0.25
ALPHA_LABEL = str(ALPHA).replace(".", "p")

manifest_records = []
validation_records = []

for run_label, expr_path in expression_files.items():
    for regulator_type in REGULATOR_TYPE_ORDER:
        regulator_path = regulator_files[run_label][regulator_type]

        validation = validate_aracne_inputs(
            expr_path=expr_path,
            regulator_path=regulator_path,
            min_regulators=MIN_REGULATORS_PER_TYPE,
        )
        validation_records.append(
            {
                "run_label": run_label,
                "regulator_type": regulator_type,
                **validation,
            }
        )

        output_dir = OUT_NET_BASE_DIR / run_label / regulator_type
        run_id = f"{run_label}_{regulator_type}_x{N_SUBNETWORKS}_alpha{ALPHA_LABEL}_seed{SEED}"
        command = build_aracne3_command(
            aracne3_bin=ARACNE3_BIN,
            expr_path=expr_path,
            regulator_path=regulator_path,
            output_dir=output_dir,
            run_id=run_id,
            n_subnetworks=N_SUBNETWORKS,
            threads=THREADS,
            seed=SEED,
            alpha=ALPHA,
        )

        manifest_records.append(
            {
                "array_task_id": len(manifest_records),
                "run_label": run_label,
                "regulator_type": regulator_type,
                "expression_path": str(expr_path),
                "regulator_path": str(regulator_path),
                "output_dir": str(output_dir),
                "run_id": run_id,
                "n_subnetworks": N_SUBNETWORKS,
                "threads": THREADS,
                "seed": SEED,
                "alpha": ALPHA,
                "command": format_command(command),
            }
        )

validation_summary = pd.DataFrame(validation_records)
manifest_df = pd.DataFrame(manifest_records)

validation_summary_path = OUT_SUMMARY_DIR / "HT29_TReK_aracne3_input_validation.tsv"
manifest_path = OUT_JOB_DIR / "HT29_TReK_aracne3_run_manifest.tsv"

validation_summary.to_csv(validation_summary_path, sep="\t", index=False)
manifest_df.to_csv(manifest_path, sep="\t", index=False)

print("Validation summary saved:", validation_summary_path)
print("Run manifest saved:", manifest_path)

array_max = manifest_df["array_task_id"].max()
run_script = PROJECT_ROOT / "analysis" / "scripts" / "run_aracne3.sh"
submit_script = PROJECT_ROOT / "analysis" / "scripts" / "submit_aracne3_array.sh"

print("\nSubmit ARACNe3 jobs with the helper script:")
print(f"bash {submit_script}")
print("\nOr submit manually with the numeric array range:")
print(f"sbatch --array=0-{array_max} {run_script}")
print("\nOptional quick test of the first array task:")
print(f"SLURM_ARRAY_TASK_ID=0 bash {run_script}")

display(validation_summary)
display(manifest_df)"""
    ),
    markdown(
        """## 9. Optional one-job smoke test

Leave this disabled for normal notebook runs. If the ARACNe3 binary is available in the active environment, enabling this runs a single tiny network with one subnetwork.
"""
    ),
    code(
        r"""RUN_ARACNE3_SMOKE_TEST = False
SMOKE_N_SUBNETWORKS = 1

if RUN_ARACNE3_SMOKE_TEST:
    first_job = manifest_df.iloc[0]
    smoke_output_dir = Path(first_job["output_dir"]) / "smoke_test"
    smoke_run_id = f"{first_job['run_id']}_smoke"
    smoke_command = build_aracne3_command(
        aracne3_bin=ARACNE3_BIN,
        expr_path=first_job["expression_path"],
        regulator_path=first_job["regulator_path"],
        output_dir=smoke_output_dir,
        run_id=smoke_run_id,
        n_subnetworks=SMOKE_N_SUBNETWORKS,
        threads=min(THREADS, 4),
        seed=SEED,
        alpha=ALPHA,
    )
    print(format_command(smoke_command))
    smoke_summary = run_aracne3(
        command=smoke_command,
        output_dir=smoke_output_dir,
        run_id=smoke_run_id,
        check=True,
    )
    display(pd.Series(smoke_summary))
else:
    print("Skipping ARACNe3 smoke test.")"""
    ),
    markdown(
        """## 10. Session info
"""
    ),
    code(
        r"""try:
    import session_info

    session_info.show()
except ImportError:
    print("session_info is not installed in this environment.")"""
    ),
]


notebook = {
    "cells": cells,
    "metadata": {
        "kernelspec": {
            "display_name": "ht29_trek",
            "language": "python",
            "name": "ht29_trek",
        },
        "language_info": {
            "codemirror_mode": {"name": "ipython", "version": 3},
            "file_extension": ".py",
            "mimetype": "text/x-python",
            "name": "python",
            "nbconvert_exporter": "python",
            "pygments_lexer": "ipython3",
            "version": "3",
        },
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}


def main() -> None:
    NOTEBOOK_PATH.parent.mkdir(parents=True, exist_ok=True)
    with NOTEBOOK_PATH.open("w", encoding="utf-8") as handle:
        json.dump(notebook, handle, indent=1)
        handle.write("\n")
    print(f"Wrote {NOTEBOOK_PATH}")


if __name__ == "__main__":
    main()
