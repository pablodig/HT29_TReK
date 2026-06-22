#!/usr/bin/env python3
"""Create the initial HT29 TReK matrix exploration notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path("analysis/notebooks/01_ht29_trek_matrix_initial_exploration.ipynb")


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
        """# HT29 TReK matrix initial exploration

This notebook is a structured first pass over the generated HT29 TReK matrices.

1. Check that the final aggregated 10x matrix folders and legacy assignment TSVs exist.
2. Load the 1d and 4d matrices as AnnData objects.
3. Join per-cell legacy silenced-gene assignments by Cell Ranger barcode.
4. Inspect matrix shape, QC metrics, sample composition, and assignment status.
5. Optionally write an analysis-ready `.h5ad` for downstream workflows.

The raw FASTQ preprocessing workflow is documented in `preprocessing/README.md`.
"""
    ),
    code(
        """from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

import matplotlib.pyplot as plt

RANDOM_STATE = 42
np.random.seed(RANDOM_STATE)

DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data/HT29_TReK")
OUTPUT_DIR = DATA_ROOT / "analysis" / "initial_matrix_exploration"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

TIMEPOINTS = ["1d", "4d"]
OUTPUT_IDS = {timepoint: f"HT29_{timepoint}" for timepoint in TIMEPOINTS}

MATRIX_DIRS = {
    "1d": DATA_ROOT / "HT29_1d" / "outs" / "count" / "filtered_feature_bc_matrix",
    "4d": DATA_ROOT / "HT29_4d" / "outs" / "count" / "filtered_feature_bc_matrix",
}

ASSIGNMENT_TSVS = {
    "1d": DATA_ROOT / "HT29_1d" / "HT29_1d_legacy_guide_assignments.tsv",
    "4d": DATA_ROOT / "HT29_4d" / "HT29_4d_legacy_guide_assignments.tsv",
}

SUMMARY_TSVS = {
    "1d": DATA_ROOT / "HT29_1d" / "HT29_1d_legacy_guide_assignment_summary.tsv",
    "4d": DATA_ROOT / "HT29_4d" / "HT29_4d_legacy_guide_assignment_summary.tsv",
}

path_check = pd.DataFrame(
    [
        {
            "timepoint": timepoint,
            "output_id": OUTPUT_IDS[timepoint],
            "matrix_dir": MATRIX_DIRS[timepoint],
            "matrix_dir_exists": MATRIX_DIRS[timepoint].is_dir(),
            "barcodes": (MATRIX_DIRS[timepoint] / "barcodes.tsv.gz").is_file(),
            "features": (MATRIX_DIRS[timepoint] / "features.tsv.gz").is_file(),
            "matrix": (MATRIX_DIRS[timepoint] / "matrix.mtx.gz").is_file(),
            "assignments": ASSIGNMENT_TSVS[timepoint].is_file(),
            "summary": SUMMARY_TSVS[timepoint].is_file(),
        }
        for timepoint in TIMEPOINTS
    ]
)

path_check"""
    ),
    markdown(
        """## 1. Inspect assignment summaries

The mapper wrote one compact summary per aggregate. These are useful before loading the full matrices because they confirm the matrix cell count, barcode lookup mode, and whether any legacy singlet guide names were missing from the feature reference.
"""
    ),
    code(
        """summary_tables = {}

for timepoint, path in SUMMARY_TSVS.items():
    if not path.is_file():
        raise FileNotFoundError(f"Missing summary file for {timepoint}: {path}")
    summary_tables[timepoint] = pd.read_csv(path, sep="\\t")

summary_wide = (
    pd.concat(
        [df.assign(timepoint=timepoint) for timepoint, df in summary_tables.items()],
        ignore_index=True,
    )
    .pivot(index="metric", columns="timepoint", values="value")
)

summary_wide"""
    ),
    markdown(
        """## 2. Load matrices and join legacy assignments

Cell Ranger stores filtered matrices as feature x cell Matrix Market files. `scanpy.read_10x_mtx` loads them as AnnData with cells in `.obs` and genes in `.var`. The legacy assignment TSV is then joined by the unmodified Cell Ranger barcode.
"""
    ),
    code(
        """def resolve_matrix_dir(path: Path) -> Path:
    candidates = [
        path,
        path / "filtered_feature_bc_matrix",
        path / "count" / "filtered_feature_bc_matrix",
        path / "outs" / "filtered_feature_bc_matrix",
        path / "outs" / "count" / "filtered_feature_bc_matrix",
    ]
    for candidate in candidates:
        if (candidate / "matrix.mtx.gz").is_file() and (candidate / "barcodes.tsv.gz").is_file():
            return candidate
    raise FileNotFoundError(f"Could not find 10x filtered matrix under {path}")


def load_assignment_table(path: Path) -> pd.DataFrame:
    assignments = pd.read_csv(path, sep="\\t")
    required = {"barcode", "legacy_assignment_status", "legacy_silenced_gene"}
    missing = required.difference(assignments.columns)
    if missing:
        raise ValueError(f"{path} is missing required columns: {sorted(missing)}")
    if assignments["barcode"].duplicated().any():
        dupes = assignments.loc[assignments["barcode"].duplicated(), "barcode"].head().tolist()
        raise ValueError(f"Duplicate assignment barcodes in {path}: {dupes}")
    return assignments.set_index("barcode", drop=False)


def load_timepoint(timepoint: str) -> ad.AnnData:
    output_id = OUTPUT_IDS[timepoint]
    matrix_dir = resolve_matrix_dir(MATRIX_DIRS[timepoint])
    assignments = load_assignment_table(ASSIGNMENT_TSVS[timepoint])

    adata_tp = sc.read_10x_mtx(
        matrix_dir,
        var_names="gene_symbols",
        make_unique=True,
        cache=False,
    )

    adata_tp.obs["barcode"] = adata_tp.obs_names.astype(str)
    adata_tp.obs["timepoint"] = timepoint
    adata_tp.obs["output_id"] = output_id

    joined_obs = adata_tp.obs.join(
        assignments.drop(columns=["barcode"]),
        on="barcode",
        how="left",
    )
    joined_obs["legacy_assignment_status"] = joined_obs["legacy_assignment_status"].fillna(
        "NOT_IN_ASSIGNMENT_TSV"
    )

    adata_tp.obs = joined_obs
    adata_tp.obs_names = [f"{output_id}:{barcode}" for barcode in adata_tp.obs["barcode"]]
    adata_tp.obs_names_make_unique()
    adata_tp.var["gene_symbol"] = adata_tp.var_names.astype(str)
    adata_tp.var_names.name = None
    return adata_tp


adatas = {timepoint: load_timepoint(timepoint) for timepoint in TIMEPOINTS}

pd.DataFrame(
    [
        {
            "timepoint": timepoint,
            "n_cells": adata_tp.n_obs,
            "n_genes": adata_tp.n_vars,
            "obs_columns": len(adata_tp.obs.columns),
            "var_columns": len(adata_tp.var.columns),
        }
        for timepoint, adata_tp in adatas.items()
    ]
)"""
    ),
    code(
        """adata = ad.concat(
    adatas,
    label="timepoint_from_concat",
    keys=TIMEPOINTS,
    join="outer",
    index_unique=None,
)

adata.obs["timepoint"] = adata.obs["timepoint"].astype("category")
adata.obs["output_id"] = adata.obs["output_id"].astype("category")
adata.obs["legacy_assignment_status"] = adata.obs["legacy_assignment_status"].astype("category")

adata"""
    ),
    markdown(
        """## 3. Matrix-level QC

This calculates standard per-cell and per-gene QC summaries while keeping the expression matrix sparse. Mitochondrial genes are identified by `MT-` gene-symbol prefix.
"""
    ),
    code(
        """adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True,
)

qc_summary = (
    adata.obs
    .groupby("timepoint", observed=True)
    [["total_counts", "n_genes_by_counts", "pct_counts_mt"]]
    .describe()
)

qc_summary"""
    ),
    code(
        """fig, axes = plt.subplots(1, 3, figsize=(15, 4))

for ax, column, title in zip(
    axes,
    ["total_counts", "n_genes_by_counts", "pct_counts_mt"],
    ["UMIs per cell", "Genes per cell", "Mitochondrial percent"],
):
    adata.obs.boxplot(column=column, by="timepoint", ax=ax, grid=False)
    ax.set_title(title)
    ax.set_xlabel("")
    ax.set_ylabel(column)

fig.suptitle("")
plt.tight_layout()"""
    ),
    markdown(
        """## 4. Assignment and sample composition

These tables check how many matrix cells received a legacy singlet guide, how many are unassigned or ambiguous, and whether the expected seven 4d libraries are present after excluding `HT29_4d_AJ065G`.
"""
    ),
    code(
        """assignment_status_counts = (
    adata.obs
    .groupby(["timepoint", "legacy_assignment_status"], observed=True)
    .size()
    .rename("n_cells")
    .reset_index()
    .sort_values(["timepoint", "n_cells"], ascending=[True, False])
)

assignment_status_counts"""
    ),
    code(
        """sample_counts = (
    adata.obs
    .groupby(["timepoint", "cellranger_id"], dropna=False, observed=True)
    .size()
    .rename("n_cells")
    .reset_index()
    .sort_values(["timepoint", "cellranger_id"])
)

sample_counts"""
    ),
    code(
        """singlet_gene_counts = (
    adata.obs
    .loc[adata.obs["legacy_assignment_status"].astype(str) == "SINGLET"]
    .groupby(["timepoint", "legacy_silenced_gene"], observed=True)
    .size()
    .rename("n_singlet_cells")
    .reset_index()
    .sort_values(["timepoint", "n_singlet_cells"], ascending=[True, False])
)

display(singlet_gene_counts.head(30))

singlet_gene_matrix = (
    singlet_gene_counts
    .pivot_table(
        index="legacy_silenced_gene",
        columns="timepoint",
        values="n_singlet_cells",
        aggfunc="sum",
        fill_value=0,
    )
    .astype(int)
    .sort_values(TIMEPOINTS, ascending=False)
)

singlet_gene_matrix.head(30)"""
    ),
    markdown(
        """## 5. Basic normalization and embedding preview

This is a lightweight exploratory view, not a final integration strategy. The goal is only to see whether the two aggregates have obvious QC or composition issues before more careful perturbation-aware analysis.
"""
    ),
    code(
        """adata_preview = adata.copy()

sc.pp.filter_genes(adata_preview, min_cells=10)
sc.pp.normalize_total(adata_preview, target_sum=1e4)
sc.pp.log1p(adata_preview)
sc.pp.highly_variable_genes(
    adata_preview,
    n_top_genes=3000,
    batch_key="timepoint",
    flavor="seurat",
)

adata_preview = adata_preview[:, adata_preview.var["highly_variable"]].copy()
sc.pp.scale(adata_preview, zero_center=False, max_value=10)
sc.tl.pca(adata_preview, svd_solver="arpack", random_state=RANDOM_STATE)
sc.pp.neighbors(adata_preview, n_neighbors=15, n_pcs=30, random_state=RANDOM_STATE)
sc.tl.umap(adata_preview, random_state=RANDOM_STATE)

adata_preview"""
    ),
    code(
        """sc.pl.umap(
    adata_preview,
    color=["timepoint", "legacy_assignment_status", "total_counts", "pct_counts_mt"],
    wspace=0.35,
)"""
    ),
    markdown(
        """## 6. Save analysis-ready AnnData

The joined object can be written once the basic checks look reasonable. Leave `SAVE_H5AD` as `False` during dry runs if you only want the summaries above.
"""
    ),
    code(
        """SAVE_H5AD = False
COMBINED_H5AD = OUTPUT_DIR / "HT29_TReK_filtered_matrix_with_legacy_assignments.h5ad"

if SAVE_H5AD:
    adata.write_h5ad(COMBINED_H5AD)
    print(f"Saved: {COMBINED_H5AD}")
else:
    print(f"Not saving. Set SAVE_H5AD=True to write: {COMBINED_H5AD}")"""
    ),
]


notebook = {
    "cells": cells,
    "metadata": {
        "kernelspec": {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3",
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
