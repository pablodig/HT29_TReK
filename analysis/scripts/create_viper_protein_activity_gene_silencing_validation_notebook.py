#!/usr/bin/env python3
"""Create the compact HT29 TReK VIPER/gene-silencing validation notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path(
    "analysis/notebooks/07_ht29_trek_viper_protein_activity_gene_silencing_validation.ipynb"
)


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
        """# Viper protein activity and gene silencing validation

This notebook is a compact replacement for the identity-matrix pieces of notebook 06.

Goal:

1. Find the top 100 silenced genes at `1d` and `4d` from the expression AnnData.
2. Build expression identity matrices for those genes.
3. Build VIPER protein-activity identity matrices using the exact same genes.

Matrix values are baseline-relative z-scores, so negative values mean lower expression or lower VIPER activity after silencing.
"""
    ),
    code(
        r"""# Imports
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse

import matplotlib.pyplot as plt
from IPython.display import display


# Plotting defaults
sns.set_theme(style="white", context="notebook")
pd.set_option("display.max_columns", 120)
pd.set_option("display.max_rows", 120)


# Dataset paths
PROJECT_ROOT = Path("/groups/ac2248_gp/pd2853/projects/HT29_TReK")
DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged")

EXPRESSION_H5AD_PATH = (
    DATA_ROOT
    / "analysis"
    / "initial_matrix_exploration"
    / "HT29_TReK_qc_gene_level_perturbation_cells.h5ad"
)

ACTIVITY_H5AD_PATH = (
    DATA_ROOT
    / "analysis"
    / "05_single_cell_viper_activity_inference"
    / "matrices"
    / "HT29_TReK_single_cell_viper_activity.h5ad"
)


# Analysis settings
TIMEPOINTS = ["1d", "4d"]
TIMEPOINT_COL = "timepoint"
PERTURBATION_COL = "legacy_silenced_gene"

TOP_N = 100
MIN_CELLS = 30
NORMALIZE_TARGET_SUM = 10_000
HEATMAP_LABEL_EVERY_N = 4

CONTROL_LABELS = {
    "CONTROL",
    "Control",
    "sgCtrl",
    "sgCtrls",
    "NonTargeting",
    "NonTargetingControl",
    "NTC",
    "SCRAMBLED",
    "scrambled",
    "control",
    "negative_control",
}

EXCLUDE_LABELS = {
    "NA",
    "UNASSIGNED",
    "LEGACY_MISSING",
    "MULTIPLE_GUIDES",
    "MULTI_GUIDE_MULTI_GENE",
    "nan",
    "None",
}


# Optional figure saving; leave off to avoid unnecessary outputs
SAVE_FIGURES = False
FIGURE_DIR = PROJECT_ROOT / "analysis" / "results" / "07_viper_protein_activity_gene_silencing_validation"
"""
    ),
    code(
        r"""# Load expression and VIPER protein activity objects
adata_expr = ad.read_h5ad(EXPRESSION_H5AD_PATH)
adata_activity = ad.read_h5ad(ACTIVITY_H5AD_PATH)


# Keep gene and regulator names unique
adata_expr.var_names_make_unique()
adata_activity.var_names_make_unique()


# Align cells shared by expression and activity matrices
adata_expr.obs_names = adata_expr.obs_names.astype(str)
adata_activity.obs_names = adata_activity.obs_names.astype(str)

shared_cells = pd.Index(adata_activity.obs_names).intersection(pd.Index(adata_expr.obs_names))
adata_expr = adata_expr[shared_cells, :].copy()
adata_activity = adata_activity[shared_cells, :].copy()


# Keep only the metadata used below
obs = adata_activity.obs[[TIMEPOINT_COL, PERTURBATION_COL]].copy()
obs[TIMEPOINT_COL] = obs[TIMEPOINT_COL].astype(str)
obs[PERTURBATION_COL] = obs[PERTURBATION_COL].astype(str)


# Genes must be present in expression and VIPER activity to compare both matrices
common_genes = sorted(set(adata_expr.var_names.astype(str)) & set(adata_activity.var_names.astype(str)))

print("Expression object:", adata_expr)
print("VIPER activity object:", adata_activity)
print("Shared cells:", len(shared_cells))
print("Genes shared between expression and VIPER activity:", len(common_genes))
"""
    ),
    code(
        r"""# Pick the expression matrix used for gene-level validation
expression_X = adata_expr.layers["counts"] if "counts" in adata_expr.layers else adata_expr.X


# Use total_counts when available, otherwise compute library size from the selected expression matrix
if "total_counts" in adata_expr.obs.columns:
    total_counts = pd.to_numeric(adata_expr.obs["total_counts"], errors="coerce").to_numpy(dtype=float)
else:
    total_counts = np.asarray(expression_X.sum(axis=1)).ravel().astype(float)


# Map names to matrix columns
expression_gene_to_idx = {gene: i for i, gene in enumerate(adata_expr.var_names.astype(str))}
activity_gene_to_idx = {gene: i for i, gene in enumerate(adata_activity.var_names.astype(str))}


# Cache vectors so repeated heatmap calculations stay fast
expression_cache = {}
activity_cache = {}


def column_vector(matrix, column_index):
    # Extract one matrix column as a dense numpy vector
    values = matrix[:, column_index]
    if sparse.issparse(values):
        values = values.toarray()
    return np.asarray(values).ravel().astype(float)


def expression_vector(gene):
    # Return log-normalized expression for one gene
    if gene not in expression_cache:
        raw = column_vector(expression_X, expression_gene_to_idx[gene])
        cpm = np.divide(raw, total_counts, out=np.zeros_like(raw, dtype=float), where=total_counts > 0)
        expression_cache[gene] = np.log1p(cpm * NORMALIZE_TARGET_SUM)
    return expression_cache[gene]


def activity_vector(gene):
    # Return VIPER protein activity for one regulator
    if gene not in activity_cache:
        activity_cache[gene] = column_vector(adata_activity.X, activity_gene_to_idx[gene])
    return activity_cache[gene]


def baseline_indices(timepoint, perturbation):
    # Prefer same-timepoint controls; otherwise use all other same-timepoint perturbations
    same_timepoint = obs[TIMEPOINT_COL].eq(timepoint)
    controls = same_timepoint & obs[PERTURBATION_COL].isin(CONTROL_LABELS)
    if controls.sum() >= MIN_CELLS:
        return np.flatnonzero(controls.to_numpy())
    background = same_timepoint & obs[PERTURBATION_COL].ne(perturbation)
    return np.flatnonzero(background.to_numpy())


def change_zscore(values, group_idx, background_idx):
    # Negative values mean the group is lower than its baseline
    group_mean = float(np.mean(values[group_idx]))
    background_mean = float(np.mean(values[background_idx]))
    background_sd = float(np.std(values[background_idx], ddof=1))
    return (group_mean - background_mean) / background_sd if background_sd > 0 else np.nan
"""
    ),
    code(
        r"""# Identify perturbation groups with enough cells and matching expression/activity genes
records = []
valid_obs = obs.loc[
    obs[TIMEPOINT_COL].isin(TIMEPOINTS)
    & ~obs[PERTURBATION_COL].isin(EXCLUDE_LABELS)
    & obs[PERTURBATION_COL].isin(common_genes)
]


# Score each targeted gene by its own expression decrease
for (timepoint, gene), cell_labels in valid_obs.groupby([TIMEPOINT_COL, PERTURBATION_COL], observed=True).groups.items():
    group_idx = obs.index.get_indexer(cell_labels)
    background_idx = baseline_indices(timepoint, gene)

    if len(group_idx) < MIN_CELLS or len(background_idx) < MIN_CELLS:
        continue

    diagonal_score = change_zscore(expression_vector(gene), group_idx, background_idx)

    records.append(
        {
            "timepoint": timepoint,
            "gene": gene,
            "n_cells": len(group_idx),
            "n_baseline_cells": len(background_idx),
            "expression_silencing_zscore": diagonal_score,
        }
    )


# Keep the top 100 expression-silenced genes per timepoint
silencing_diagonal = pd.DataFrame(records).sort_values(
    ["timepoint", "expression_silencing_zscore"],
    ascending=[True, True],
)

top_silenced = (
    silencing_diagonal
    .groupby("timepoint", observed=True)
    .head(TOP_N)
    .reset_index(drop=True)
)

display(top_silenced)
"""
    ),
    code(
        r"""def identity_matrices_for_timepoint(timepoint, genes):
    # Build expression and VIPER identity matrices with the exact same rows and columns
    expression_matrix = pd.DataFrame(np.nan, index=genes, columns=genes)
    activity_matrix = pd.DataFrame(np.nan, index=genes, columns=genes)

    for source_gene in genes:
        group_mask = obs[TIMEPOINT_COL].eq(timepoint) & obs[PERTURBATION_COL].eq(source_gene)
        group_idx = np.flatnonzero(group_mask.to_numpy())
        background_idx = baseline_indices(timepoint, source_gene)

        for measured_gene in genes:
            expression_matrix.loc[source_gene, measured_gene] = change_zscore(
                expression_vector(measured_gene),
                group_idx,
                background_idx,
            )
            activity_matrix.loc[source_gene, measured_gene] = change_zscore(
                activity_vector(measured_gene),
                group_idx,
                background_idx,
            )

    return expression_matrix, activity_matrix


def plot_identity_pair(timepoint, expression_matrix, activity_matrix):
    # Use one shared color scale so expression and activity are visually comparable
    values = np.concatenate([
        expression_matrix.to_numpy(dtype=float).ravel(),
        activity_matrix.to_numpy(dtype=float).ravel(),
    ])
    color_limit = np.nanpercentile(np.abs(values), 98)
    color_limit = max(1.0, float(color_limit))

    fig, axes = plt.subplots(1, 2, figsize=(22, 10), constrained_layout=True)

    sns.heatmap(
        expression_matrix,
        cmap="vlag",
        center=0,
        vmin=-color_limit,
        vmax=color_limit,
        xticklabels=HEATMAP_LABEL_EVERY_N,
        yticklabels=HEATMAP_LABEL_EVERY_N,
        cbar_kws={"label": "Expression z-score vs baseline"},
        ax=axes[0],
    )
    axes[0].set_title(f"{timepoint} expression identity matrix")
    axes[0].set_xlabel("Measured gene")
    axes[0].set_ylabel("Silenced gene")

    sns.heatmap(
        activity_matrix,
        cmap="vlag",
        center=0,
        vmin=-color_limit,
        vmax=color_limit,
        xticklabels=HEATMAP_LABEL_EVERY_N,
        yticklabels=HEATMAP_LABEL_EVERY_N,
        cbar_kws={"label": "VIPER activity z-score vs baseline"},
        ax=axes[1],
    )
    axes[1].set_title(f"{timepoint} VIPER activity identity matrix")
    axes[1].set_xlabel("Measured regulator")
    axes[1].set_ylabel("Silenced gene")

    for ax in axes:
        ax.tick_params(axis="x", labelrotation=90, labelsize=6)
        ax.tick_params(axis="y", labelrotation=0, labelsize=6)

    if SAVE_FIGURES:
        FIGURE_DIR.mkdir(parents=True, exist_ok=True)
        fig.savefig(FIGURE_DIR / f"identity_matrices_{timepoint}.png", dpi=300)

    plt.show()


# Build and plot 1d and 4d matrices
identity_matrices = {}

for timepoint in TIMEPOINTS:
    genes = top_silenced.loc[top_silenced["timepoint"].eq(timepoint), "gene"].tolist()
    expression_matrix, activity_matrix = identity_matrices_for_timepoint(timepoint, genes)
    identity_matrices[timepoint] = {
        "genes": genes,
        "expression": expression_matrix,
        "viper_activity": activity_matrix,
    }
    plot_identity_pair(timepoint, expression_matrix, activity_matrix)


# Quick diagonal comparison for the selected genes
diagonal_summary = []
for timepoint, matrices in identity_matrices.items():
    genes = matrices["genes"]
    for gene in genes:
        diagonal_summary.append(
            {
                "timepoint": timepoint,
                "gene": gene,
                "expression_silencing_zscore": matrices["expression"].loc[gene, gene],
                "viper_activity_zscore": matrices["viper_activity"].loc[gene, gene],
            }
        )

diagonal_summary = pd.DataFrame(diagonal_summary)
display(diagonal_summary)
"""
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
            "version": "3.12",
        },
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}


NOTEBOOK_PATH.parent.mkdir(parents=True, exist_ok=True)
NOTEBOOK_PATH.write_text(json.dumps(notebook, indent=1) + "\n")
print(f"Wrote {NOTEBOOK_PATH}")
