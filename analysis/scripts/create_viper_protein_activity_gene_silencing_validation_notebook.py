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

1. Score direct target-gene expression decreases in the single-cell expression AnnData.
2. Build all-perturbation expression and VIPER identity overviews for `1d` and `4d`.
3. Select the top VIPER self-inactivated genes and build matched expression/VIPER identity matrices.
4. Keep the Wnt/TGF/MYC and MYC/MAX views comparable to the metacell notebook `07b`.

Matrix values are baseline-relative z-scores, so negative values mean lower expression or lower VIPER activity after silencing.
"""
    ),
    markdown(
        """## 1. Setup and settings

Purpose: load the Python packages, define input paths, and keep the main analysis parameters visible in one place.

Expected output: this section only defines paths, constants, and focus gene sets used later in the notebook.

How to interpret: changing `TOP_N`, `MIN_CELLS`, or the focus gene lists changes which perturbation groups are shown, but it does not change the sign convention. Negative values always mean lower expression or lower inferred VIPER protein activity after perturbation.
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
MAX_HEATMAP_TICK_LABELS = 120
TOP_MODULATORS_PER_TARGET = 15

WNT_TGF_MYC_GENES = [
    "MYC",
    "MAX",
    "CTNNB1",
    "TCF7L2",
    "SMAD2",
    "SMAD3",
    "SMAD4",
    "SOX9",
    "ID2",
]

MYC_MAX_TARGETS = ["MYC", "MAX"]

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
    markdown(
        """## 2. Load and align expression and VIPER activity

Purpose: load the gene-expression AnnData and VIPER protein-activity AnnData, then restrict both objects to shared cells.

Expected output: printed dimensions for the expression object, activity object, shared cells, and retained gene/regulator universe.

How to interpret: downstream expression and VIPER matrices only use genes present in both feature spaces. This preserves a matched gene/regulator universe for direct visual comparison.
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
expression_genes = set(adata_expr.var_names.astype(str))
activity_genes = set(adata_activity.var_names.astype(str))
common_genes = sorted(expression_genes & activity_genes)

print("Expression object:", adata_expr)
print("VIPER activity object:", adata_activity)
print("Shared cells:", len(shared_cells))
print("Genes shared between expression and VIPER activity:", len(common_genes))
print("Expression-only genes not used:", len(expression_genes - set(common_genes)))
print("Activity-only regulators not used:", len(activity_genes - set(common_genes)))
"""
    ),
    markdown(
        """## 3. Matrix helpers and baseline convention

Purpose: define compact helper functions for extracting expression/activity vectors, choosing same-timepoint baselines, and calculating perturbation z-scores.

Expected output: no table or plot is produced here; the section prepares reusable functions for the following analyses.

How to interpret: `change_zscore` returns `(perturbation mean - baseline mean) / baseline SD`. Negative values therefore mean reduced expression or reduced VIPER protein activity relative to the selected same-timepoint baseline.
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
    markdown(
        """## 4. Select the top expression-silenced genes

Purpose: find perturbation groups where the targeted transcript itself shows the strongest expression decrease.

Expected output: `top_silenced`, a displayed table containing up to the top 100 expression-decreased genes for each timepoint.

How to interpret: more negative `expression_silencing_zscore` values indicate stronger targeted transcript reduction. These selected genes define the row and column universe for the main identity matrices.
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
    markdown(
        """## 5. All-perturbation expression and VIPER identity overview

Purpose: build matched expression and VIPER protein-activity identity matrices across all testable target-gene perturbations at each timepoint.

Expected output: paired overview heatmaps for `1d` and `4d`, plus a compact diagonal summary across all included target genes.

How to interpret: rows are silenced target genes and columns are measured genes/regulators. Genes are shown alphabetically to avoid imposing a top-hit ordering on the overview. Both heatmaps show z-scores against the same-timepoint single-cell baseline. Blue means reduced after perturbation and red means increased after perturbation.
"""
    ),
    code(
        r"""def expression_matrix_for_genes(genes: list[str]):
    # Build a log-normalized expression matrix for the selected genes
    gene_indices = [expression_gene_to_idx[gene] for gene in genes]
    raw = expression_X[:, gene_indices]
    scale = np.divide(
        NORMALIZE_TARGET_SUM,
        total_counts,
        out=np.zeros_like(total_counts, dtype=float),
        where=total_counts > 0,
    )

    if sparse.issparse(raw):
        normalized = raw.multiply(scale[:, None]).tocsr()
        normalized.data = np.log1p(normalized.data)
        return normalized

    return np.log1p(np.asarray(raw) * scale[:, None])


def activity_matrix_for_genes(genes: list[str]):
    # Extract VIPER protein activity for the selected regulators
    gene_indices = [activity_gene_to_idx[gene] for gene in genes]
    matrix = adata_activity.X[:, gene_indices]
    return matrix if sparse.issparse(matrix) else np.asarray(matrix)


def row_mean(matrix, row_idx: np.ndarray) -> np.ndarray:
    # Compute column means for a set of rows
    values = matrix[row_idx, :]
    return np.asarray(values.mean(axis=0)).ravel().astype(float)


def row_sd(matrix, row_idx: np.ndarray) -> np.ndarray:
    # Compute column standard deviations for a set of rows
    values = matrix[row_idx, :]
    n_rows = len(row_idx)
    means = row_mean(matrix, row_idx)

    if n_rows < 2:
        return np.full(matrix.shape[1], np.nan)

    if sparse.issparse(values):
        mean_squares = np.asarray(values.power(2).mean(axis=0)).ravel().astype(float)
    else:
        dense_values = np.asarray(values)
        mean_squares = np.mean(dense_values * dense_values, axis=0)

    variance = (mean_squares - means * means) * n_rows / (n_rows - 1)
    return np.sqrt(np.maximum(variance, 0))


def zscore_from_means(group_mean: np.ndarray, baseline_mean: np.ndarray, baseline_sd: np.ndarray) -> np.ndarray:
    # Convert group means to baseline-relative z-scores
    return np.divide(
        group_mean - baseline_mean,
        baseline_sd,
        out=np.full(group_mean.shape, np.nan, dtype=float),
        where=baseline_sd > 0,
    )


def identity_matrices_for_timepoint(timepoint: str, genes: list[str]) -> dict[str, pd.DataFrame]:
    # Build expression and VIPER identity matrices with the exact same rows and columns
    genes = [gene for gene in genes if gene in common_genes]
    expression_selected = expression_matrix_for_genes(genes)
    activity_selected = activity_matrix_for_genes(genes)

    expression_lognorm = pd.DataFrame(np.nan, index=genes, columns=genes)
    expression_zscore = pd.DataFrame(np.nan, index=genes, columns=genes)
    viper_activity = pd.DataFrame(np.nan, index=genes, columns=genes)
    viper_activity_zscore = pd.DataFrame(np.nan, index=genes, columns=genes)

    for source_gene in genes:
        group_mask = obs[TIMEPOINT_COL].eq(timepoint) & obs[PERTURBATION_COL].eq(source_gene)
        group_idx = np.flatnonzero(group_mask.to_numpy())
        background_idx = baseline_indices(timepoint, source_gene)

        expression_group_mean = row_mean(expression_selected, group_idx)
        expression_baseline_mean = row_mean(expression_selected, background_idx)
        expression_baseline_sd = row_sd(expression_selected, background_idx)
        expression_group_zscore = zscore_from_means(
            expression_group_mean,
            expression_baseline_mean,
            expression_baseline_sd,
        )

        activity_group_mean = row_mean(activity_selected, group_idx)
        activity_baseline_mean = row_mean(activity_selected, background_idx)
        activity_baseline_sd = row_sd(activity_selected, background_idx)
        activity_group_zscore = zscore_from_means(
            activity_group_mean,
            activity_baseline_mean,
            activity_baseline_sd,
        )

        expression_lognorm.loc[source_gene, :] = expression_group_mean
        expression_zscore.loc[source_gene, :] = expression_group_zscore
        viper_activity.loc[source_gene, :] = activity_group_mean
        viper_activity_zscore.loc[source_gene, :] = activity_group_zscore

    return {
        "genes": genes,
        "expression_lognorm": expression_lognorm,
        "expression_zscore": expression_zscore,
        "viper_activity": viper_activity,
        "viper_activity_zscore": viper_activity_zscore,
    }


def plot_identity_pair(
    plot_label: str,
    expression_matrix: pd.DataFrame,
    activity_matrix: pd.DataFrame,
    figure_stem: str,
) -> None:
    # Use one shared color scale so expression and activity are visually comparable
    values = np.concatenate(
        [
            expression_matrix.to_numpy(dtype=float).ravel(),
            activity_matrix.to_numpy(dtype=float).ravel(),
        ]
    )
    values = values[np.isfinite(values)]
    color_limit = max(1.0, float(np.nanpercentile(np.abs(values), 98))) if values.size else 1.0

    figure_width = max(14, min(40, 0.32 * expression_matrix.shape[1] + 10))
    figure_height = max(8, min(30, 0.18 * expression_matrix.shape[0] + 5))
    show_x_labels = expression_matrix.shape[1] <= MAX_HEATMAP_TICK_LABELS
    show_y_labels = expression_matrix.shape[0] <= MAX_HEATMAP_TICK_LABELS

    fig, axes = plt.subplots(1, 2, figsize=(figure_width, figure_height), constrained_layout=True)

    sns.heatmap(
        expression_matrix,
        cmap="vlag",
        center=0,
        vmin=-color_limit,
        vmax=color_limit,
        xticklabels=show_x_labels,
        yticklabels=show_y_labels,
        cbar_kws={"label": "Expression z-score vs baseline"},
        ax=axes[0],
    )
    axes[0].set_title(f"{plot_label} expression identity matrix")
    axes[0].set_xlabel("Measured gene")
    axes[0].set_ylabel("Silenced target gene")

    sns.heatmap(
        activity_matrix,
        cmap="vlag",
        center=0,
        vmin=-color_limit,
        vmax=color_limit,
        xticklabels=show_x_labels,
        yticklabels=show_y_labels,
        cbar_kws={"label": "VIPER activity z-score vs baseline"},
        ax=axes[1],
    )
    axes[1].set_title(f"{plot_label} VIPER activity identity matrix")
    axes[1].set_xlabel("Measured regulator")
    axes[1].set_ylabel("Silenced target gene")

    for ax in axes:
        ax.tick_params(axis="x", labelrotation=90, labelsize=7)
        ax.tick_params(axis="y", labelrotation=0, labelsize=7)
        for collection in ax.collections:
            collection.set_rasterized(True)

    if SAVE_FIGURES:
        FIGURE_DIR.mkdir(parents=True, exist_ok=True)
        fig.savefig(FIGURE_DIR / f"{figure_stem}.png", dpi=300)

    plt.show()


all_identity_matrices = {}
overview_gene_counts = []

for timepoint in TIMEPOINTS:
    genes = sorted(
        silencing_diagonal.loc[
            silencing_diagonal["timepoint"].eq(timepoint),
            "gene",
        ].drop_duplicates()
    )
    overview_gene_counts.append(
        {
            "timepoint": timepoint,
            "n_targets_in_overview": len(genes),
        }
    )
    all_identity_matrices[timepoint] = identity_matrices_for_timepoint(timepoint, genes)
    plot_identity_pair(
        f"{timepoint} all perturbations",
        all_identity_matrices[timepoint]["expression_zscore"],
        all_identity_matrices[timepoint]["viper_activity_zscore"],
        f"single_cell_all_perturbation_identity_matrices_{timepoint}",
    )

overview_gene_counts = pd.DataFrame(overview_gene_counts)
display(overview_gene_counts)


overview_diagonal_summary = []
for timepoint, matrices in all_identity_matrices.items():
    for gene in matrices["genes"]:
        overview_diagonal_summary.append(
            {
                "timepoint": timepoint,
                "gene": gene,
                "expression_zscore": matrices["expression_zscore"].loc[gene, gene],
                "expression_lognorm": matrices["expression_lognorm"].loc[gene, gene],
                "viper_activity_zscore": matrices["viper_activity_zscore"].loc[gene, gene],
                "viper_activity": matrices["viper_activity"].loc[gene, gene],
            }
        )

overview_diagonal_summary = pd.DataFrame(overview_diagonal_summary)
display(overview_diagonal_summary)
"""
    ),
    markdown(
        """## 6. Top VIPER self-inactivation identity matrices

Purpose: select target-gene perturbations whose own VIPER protein activity decreases the most, then build matched expression and VIPER identity matrices for those same genes.

Expected output: `top_viper_inactivated`, a displayed table of up to the top 100 self-inactivated VIPER regulators per timepoint, followed by paired expression and VIPER heatmaps.

How to interpret: this complements the all-perturbation overview in section 5. Section 6 asks a focused question: for perturbations with the strongest inferred self-activity decrease, does the expression identity matrix show the expected targeted transcript reduction?
"""
    ),
    code(
        r"""coverage_lookup = silencing_diagonal.set_index(["timepoint", "gene"])
viper_self_records = []

for timepoint, matrices in all_identity_matrices.items():
    for gene in matrices["genes"]:
        viper_self_records.append(
            {
                "timepoint": timepoint,
                "gene": gene,
                "viper_activity_zscore": matrices["viper_activity_zscore"].loc[gene, gene],
                "viper_activity": matrices["viper_activity"].loc[gene, gene],
                "expression_zscore": matrices["expression_zscore"].loc[gene, gene],
                "expression_lognorm": matrices["expression_lognorm"].loc[gene, gene],
                "n_cells": int(coverage_lookup.loc[(timepoint, gene), "n_cells"]),
                "n_baseline_cells": int(coverage_lookup.loc[(timepoint, gene), "n_baseline_cells"]),
            }
        )

viper_self_diagonal = (
    pd.DataFrame(viper_self_records)
    .dropna(subset=["viper_activity_zscore"])
    .sort_values(
        ["timepoint", "viper_activity_zscore"],
        ascending=[True, True],
    )
)

top_viper_inactivated = (
    viper_self_diagonal
    .groupby("timepoint", observed=True)
    .head(TOP_N)
    .reset_index(drop=True)
)

print("Target groups tested for VIPER self-activity:", viper_self_diagonal.shape[0])
print("Top VIPER self-inactivated genes retained:", top_viper_inactivated.shape[0])
display(top_viper_inactivated)


viper_selected_identity_matrices = {}

for timepoint in TIMEPOINTS:
    genes = top_viper_inactivated.loc[
        top_viper_inactivated["timepoint"].eq(timepoint),
        "gene",
    ].tolist()
    viper_selected_identity_matrices[timepoint] = identity_matrices_for_timepoint(timepoint, genes)
    plot_identity_pair(
        f"{timepoint} VIPER-selected",
        viper_selected_identity_matrices[timepoint]["expression_zscore"],
        viper_selected_identity_matrices[timepoint]["viper_activity_zscore"],
        f"single_cell_viper_selected_identity_matrices_{timepoint}",
    )


viper_selected_diagonal_summary = []
for timepoint, matrices in viper_selected_identity_matrices.items():
    for gene in matrices["genes"]:
        viper_selected_diagonal_summary.append(
            {
                "timepoint": timepoint,
                "gene": gene,
                "expression_zscore": matrices["expression_zscore"].loc[gene, gene],
                "expression_lognorm": matrices["expression_lognorm"].loc[gene, gene],
                "viper_activity_zscore": matrices["viper_activity_zscore"].loc[gene, gene],
                "viper_activity": matrices["viper_activity"].loc[gene, gene],
            }
        )

viper_selected_diagonal_summary = pd.DataFrame(viper_selected_diagonal_summary)
display(viper_selected_diagonal_summary)
"""
    ),
    markdown(
        """## 7. Wnt/TGF/MYC focused matrices

Purpose: inspect the manuscript-style Wnt/TGF/MYC module in the same expression-versus-VIPER format used above.

Expected output: paired expression and VIPER heatmaps for focus genes such as `MYC`, `MAX`, `CTNNB1`, `TCF7L2`, `SMAD2`, `SMAD3`, `SMAD4`, `SOX9`, and `ID2`, whenever they are present and have enough cells at the timepoint.

How to interpret: rows and columns are the same focus genes. Blue values indicate reduced expression or reduced inferred protein activity after silencing the row gene. Missing focus genes usually reflect feature absence or insufficient perturbation-cell coverage under the current `MIN_CELLS` setting.
"""
    ),
    code(
        r"""# Build focused Wnt/TGF/MYC matrices using the same rows and columns
pathway_matrices = {}
pathway_gene_summary = []

for timepoint in TIMEPOINTS:
    focus_genes = []

    for gene in WNT_TGF_MYC_GENES:
        if gene not in common_genes:
            continue

        group_mask = obs[TIMEPOINT_COL].eq(timepoint) & obs[PERTURBATION_COL].eq(gene)
        background_idx = baseline_indices(timepoint, gene)

        if int(group_mask.sum()) >= MIN_CELLS and len(background_idx) >= MIN_CELLS:
            focus_genes.append(gene)

    pathway_gene_summary.append(
        {
            "timepoint": timepoint,
            "n_focus_genes_plotted": len(focus_genes),
            "focus_genes_plotted": ", ".join(focus_genes),
        }
    )

    if not focus_genes:
        print(f"No Wnt/TGF/MYC focus genes passed filters for {timepoint}.")
        continue

    pathway_matrices[timepoint] = identity_matrices_for_timepoint(timepoint, focus_genes)

    plot_identity_pair(
        f"{timepoint} Wnt/TGF/MYC",
        pathway_matrices[timepoint]["expression_zscore"],
        pathway_matrices[timepoint]["viper_activity_zscore"],
        f"single_cell_identity_matrices_{timepoint}_Wnt_TGF_MYC",
    )

display(pd.DataFrame(pathway_gene_summary))
"""
    ),
    markdown(
        """## 8. MYC and MAX activity modulators

Purpose: rank perturbation groups by their VIPER protein-activity effect on `MYC` and `MAX`, similar to the focused modulator view in notebook 06.

Expected output: a displayed table of the strongest MYC/MAX activity shifts per timepoint and horizontal bar plots for each timepoint.

How to interpret: negative bars indicate lower inferred MYC or MAX activity after silencing the source gene; positive bars indicate higher inferred activity. These are ranking-style hypotheses from VIPER activity, not proof of direct regulation.
"""
    ),
    code(
        r"""# Rank all testable perturbations by their effect on MYC and MAX VIPER activity
modulator_records = []

for target_gene in MYC_MAX_TARGETS:
    if target_gene not in common_genes:
        print(f"Skipping {target_gene}: not present in both expression and VIPER activity.")
        continue

    for (timepoint, source_gene), cell_labels in valid_obs.groupby([TIMEPOINT_COL, PERTURBATION_COL], observed=True).groups.items():
        group_idx = obs.index.get_indexer(cell_labels)
        background_idx = baseline_indices(timepoint, source_gene)

        if len(group_idx) < MIN_CELLS or len(background_idx) < MIN_CELLS:
            continue

        activity_zscore = change_zscore(
            activity_vector(target_gene),
            group_idx,
            background_idx,
        )

        modulator_records.append(
            {
                "timepoint": timepoint,
                "source_perturbation": source_gene,
                "target_regulator": target_gene,
                "n_cells": len(group_idx),
                "activity_zscore": activity_zscore,
            }
        )

target_modulators = pd.DataFrame(modulator_records)

if not target_modulators.empty:
    target_modulators["abs_activity_zscore"] = target_modulators["activity_zscore"].abs()
    target_modulators = (
        target_modulators
        .sort_values(
            ["timepoint", "target_regulator", "abs_activity_zscore"],
            ascending=[True, True, False],
        )
        .groupby(["timepoint", "target_regulator"], observed=True)
        .head(TOP_MODULATORS_PER_TARGET)
        .reset_index(drop=True)
    )

display(target_modulators)


# Plot MYC and MAX modulators by timepoint
if target_modulators.empty:
    print("No MYC/MAX target modulators passed the current filters.")
else:
    shared_axis_limit = float(target_modulators["activity_zscore"].abs().max())
    shared_axis_limit = max(1.0, shared_axis_limit)

    for timepoint, plot_data in target_modulators.groupby("timepoint", observed=True):
        plot_data = plot_data.sort_values(["target_regulator", "activity_zscore"]).copy()
        plot_data["label"] = (
            plot_data["source_perturbation"].astype(str)
            + " -> "
            + plot_data["target_regulator"].astype(str)
        )

        colors = np.where(plot_data["activity_zscore"] < 0, "#1F77B4", "#D62728")

        fig, ax = plt.subplots(figsize=(10, max(4, 0.28 * plot_data.shape[0])))
        ax.barh(plot_data["label"], plot_data["activity_zscore"], color=colors)
        ax.axvline(0, color="black", linewidth=1)
        ax.set_xlim(-shared_axis_limit, shared_axis_limit)
        ax.set_xlabel("VIPER activity z-score vs baseline")
        ax.set_ylabel("Silenced gene -> target regulator")
        ax.set_title(f"{timepoint} MYC/MAX activity modulators")
        plt.tight_layout()

        if SAVE_FIGURES:
            FIGURE_DIR.mkdir(parents=True, exist_ok=True)
            fig.savefig(FIGURE_DIR / f"myc_max_activity_modulators_{timepoint}.png", dpi=300)

        plt.show()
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
