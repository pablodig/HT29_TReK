#!/usr/bin/env python3
"""Create the HT29 TReK metacell VIPER/gene-silencing validation notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path(
    "analysis/notebooks/07b_ht29_trek_metacell_viper_protein_activity_gene_silencing_validation.ipynb"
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
        """# Metacell VIPER protein activity and gene silencing validation

This notebook adapts `07_ht29_trek_viper_protein_activity_gene_silencing_validation.ipynb` to the metacell VIPER lineage.

Inputs:

1. `02b_ht29_trek_pyviper_metacell_signature_generation.ipynb`, which saves perturbation-level metacell expression signatures with `.X = log2FC`.
2. `05b_ht29_trek_metacell_viper_activity_inference.ipynb`, which saves VIPER protein activity inferred from those signed metacell signatures.

Rows in both inputs are `timepoint x legacy_assigned_feature_name` signatures, not cells. This notebook aligns those signature IDs, aggregates guide/construct signatures to target-gene summaries, and then builds matched expression and VIPER identity matrices as z-scores.

Negative expression values indicate reduced expression after perturbation. Negative VIPER values indicate reduced inferred regulator activity after perturbation.
"""
    ),
    markdown(
        """## 1. Setup and settings

Purpose: load packages, define input paths, and keep the main analysis settings visible.

Expected output: path checks and a compact settings table.

How to interpret: `AGGREGATION_METHOD` controls how guide/construct-level signatures are summarized to target-gene rows. Identity matrices are plotted as z-scores against the same-timepoint target-level background, which keeps the plot scale comparable to the original notebook 07 while preserving the upstream sign convention.
"""
    ),
    code(
        r"""from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse

import matplotlib.pyplot as plt
from IPython.display import display


sns.set_theme(style="white", context="notebook")
pd.set_option("display.max_columns", 120)
pd.set_option("display.max_rows", 120)


PROJECT_ROOT = Path("/groups/ac2248_gp/pd2853/projects/HT29_TReK")
DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged")

SIGNATURE_H5AD_PATH = (
    DATA_ROOT
    / "analysis"
    / "02b_pyviper_metacell_signature_generation"
    / "matrices"
    / "HT29_TReK_legacy_assigned_feature_name_pyviper_metacell_log2fc_signature.h5ad"
)

ACTIVITY_H5AD_PATH = (
    DATA_ROOT
    / "analysis"
    / "05b_metacell_viper_activity_inference"
    / "matrices"
    / "HT29_TReK_metacell_viper_activity.h5ad"
)


TIMEPOINTS = ["1d", "4d"]
TIMEPOINT_COL = "timepoint"
PERTURBATION_UNIT_COL = "legacy_assigned_feature_name"
TARGET_COL = "legacy_silenced_gene"
ASSIGNMENT_CLASS_COL = "perturbation_assignment_class"

TOP_N = 100
MIN_SIGNATURES_PER_TARGET = 1
AGGREGATION_METHOD = "median"
ZSCORE_BACKGROUND = "same_timepoint_targets"
MAX_HEATMAP_TICK_LABELS = 120
IDENTITY_HEATMAP_MIN_LIMIT = 2.0
IDENTITY_HEATMAP_MAX_LIMIT = 2.0
IDENTITY_HEATMAP_PERCENTILE = 98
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

EXCLUDE_LABELS = {
    "CONTROL",
    "NA",
    "UNASSIGNED",
    "LEGACY_MISSING",
    "MULTIPLE_GUIDES",
    "MULTI_GUIDE_MULTI_GENE",
    "nan",
    "None",
}

SAVE_FIGURES = True
FIGURE_DIR = PROJECT_ROOT / "analysis" / "results" / "07b_metacell_viper_protein_activity_gene_silencing_validation"

if AGGREGATION_METHOD not in {"median", "mean"}:
    raise ValueError("AGGREGATION_METHOD must be 'median' or 'mean'.")

path_check = pd.DataFrame(
    [
        {
            "label": "SIGNATURE_H5AD_PATH",
            "path": SIGNATURE_H5AD_PATH,
            "exists": SIGNATURE_H5AD_PATH.is_file(),
        },
        {
            "label": "ACTIVITY_H5AD_PATH",
            "path": ACTIVITY_H5AD_PATH,
            "exists": ACTIVITY_H5AD_PATH.is_file(),
        },
        {
            "label": "FIGURE_DIR",
            "path": FIGURE_DIR,
            "exists": FIGURE_DIR.exists(),
        },
    ]
)

settings = pd.Series(
    {
        "TIMEPOINTS": TIMEPOINTS,
        "TIMEPOINT_COL": TIMEPOINT_COL,
        "PERTURBATION_UNIT_COL": PERTURBATION_UNIT_COL,
        "TARGET_COL": TARGET_COL,
        "TOP_N": TOP_N,
        "MIN_SIGNATURES_PER_TARGET": MIN_SIGNATURES_PER_TARGET,
        "AGGREGATION_METHOD": AGGREGATION_METHOD,
        "ZSCORE_BACKGROUND": ZSCORE_BACKGROUND,
        "MAX_HEATMAP_TICK_LABELS": MAX_HEATMAP_TICK_LABELS,
        "IDENTITY_HEATMAP_MIN_LIMIT": IDENTITY_HEATMAP_MIN_LIMIT,
        "IDENTITY_HEATMAP_MAX_LIMIT": IDENTITY_HEATMAP_MAX_LIMIT,
        "IDENTITY_HEATMAP_PERCENTILE": IDENTITY_HEATMAP_PERCENTILE,
        "TOP_MODULATORS_PER_TARGET": TOP_MODULATORS_PER_TARGET,
        "SAVE_FIGURES": SAVE_FIGURES,
    },
    name="value",
)

display(path_check)
display(settings.to_frame())
"""
    ),
    markdown(
        """## 2. Load and align metacell expression and VIPER activity

Purpose: load the notebook-02b signed expression signatures and notebook-05b VIPER activity output, then align both objects by shared signature IDs.

Expected output: dimensions for the expression signature object, activity object, aligned signatures, and retained gene/regulator universe.

How to interpret: downstream matrices only use genes present in both expression-signature features and VIPER regulators. This preserves a matched gene/regulator universe for direct identity-matrix comparison.
"""
    ),
    code(
        r"""if not SIGNATURE_H5AD_PATH.is_file():
    raise FileNotFoundError(
        f"Metacell signature AnnData not found:\n{SIGNATURE_H5AD_PATH}\n\n"
        "Run notebook 02b with SAVE_SIGNATURE_H5AD=True, or update SIGNATURE_H5AD_PATH."
    )

if not ACTIVITY_H5AD_PATH.is_file():
    raise FileNotFoundError(
        f"Metacell VIPER activity AnnData not found:\n{ACTIVITY_H5AD_PATH}\n\n"
        "Run notebook 05b with SAVE_ACTIVITY_H5AD=True, or update ACTIVITY_H5AD_PATH."
    )

adata_signature = ad.read_h5ad(SIGNATURE_H5AD_PATH)
adata_activity = ad.read_h5ad(ACTIVITY_H5AD_PATH)

adata_signature.var_names_make_unique()
adata_activity.var_names_make_unique()

adata_signature.obs_names = adata_signature.obs_names.astype(str)
adata_activity.obs_names = adata_activity.obs_names.astype(str)
adata_signature.var_names = adata_signature.var_names.astype(str)
adata_activity.var_names = adata_activity.var_names.astype(str)

shared_signatures = pd.Index(adata_signature.obs_names).intersection(
    pd.Index(adata_activity.obs_names)
)

adata_signature = adata_signature[shared_signatures, :].copy()
adata_activity = adata_activity[shared_signatures, :].copy()

required_signature_obs = {TIMEPOINT_COL, PERTURBATION_UNIT_COL, TARGET_COL}
missing_signature_obs = required_signature_obs.difference(adata_signature.obs.columns)
if missing_signature_obs:
    raise ValueError(
        f"The metacell signature AnnData is missing required obs columns: {sorted(missing_signature_obs)}"
    )

required_activity_obs = {TIMEPOINT_COL, PERTURBATION_UNIT_COL, TARGET_COL}
missing_activity_obs = required_activity_obs.difference(adata_activity.obs.columns)
if missing_activity_obs:
    raise ValueError(
        f"The metacell activity AnnData is missing required obs columns: {sorted(missing_activity_obs)}"
    )

obs = adata_signature.obs.copy()
for column in [TIMEPOINT_COL, PERTURBATION_UNIT_COL, TARGET_COL, ASSIGNMENT_CLASS_COL]:
    if column in obs.columns:
        obs[column] = obs[column].astype("string").fillna("NA")
    if column in adata_activity.obs.columns:
        adata_activity.obs[column] = adata_activity.obs[column].astype("string").fillna("NA")

metadata_mismatch_records = []
for column in [TIMEPOINT_COL, PERTURBATION_UNIT_COL, TARGET_COL]:
    mismatch_count = int((obs[column].astype(str) != adata_activity.obs[column].astype(str)).sum())
    metadata_mismatch_records.append({"column": column, "n_mismatched_signatures": mismatch_count})

metadata_mismatches = pd.DataFrame(metadata_mismatch_records)
if (metadata_mismatches["n_mismatched_signatures"] > 0).any():
    display(metadata_mismatches)
    raise ValueError("Expression signature and VIPER activity metadata do not match after signature alignment.")

expression_genes = set(adata_signature.var_names.astype(str))
activity_genes = set(adata_activity.var_names.astype(str))
common_genes = sorted(expression_genes & activity_genes)

signature_group_summary = (
    obs
    .groupby(TIMEPOINT_COL, observed=True)
    .agg(
        n_signatures=(PERTURBATION_UNIT_COL, "size"),
        n_targets=(TARGET_COL, "nunique"),
        median_target_cells=("n_target_cells", "median") if "n_target_cells" in obs.columns else (PERTURBATION_UNIT_COL, "size"),
    )
    .reset_index()
    .sort_values(TIMEPOINT_COL)
)

print("Metacell expression signature object:", adata_signature)
print("Metacell VIPER activity object:", adata_activity)
print("Shared signatures:", len(shared_signatures))
print("Genes shared between expression signatures and VIPER activity:", len(common_genes))
print("Expression-only genes not used:", len(expression_genes - set(common_genes)))
print("Activity-only regulators not used:", len(activity_genes - set(common_genes)))

display(metadata_mismatches)
display(signature_group_summary)
"""
    ),
    markdown(
        """## 3. Matrix helpers and metacell convention

Purpose: define helpers for extracting feature matrices, aggregating guide/construct signatures to target-gene summaries, and converting target-level values to z-scores.

Expected output: no plot is produced here; the section prepares reusable functions for the following analyses.

How to interpret: raw expression values are notebook-02b `log2FC` signatures, and raw VIPER values are notebook-05b inferred activity values. For identity matrices, both are converted to z-scores relative to the same-timepoint target-level background because explicit control rows are not present in the notebook-02b/05b metacell objects.
"""
    ),
    code(
        r"""def dense_matrix(X) -> np.ndarray:
    if sparse.issparse(X):
        return np.asarray(X.toarray())
    return np.asarray(X)


def feature_frame(adata_obj: ad.AnnData, features: list[str], obs_names: list[str] | pd.Index) -> pd.DataFrame:
    present_features = [feature for feature in features if feature in adata_obj.var_names]
    if not present_features:
        raise ValueError("None of the requested features are present in the AnnData object.")

    obs_names = pd.Index(obs_names).astype(str)
    matrix = dense_matrix(adata_obj[obs_names.tolist(), present_features].X)
    return pd.DataFrame(matrix, index=obs_names, columns=present_features)


def aggregate_by_timepoint_target(feature_values: pd.DataFrame, obs_table: pd.DataFrame) -> pd.DataFrame:
    obs_aligned = obs_table.loc[feature_values.index]
    grouped = feature_values.groupby(
        [
            obs_aligned[TIMEPOINT_COL].astype(str),
            obs_aligned[TARGET_COL].astype(str),
        ],
        observed=True,
    )

    if AGGREGATION_METHOD == "median":
        aggregated = grouped.median()
    else:
        aggregated = grouped.mean()

    aggregated.index = pd.MultiIndex.from_tuples(
        aggregated.index,
        names=[TIMEPOINT_COL, TARGET_COL],
    )
    return aggregated


def target_level_matrix(
    adata_obj: ad.AnnData,
    features: list[str],
    row_genes: list[str],
    timepoint: str,
) -> pd.DataFrame:
    row_genes = list(dict.fromkeys([str(gene) for gene in row_genes]))
    features = [feature for feature in features if feature in adata_obj.var_names]

    if not row_genes or not features:
        return pd.DataFrame(index=row_genes, columns=features, dtype=float)

    signature_mask = obs[TIMEPOINT_COL].eq(timepoint) & obs[TARGET_COL].isin(row_genes)
    signature_ids = obs.index[signature_mask].tolist()

    if not signature_ids:
        return pd.DataFrame(index=row_genes, columns=features, dtype=float)

    values = feature_frame(adata_obj, features, signature_ids)
    aggregated = aggregate_by_timepoint_target(values, obs.loc[signature_ids])

    if timepoint not in aggregated.index.get_level_values(TIMEPOINT_COL):
        return pd.DataFrame(index=row_genes, columns=features, dtype=float)

    timepoint_matrix = aggregated.xs(timepoint, level=TIMEPOINT_COL)
    return timepoint_matrix.reindex(index=row_genes, columns=features)


def timepoint_background_targets(timepoint: str) -> list[str]:
    # Use the same target-level perturbation universe as the fallback baseline in notebook 07.
    timepoint_values = target_metadata.index.get_level_values(TIMEPOINT_COL).astype(str)
    target_values = target_metadata.index.get_level_values(TARGET_COL).astype(str)
    return target_values[timepoint_values == str(timepoint)].tolist()


def zscore_against_timepoint_background(
    raw_matrix: pd.DataFrame,
    background_matrix: pd.DataFrame,
) -> pd.DataFrame:
    background_matrix = background_matrix.reindex(columns=raw_matrix.columns)
    zscore_matrix = pd.DataFrame(np.nan, index=raw_matrix.index, columns=raw_matrix.columns)

    for source_gene in raw_matrix.index:
        background = background_matrix.drop(index=source_gene, errors="ignore")

        if background.shape[0] < 2:
            continue

        background_mean = background.mean(axis=0)
        background_sd = background.std(axis=0, ddof=1).replace(0, np.nan)
        zscore_matrix.loc[source_gene] = (
            raw_matrix.loc[source_gene] - background_mean
        ) / background_sd

    return zscore_matrix


def target_level_zscore_matrix(
    adata_obj: ad.AnnData,
    features: list[str],
    row_genes: list[str],
    timepoint: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw_matrix = target_level_matrix(
        adata_obj=adata_obj,
        features=features,
        row_genes=row_genes,
        timepoint=timepoint,
    )

    background_matrix = target_level_matrix(
        adata_obj=adata_obj,
        features=features,
        row_genes=timepoint_background_targets(timepoint),
        timepoint=timepoint,
    )

    zscore_matrix = zscore_against_timepoint_background(
        raw_matrix=raw_matrix,
        background_matrix=background_matrix,
    )

    return raw_matrix, zscore_matrix


def matrix_color_limit(matrix: pd.DataFrame, percentile: float = 98, minimum: float = 1.0) -> float:
    values = matrix.to_numpy(dtype=float).ravel()
    values = values[np.isfinite(values)]
    if values.size == 0:
        return minimum
    return max(minimum, float(np.nanpercentile(np.abs(values), percentile)))


def save_current_figure(stem: str, dpi: int = 300) -> None:
    if not SAVE_FIGURES:
        return
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    safe_stem = str(stem).replace("/", "_").replace(" ", "_")
    for suffix in ["png", "pdf"]:
        outfile = FIGURE_DIR / f"{safe_stem}.{suffix}"
        plt.gcf().savefig(outfile, dpi=dpi, bbox_inches="tight")
        print("Saved figure:", outfile)
"""
    ),
    markdown(
        """## 4. Expression and pyVIPER self-signal overview

Purpose: summarize the diagonal expression and pyVIPER self-activity signal for every testable target-gene perturbation.

Expected output: `self_signal_diagonal`, a table containing all tested perturbations ordered from strongest reduced pyVIPER self-activity to little or no reduced self-activity within each timepoint, plus a ranked overview plot comparing expression and pyVIPER diagonal z-scores.

How to interpret: more negative `viper_activity_zscore` values indicate stronger reduction of the targeted regulator's inferred protein activity. The matched `expression_zscore` shows whether the same perturbation also reduces the targeted transcript.
"""
    ),
    code(
        r"""valid_signature_mask = (
    obs[TIMEPOINT_COL].isin(TIMEPOINTS)
    & ~obs[TARGET_COL].isin(EXCLUDE_LABELS)
    & obs[TARGET_COL].isin(common_genes)
)

valid_obs = obs.loc[valid_signature_mask].copy()

target_metadata_agg = {
    "n_signatures": (PERTURBATION_UNIT_COL, "size"),
}
if "n_target_cells" in valid_obs.columns:
    target_metadata_agg["total_target_cells"] = ("n_target_cells", "sum")
    target_metadata_agg["median_target_cells"] = ("n_target_cells", "median")

target_metadata = (
    valid_obs
    .groupby([TIMEPOINT_COL, TARGET_COL], observed=True)
    .agg(**target_metadata_agg)
    .sort_index()
)

if "total_target_cells" not in target_metadata.columns:
    target_metadata["total_target_cells"] = np.nan
    target_metadata["median_target_cells"] = np.nan

target_metadata = target_metadata.loc[
    target_metadata["n_signatures"] >= MIN_SIGNATURES_PER_TARGET
].copy()

candidate_targets = sorted(set(valid_obs[TARGET_COL].astype(str)) & set(common_genes))

self_signal_records = []

for timepoint in TIMEPOINTS:
    timepoint_targets = [
        gene
        for gene in timepoint_background_targets(timepoint)
        if gene in candidate_targets
    ]

    if not timepoint_targets:
        continue

    expression_raw, expression_zscore = target_level_zscore_matrix(
        adata_obj=adata_signature,
        features=timepoint_targets,
        row_genes=timepoint_targets,
        timepoint=timepoint,
    )
    activity_raw, activity_zscore = target_level_zscore_matrix(
        adata_obj=adata_activity,
        features=timepoint_targets,
        row_genes=timepoint_targets,
        timepoint=timepoint,
    )

    for target_gene in timepoint_targets:
        if target_gene not in expression_zscore.index or target_gene not in expression_zscore.columns:
            continue
        if target_gene not in activity_zscore.index or target_gene not in activity_zscore.columns:
            continue

        self_signal_records.append(
            {
                "timepoint": timepoint,
                "gene": target_gene,
                "expression_zscore": float(expression_zscore.loc[target_gene, target_gene]),
                "expression_log2fc": float(expression_raw.loc[target_gene, target_gene]),
                "viper_activity_zscore": float(activity_zscore.loc[target_gene, target_gene]),
                "viper_activity": float(activity_raw.loc[target_gene, target_gene]),
                "n_signatures": int(target_metadata.loc[(timepoint, target_gene), "n_signatures"]),
                "total_target_cells": target_metadata.loc[(timepoint, target_gene), "total_target_cells"],
                "median_target_cells": target_metadata.loc[(timepoint, target_gene), "median_target_cells"],
            }
        )

self_signal_diagonal = (
    pd.DataFrame(self_signal_records)
    .dropna(subset=["viper_activity_zscore"])
    .sort_values(
        ["timepoint", "viper_activity_zscore", "expression_zscore"],
        ascending=[True, True, True],
    )
    .reset_index(drop=True)
)

self_signal_diagonal["viper_activity_rank"] = (
    self_signal_diagonal
    .groupby("timepoint", observed=True)
    .cumcount()
    + 1
)

print("Target groups tested:", self_signal_diagonal.shape[0])
display(self_signal_diagonal)

rank_plot_data = self_signal_diagonal.melt(
    id_vars=["timepoint", "gene", "viper_activity_rank"],
    value_vars=["viper_activity_zscore", "expression_zscore"],
    var_name="signal",
    value_name="zscore",
)
rank_plot_data["signal"] = rank_plot_data["signal"].replace(
    {
        "viper_activity_zscore": "pyVIPER activity",
        "expression_zscore": "Expression",
    }
)

if rank_plot_data.empty:
    print("No expression/pyVIPER self-signal values passed the current filters.")
else:
    fig, axes = plt.subplots(
        len(TIMEPOINTS),
        1,
        figsize=(12, max(3.5, 3.2 * len(TIMEPOINTS))),
        sharey=True,
        constrained_layout=True,
    )
    axes = np.atleast_1d(axes)

    for ax, timepoint in zip(axes, TIMEPOINTS):
        plot_data = rank_plot_data.loc[rank_plot_data["timepoint"].eq(timepoint)]
        sns.scatterplot(
            data=plot_data,
            x="viper_activity_rank",
            y="zscore",
            hue="signal",
            s=18,
            alpha=0.8,
            linewidth=0,
            ax=ax,
        )
        ax.axhline(0, color="black", linewidth=1)
        ax.set_title(f"{timepoint} perturbations ordered by pyVIPER self-activity")
        ax.set_xlabel("Perturbation rank by pyVIPER self-activity z-score")
        ax.set_ylabel("Diagonal z-score")
        ax.legend(title=None, loc="best")

    save_current_figure("metacell_expression_pyviper_self_signal_ranked_overview")
    plt.show()
"""
    ),
    markdown(
        """## 5. All-perturbation expression and VIPER identity overview

Purpose: build matched expression and VIPER protein-activity identity matrices across all testable target-gene perturbations at each timepoint.

Expected output: paired overview heatmaps for `1d` and `4d`, plus a compact diagonal summary across all included target genes.

How to interpret: rows are silenced target genes and columns are measured genes/regulators. Genes follow the section 4 pyVIPER self-activity order, from strongest reduced self-activity to little or no reduced self-activity within each timepoint. Both heatmaps show z-scores against the same-timepoint target-level background. Blue means reduced after perturbation and red means increased after perturbation.
"""
    ),
    code(
        r"""def identity_matrices_for_timepoint(timepoint: str, genes: list[str]) -> dict[str, pd.DataFrame]:
    genes = [gene for gene in genes if gene in common_genes]
    expression_raw, expression_zscore = target_level_zscore_matrix(
        adata_obj=adata_signature,
        features=genes,
        row_genes=genes,
        timepoint=timepoint,
    )
    activity_raw, activity_zscore = target_level_zscore_matrix(
        adata_obj=adata_activity,
        features=genes,
        row_genes=genes,
        timepoint=timepoint,
    )
    return {
        "genes": genes,
        "expression_log2fc": expression_raw,
        "expression_zscore": expression_zscore,
        "viper_activity": activity_raw,
        "viper_activity_zscore": activity_zscore,
    }


def plot_identity_pair(
    plot_label: str,
    expression_matrix: pd.DataFrame,
    activity_matrix: pd.DataFrame,
    figure_stem: str,
) -> None:
    values = np.concatenate(
        [
            expression_matrix.to_numpy(dtype=float).ravel(),
            activity_matrix.to_numpy(dtype=float).ravel(),
        ]
    )
    values = values[np.isfinite(values)]
    adaptive_limit = (
        float(np.nanpercentile(np.abs(values), IDENTITY_HEATMAP_PERCENTILE))
        if values.size
        else IDENTITY_HEATMAP_MIN_LIMIT
    )

    color_limit = min(
        IDENTITY_HEATMAP_MAX_LIMIT,
        max(IDENTITY_HEATMAP_MIN_LIMIT, adaptive_limit),
    )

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
        cbar_kws={"label": "Expression z-score vs target background"},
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
        cbar_kws={"label": "VIPER activity z-score vs target background"},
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

    save_current_figure(figure_stem)
    plt.show()


all_identity_matrices = {}
overview_gene_counts = []

for timepoint in TIMEPOINTS:
    genes = (
        self_signal_diagonal.loc[
            self_signal_diagonal["timepoint"].eq(timepoint),
            "gene",
        ]
        .drop_duplicates()
        .tolist()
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
        f"metacell_all_perturbation_identity_matrices_{timepoint}",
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
                "expression_log2fc": matrices["expression_log2fc"].loc[gene, gene],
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
        r"""viper_self_diagonal = (
    self_signal_diagonal
    .dropna(subset=["viper_activity_zscore"])
    .sort_values(
        ["timepoint", "viper_activity_zscore", "expression_zscore"],
        ascending=[True, True, True],
    )
    .reset_index(drop=True)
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
        f"metacell_viper_selected_identity_matrices_{timepoint}",
    )


viper_selected_diagonal_summary = []
for timepoint, matrices in viper_selected_identity_matrices.items():
    for gene in matrices["genes"]:
        viper_selected_diagonal_summary.append(
            {
                "timepoint": timepoint,
                "gene": gene,
                "expression_zscore": matrices["expression_zscore"].loc[gene, gene],
                "expression_log2fc": matrices["expression_log2fc"].loc[gene, gene],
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

Expected output: paired expression and VIPER heatmaps for focus genes such as `MYC`, `MAX`, `CTNNB1`, `TCF7L2`, `SMAD2`, `SMAD3`, `SMAD4`, `SOX9`, and `ID2`, whenever they are present in both feature spaces and have metacell signatures at the timepoint.

How to interpret: rows and columns are the same focus genes. Blue values indicate reduced expression or reduced inferred protein activity after silencing the row gene.
"""
    ),
    code(
        r"""pathway_matrices = {}
pathway_gene_summary = []

for timepoint in TIMEPOINTS:
    focus_genes = []

    for gene in WNT_TGF_MYC_GENES:
        if gene not in common_genes:
            continue
        if (timepoint, gene) not in target_metadata.index:
            continue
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
        f"metacell_identity_matrices_{timepoint}_Wnt_TGF_MYC",
    )

display(pd.DataFrame(pathway_gene_summary))
"""
    ),
    markdown(
        """## 8. MYC and MAX activity modulators

Purpose: rank target-gene perturbations by their metacell VIPER effect on `MYC` and `MAX`.

Expected output: a displayed table of the strongest MYC/MAX activity shifts per timepoint and horizontal bar plots for each timepoint.

How to interpret: negative bars indicate lower inferred MYC or MAX activity after silencing the source gene; positive bars indicate higher inferred activity. Values are z-scores against the same-timepoint target-level background, not cell-level differential tests.
"""
    ),
    code(
        r"""present_myc_max_targets = [gene for gene in MYC_MAX_TARGETS if gene in adata_activity.var_names]

modulator_records = []

if present_myc_max_targets:
    for timepoint in TIMEPOINTS:
        source_targets = timepoint_background_targets(timepoint)
        activity_raw, activity_zscore = target_level_zscore_matrix(
            adata_obj=adata_activity,
            features=present_myc_max_targets,
            row_genes=source_targets,
            timepoint=timepoint,
        )

        for source_gene, values in activity_zscore.iterrows():
            if (timepoint, source_gene) not in target_metadata.index:
                continue

            for target_gene in present_myc_max_targets:
                modulator_records.append(
                    {
                        "timepoint": timepoint,
                        "source_perturbation": source_gene,
                        "target_regulator": target_gene,
                        "n_signatures": int(target_metadata.loc[(timepoint, source_gene), "n_signatures"]),
                        "total_target_cells": target_metadata.loc[(timepoint, source_gene), "total_target_cells"],
                        "activity_zscore": float(values[target_gene]),
                        "activity": float(activity_raw.loc[source_gene, target_gene]),
                    }
                )
else:
    print("Skipping MYC/MAX ranking because neither target regulator is present in the VIPER activity matrix.")

target_modulators = pd.DataFrame(modulator_records)

if not target_modulators.empty:
    target_modulators = target_modulators.dropna(subset=["activity_zscore"]).copy()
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
        ax.set_xlabel("VIPER activity z-score vs target background")
        ax.set_ylabel("Silenced target gene -> target regulator")
        ax.set_title(f"{timepoint} MYC/MAX metacell activity modulators")
        plt.tight_layout()

        save_current_figure(f"metacell_myc_max_activity_modulators_{timepoint}")
        plt.show()
"""
    ),
    markdown(
        """## 9. Session info

Purpose: record the software versions used to run this notebook.

Expected output: package and environment versions.

How to interpret: keep this with saved outputs so metacell expression and VIPER validation results can be traced to the runtime environment.
"""
    ),
    code(
        r"""import platform

session_info = pd.Series(
    {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "anndata": ad.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "seaborn": sns.__version__,
    },
    name="version",
)

display(session_info.to_frame())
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
