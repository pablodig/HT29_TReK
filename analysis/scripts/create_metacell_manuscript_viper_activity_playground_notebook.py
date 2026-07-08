#!/usr/bin/env python3
"""Create the HT29 TReK metacell manuscript-inspired VIPER notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path(
    "analysis/notebooks/06b_ht29_trek_metacell_manuscript_viper_activity_playground.ipynb"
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
        """# HT29 TReK metacell manuscript-inspired VIPER activity playground

This notebook adapts `06_ht29_trek_manuscript_viper_activity_playground.ipynb` to the metacell VIPER lineage.

Inputs:

1. `02b_ht29_trek_pyviper_metacell_signature_generation.ipynb`, which saves perturbation-level metacell expression signatures with `.X = signed log2FC`.
2. `05b_ht29_trek_metacell_viper_activity_inference.ipynb`, which saves VIPER protein activity inferred from those signed metacell signatures and target-level activity summaries.

Rows in the primary inputs are `timepoint x legacy_assigned_feature_name` signatures, not cells. This notebook aligns those signature IDs, aggregates guide/construct signatures to target-gene summaries, and then runs manuscript-inspired analyses on target-level metacell expression and VIPER activity.

The sign convention is kept explicit throughout: negative expression effects indicate reduced expression after perturbation, and negative VIPER effects indicate reduced inferred activity after perturbation.
"""
    ),
    markdown(
        """## 1. Setup

Purpose: load packages, locate repository helper functions, and configure plotting.

Expected output: the repository root and helper-script directory.

How to interpret: these paths should point to the HT29 TReK checkout. The large input matrices are read from the cluster data root configured in the next section.
"""
    ),
    code(
        r"""from pathlib import Path
import sys
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse, stats

import matplotlib.pyplot as plt
from IPython.display import display

warnings.filterwarnings("default")

sns.set_theme(style="whitegrid", context="notebook")
pd.set_option("display.max_columns", 160)
pd.set_option("display.max_rows", 160)

RANDOM_SEED = 42
rng = np.random.default_rng(RANDOM_SEED)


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

from viper_activity_utils import (
    require_columns,
    sanitize_label,
    save_current_figure as save_figure_path,
)

print("Repo root:", REPO_ROOT)
print("Scripts directory:", SCRIPTS_DIR)"""
    ),
    markdown(
        """## 2. Paths and analysis settings

Purpose: define the upstream metacell inputs, output folders, target-level aggregation rules, and exploratory thresholds.

Expected output: a path checklist and settings table.

How to interpret: notebook 06b reads from the notebook-02b and notebook-05b data-root outputs. It writes compact summaries, plot data, and figures under `analysis/results/06b_metacell_manuscript_viper_activity_playground/` in the project tree.
"""
    ),
    code(
        r"""PROJECT_ROOT = Path("/groups/ac2248_gp/pd2853/projects/HT29_TReK")
DATASET_NAME = "HT29_TReK_AJ065G_salvaged"
DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data") / DATASET_NAME
PROJECT_PREFIX = "HT29_TReK"

NOTEBOOK02B_OUTDIR = DATA_ROOT / "analysis" / "02b_pyviper_metacell_signature_generation"
NOTEBOOK05B_OUTDIR = DATA_ROOT / "analysis" / "05b_metacell_viper_activity_inference"
NOTEBOOK05B_SUMMARY_DIR = NOTEBOOK05B_OUTDIR / "summary"
NOTEBOOK05B_MATRIX_DIR = NOTEBOOK05B_OUTDIR / "matrices"

SIGNATURE_H5AD_PATH = (
    NOTEBOOK02B_OUTDIR
    / "matrices"
    / "HT29_TReK_legacy_assigned_feature_name_pyviper_metacell_log2fc_signature.h5ad"
)

ACTIVITY_H5AD_PATH = NOTEBOOK05B_MATRIX_DIR / "HT29_TReK_metacell_viper_activity.h5ad"

TARGET_ACTIVITY_PATH_CANDIDATES = {
    "median": NOTEBOOK05B_MATRIX_DIR / "HT29_TReK_target_median_metacell_viper_activity_by_timepoint.tsv.gz",
    "mean": NOTEBOOK05B_MATRIX_DIR / "HT29_TReK_target_mean_metacell_viper_activity_by_timepoint.tsv.gz",
}
TARGET_ACTIVITY_MATRIX_MODE = "median"
TARGET_ACTIVITY_PATH = TARGET_ACTIVITY_PATH_CANDIDATES[TARGET_ACTIVITY_MATRIX_MODE]
TARGET_ACTIVITY_GROUP_SIZE_PATH = (
    NOTEBOOK05B_SUMMARY_DIR / "HT29_TReK_target_metacell_viper_activity_group_sizes.tsv"
)

OUT_DIR = PROJECT_ROOT / "analysis" / "results" / "06b_metacell_manuscript_viper_activity_playground"
SUMMARY_DIR = OUT_DIR / "summary"
TABLE_DIR = OUT_DIR / "tables"
PLOT_DATA_DIR = OUT_DIR / "plot_data"
FIGURE_OUTDIR = OUT_DIR

for directory in [OUT_DIR, SUMMARY_DIR, TABLE_DIR, PLOT_DATA_DIR, FIGURE_OUTDIR]:
    directory.mkdir(parents=True, exist_ok=True)


def save_current_figure(stem: str, dpi: int = 300) -> None:
    for suffix in ["png", "pdf"]:
        outfile = FIGURE_OUTDIR / f"{stem}.{suffix}"
        save_figure_path(outfile, dpi=dpi)


TIMEPOINT_COL = "timepoint"
PERTURBATION_UNIT_COL = "legacy_assigned_feature_name"
TARGET_COL = "legacy_silenced_gene"
ASSIGNMENT_CLASS_COL = "perturbation_assignment_class"

EXCLUDE_TARGET_LABELS = {
    "CONTROL",
    "NA",
    "UNASSIGNED",
    "LEGACY_MISSING",
    "MULTIPLE_GUIDES",
    "MULTI_GUIDE_MULTI_GENE",
    "nan",
    "None",
}

TARGET_AGGREGATION_METHOD = "median"
MIN_SIGNATURES_PER_TARGET = 1
SELF_ACTIVITY_Z_THRESHOLD = -2.0
EXPRESSION_EFFECT_Z_THRESHOLD = -2.0
GENE_EXPRESSION_IDENTITY_TOP_N = 100
GENE_ACTIVITY_IDENTITY_TOP_N = 50

ACTIVITY_EDGE_Z_THRESHOLD = 2.5
N_TOP_EDGES_PER_TIMEPOINT = 50

EARLY_TIMEPOINT = "1d"
LATE_TIMEPOINT = "4d"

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

E2F_CELL_CYCLE_GENES = [
    "E2F1",
    "E2F2",
    "E2F3",
    "E2F4",
    "E2F5",
    "E2F6",
    "E2F7",
    "E2F8",
    "MYBL2",
]

FOCUS_GENES = sorted(set(WNT_TGF_MYC_GENES + E2F_CELL_CYCLE_GENES))
SIGNATURE_SUPPORT_FOCUS_GENES = ["MYC", "MAX", "E2F7", "CTNNB1", "TCF7L2", "MYBL2"]
MAX_SUPPORT_TARGETS = 12

if TARGET_AGGREGATION_METHOD not in {"median", "mean"}:
    raise ValueError("TARGET_AGGREGATION_METHOD must be 'median' or 'mean'.")

path_check = pd.DataFrame(
    [
        {"label": "SIGNATURE_H5AD_PATH", "path": SIGNATURE_H5AD_PATH, "exists": SIGNATURE_H5AD_PATH.is_file()},
        {"label": "ACTIVITY_H5AD_PATH", "path": ACTIVITY_H5AD_PATH, "exists": ACTIVITY_H5AD_PATH.is_file()},
        {"label": "TARGET_ACTIVITY_PATH", "path": TARGET_ACTIVITY_PATH, "exists": TARGET_ACTIVITY_PATH.is_file()},
        {
            "label": "TARGET_ACTIVITY_GROUP_SIZE_PATH",
            "path": TARGET_ACTIVITY_GROUP_SIZE_PATH,
            "exists": TARGET_ACTIVITY_GROUP_SIZE_PATH.is_file(),
        },
        {"label": "OUT_DIR", "path": OUT_DIR, "exists": OUT_DIR.exists()},
    ]
)

settings = pd.Series(
    {
        "TARGET_ACTIVITY_MATRIX_MODE": TARGET_ACTIVITY_MATRIX_MODE,
        "TARGET_AGGREGATION_METHOD": TARGET_AGGREGATION_METHOD,
        "MIN_SIGNATURES_PER_TARGET": MIN_SIGNATURES_PER_TARGET,
        "SELF_ACTIVITY_Z_THRESHOLD": SELF_ACTIVITY_Z_THRESHOLD,
        "EXPRESSION_EFFECT_Z_THRESHOLD": EXPRESSION_EFFECT_Z_THRESHOLD,
        "GENE_EXPRESSION_IDENTITY_TOP_N": GENE_EXPRESSION_IDENTITY_TOP_N,
        "GENE_ACTIVITY_IDENTITY_TOP_N": GENE_ACTIVITY_IDENTITY_TOP_N,
        "ACTIVITY_EDGE_Z_THRESHOLD": ACTIVITY_EDGE_Z_THRESHOLD,
        "N_TOP_EDGES_PER_TIMEPOINT": N_TOP_EDGES_PER_TIMEPOINT,
        "EARLY_TIMEPOINT": EARLY_TIMEPOINT,
        "LATE_TIMEPOINT": LATE_TIMEPOINT,
        "MAX_SUPPORT_TARGETS": MAX_SUPPORT_TARGETS,
    },
    name="value",
)

display(path_check)
display(settings.to_frame())"""
    ),
    markdown(
        """## 3. Manuscript analysis map

Purpose: document how the original notebook-6 questions are translated to metacell inputs.

Expected output: a compact table saved with the run summaries.

How to interpret: this is a guide to analysis intent. Notebook 06b is not a cell-level statistical rerun of notebook 06; it is the metacell-signature counterpart using target-level summaries and same-timepoint metacell backgrounds.
"""
    ),
    code(
        r"""manuscript_map = pd.DataFrame(
    [
        {
            "manuscript_anchor": "Figure 2B-D",
            "question": "Do silenced TRs show reduced inferred activity?",
            "notebook_06b_analysis": "Self-inactivation from target-level metacell VIPER activity z-scores.",
            "metacell_inputs": "02b signature metadata and 05b metacell VIPER activity.",
        },
        {
            "manuscript_anchor": "Figure 2B-D extension",
            "question": "Are targeted transcripts reduced in metacell expression signatures?",
            "notebook_06b_analysis": "Expression log2FC identity diagonal and selected identity matrices.",
            "metacell_inputs": "02b signed metacell log2FC signatures.",
        },
        {
            "manuscript_anchor": "Figure 2B-D extension",
            "question": "Does transcript reduction track matched VIPER activity reduction?",
            "notebook_06b_analysis": "Matched expression and VIPER identity diagonal z-scores.",
            "metacell_inputs": "02b expression signatures aligned to 05b activity signatures.",
        },
        {
            "manuscript_anchor": "Figure 3C-E",
            "question": "Which perturbations alter Wnt/TGF/MYC and E2F regulator activities?",
            "notebook_06b_analysis": "Target-level metacell activity-edge tables and focus heatmaps.",
            "metacell_inputs": "05b target-level metacell VIPER activity summaries.",
        },
        {
            "manuscript_anchor": "Figure 4, S8, S9",
            "question": "Which perturbation effects reverse across timepoints?",
            "notebook_06b_analysis": "Timepoint sign-flip screen on metacell activity effects.",
            "metacell_inputs": "05b target-level metacell VIPER activity summaries.",
        },
        {
            "manuscript_anchor": "Figure S6 analogue",
            "question": "Are selected self-activity effects supported across guide/signature rows?",
            "notebook_06b_analysis": "Signature-level support summaries instead of cell downsampling.",
            "metacell_inputs": "05b signature-level metacell VIPER activity.",
        },
    ]
)

manuscript_map_path = SUMMARY_DIR / "HT29_TReK_notebook06b_manuscript_analysis_map.tsv"
manuscript_map.to_csv(manuscript_map_path, sep="\t", index=False)

print("Saved:", manuscript_map_path)
display(manuscript_map)"""
    ),
    markdown(
        """## 4. Load and align metacell signatures and VIPER activity

Purpose: load the notebook-02b expression signature AnnData and notebook-05b VIPER activity AnnData, align by shared signature IDs, and report the retained gene/regulator universe.

Expected output: object dimensions, metadata mismatch checks, and feature-universe counts.

How to interpret: all downstream signature-level comparisons require matching `timepoint`, `legacy_assigned_feature_name`, and `legacy_silenced_gene` after alignment. The common gene/regulator universe is reported before any identity comparison uses it.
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

required_obs = {TIMEPOINT_COL, PERTURBATION_UNIT_COL, TARGET_COL}
require_columns(adata_signature.obs, required_obs, "adata_signature.obs")
require_columns(adata_activity.obs, required_obs, "adata_activity.obs")

shared_signatures = pd.Index(adata_signature.obs_names).intersection(pd.Index(adata_activity.obs_names))
if shared_signatures.empty:
    raise ValueError("No shared signature IDs were found between 02b signatures and 05b activity.")

adata_signature = adata_signature[shared_signatures, :].copy()
adata_activity = adata_activity[shared_signatures, :].copy()

signature_obs = adata_signature.obs.copy()
activity_obs = adata_activity.obs.copy()

for column in [TIMEPOINT_COL, PERTURBATION_UNIT_COL, TARGET_COL, ASSIGNMENT_CLASS_COL]:
    if column in signature_obs.columns:
        signature_obs[column] = signature_obs[column].astype("string").fillna("NA")
    if column in activity_obs.columns:
        activity_obs[column] = activity_obs[column].astype("string").fillna("NA")

metadata_mismatches = pd.DataFrame(
    [
        {
            "column": column,
            "n_mismatched_signatures": int(
                (signature_obs[column].astype(str) != activity_obs[column].astype(str)).sum()
            ),
        }
        for column in [TIMEPOINT_COL, PERTURBATION_UNIT_COL, TARGET_COL]
    ]
)

if (metadata_mismatches["n_mismatched_signatures"] > 0).any():
    display(metadata_mismatches)
    raise ValueError("Expression signature and VIPER activity metadata do not match after alignment.")

expression_features = pd.Index(adata_signature.var_names.astype(str))
activity_regulators = pd.Index(adata_activity.var_names.astype(str))
common_expression_activity_genes = expression_features.intersection(activity_regulators)

feature_universe_summary = pd.DataFrame(
    [
        {"metric": "n_aligned_signatures", "value": adata_signature.n_obs},
        {"metric": "n_expression_features", "value": adata_signature.n_vars},
        {"metric": "n_activity_regulators", "value": adata_activity.n_vars},
        {"metric": "n_common_expression_activity_genes", "value": len(common_expression_activity_genes)},
        {"metric": "n_expression_features_not_activity_regulators", "value": adata_signature.n_vars - len(common_expression_activity_genes)},
        {"metric": "n_activity_regulators_not_expression_features", "value": adata_activity.n_vars - len(common_expression_activity_genes)},
    ]
)

alignment_summary_path = SUMMARY_DIR / "HT29_TReK_notebook06b_signature_activity_alignment_summary.tsv"
feature_universe_path = SUMMARY_DIR / "HT29_TReK_notebook06b_feature_universe_summary.tsv"
metadata_mismatches.to_csv(alignment_summary_path, sep="\t", index=False)
feature_universe_summary.to_csv(feature_universe_path, sep="\t", index=False)

print("Loaded expression signatures:", adata_signature)
print("Loaded VIPER activity:", adata_activity)
print("Shared signature IDs:", len(shared_signatures))
print("Saved:", alignment_summary_path)
print("Saved:", feature_universe_path)
display(metadata_mismatches)
display(feature_universe_summary)"""
    ),
    code(
        r"""def dense_matrix(matrix) -> np.ndarray:
    if sparse.issparse(matrix):
        matrix = matrix.toarray()
    matrix = np.asarray(matrix)
    if not np.issubdtype(matrix.dtype, np.floating):
        matrix = matrix.astype(float)
    return matrix


signature_matrix = dense_matrix(adata_signature.X)
activity_matrix = dense_matrix(adata_activity.X)

if signature_matrix.dtype == np.float64:
    signature_matrix = signature_matrix.astype(np.float32, copy=False)
if activity_matrix.dtype == np.float64:
    activity_matrix = activity_matrix.astype(np.float32, copy=False)

print("Signature matrix shape:", signature_matrix.shape)
print("Activity matrix shape:", activity_matrix.shape)
print("Signature finite fraction:", float(np.isfinite(signature_matrix).mean()))
print("Activity finite fraction:", float(np.isfinite(activity_matrix).mean()))

if not np.isfinite(signature_matrix).all():
    raise ValueError("The aligned metacell expression signature matrix contains non-finite values.")

if not np.isfinite(activity_matrix).all():
    raise ValueError("The aligned metacell VIPER activity matrix contains non-finite values.")"""
    ),
    markdown(
        """## 5. Build target-level metacell matrices

Purpose: aggregate guide/construct-level signatures to `timepoint x target gene` rows for expression and VIPER activity.

Expected output: target-level expression and activity dimensions, metadata tables, and activity z-scores within timepoint.

How to interpret: expression values are signed metacell `log2FC` from notebook 02b. Activity values are inferred VIPER activity from notebook 05b. The target-level activity matrix prefers the notebook-05b saved target summary when available; otherwise it is recomputed from the aligned activity AnnData.
"""
    ),
    code(
        r"""def parse_group_label(label: object) -> dict[str, str]:
    parsed = {}
    for chunk in str(label).split("|"):
        if "=" not in chunk:
            continue
        key, value = chunk.split("=", 1)
        parsed[key] = value
    return parsed


def make_group_label(timepoint: str, target: str) -> str:
    return f"{TIMEPOINT_COL}={timepoint}|{TARGET_COL}={target}"


def aggregate_matrix_to_targets(
    matrix: np.ndarray,
    obs: pd.DataFrame,
    var_names: pd.Index,
    aggregation: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    obs_for_grouping = obs[[TIMEPOINT_COL, TARGET_COL]].astype(str).copy()
    valid_mask = ~obs_for_grouping[TARGET_COL].isin(EXCLUDE_TARGET_LABELS)
    valid_positions = np.flatnonzero(valid_mask.to_numpy())
    obs_valid = obs_for_grouping.loc[valid_mask].copy()

    rows = []
    records = []

    for group_key, local_positions in obs_valid.groupby([TIMEPOINT_COL, TARGET_COL], observed=True).indices.items():
        if not isinstance(group_key, tuple):
            group_key = (group_key,)
        timepoint, target = [str(value) for value in group_key]
        positions = valid_positions[np.asarray(local_positions)]

        if positions.shape[0] < MIN_SIGNATURES_PER_TARGET:
            continue

        block = matrix[positions, :]
        if aggregation == "median":
            values = np.nanmedian(block, axis=0)
        elif aggregation == "mean":
            values = np.nanmean(block, axis=0)
        else:
            raise ValueError("aggregation must be 'median' or 'mean'.")

        group_label = make_group_label(timepoint, target)
        rows.append(pd.Series(values, index=var_names, name=group_label))

        record = {
            "group_label": group_label,
            TIMEPOINT_COL: timepoint,
            TARGET_COL: target,
            "n_signatures": int(positions.shape[0]),
        }

        if "n_target_cells" in obs.columns:
            target_cells = pd.to_numeric(obs.iloc[positions]["n_target_cells"], errors="coerce")
            record["total_target_cells_across_signatures"] = float(target_cells.sum())
            record["median_target_cells_per_signature"] = float(target_cells.median())

        records.append(record)

    if not rows:
        raise ValueError("No target-level rows could be aggregated with the current settings.")

    target_matrix = pd.concat(rows, axis=1).T.astype(np.float32)
    target_metadata = pd.DataFrame(records).set_index("group_label", drop=False)
    target_metadata = target_metadata.loc[target_matrix.index]
    return target_matrix, target_metadata


target_expression, target_expression_metadata = aggregate_matrix_to_targets(
    matrix=signature_matrix,
    obs=signature_obs,
    var_names=pd.Index(adata_signature.var_names.astype(str)),
    aggregation=TARGET_AGGREGATION_METHOD,
)

if TARGET_ACTIVITY_PATH.is_file():
    target_activity = pd.read_csv(TARGET_ACTIVITY_PATH, sep="\t", index_col=0)
    target_activity = target_activity.astype(np.float32)
    target_activity_metadata = pd.DataFrame(
        [parse_group_label(label) for label in target_activity.index],
        index=target_activity.index,
    )
    target_activity_metadata.insert(0, "group_label", target_activity.index.astype(str))

    if TARGET_ACTIVITY_GROUP_SIZE_PATH.is_file():
        target_sizes = pd.read_csv(TARGET_ACTIVITY_GROUP_SIZE_PATH, sep="\t")
        if "group_label" in target_sizes.columns:
            target_activity_metadata = (
                target_activity_metadata
                .merge(target_sizes, on="group_label", how="left", suffixes=("", "_from_05b"))
                .set_index("group_label", drop=False)
            )
        else:
            target_activity_metadata = target_activity_metadata.set_index("group_label", drop=False)
    else:
        target_activity_metadata = target_activity_metadata.set_index("group_label", drop=False)

    target_activity_source = str(TARGET_ACTIVITY_PATH)
else:
    target_activity, target_activity_metadata = aggregate_matrix_to_targets(
        matrix=activity_matrix,
        obs=signature_obs,
        var_names=pd.Index(adata_activity.var_names.astype(str)),
        aggregation=TARGET_AGGREGATION_METHOD,
    )
    target_activity_source = "computed_from_activity_h5ad"

for metadata in [target_expression_metadata, target_activity_metadata]:
    for column in [TIMEPOINT_COL, TARGET_COL]:
        if column not in metadata.columns:
            raise ValueError(f"Target-level metadata is missing {column!r}.")
        metadata[column] = metadata[column].astype(str)

target_expression_metadata_path = SUMMARY_DIR / "HT29_TReK_notebook06b_target_expression_metadata.tsv"
target_activity_metadata_path = SUMMARY_DIR / "HT29_TReK_notebook06b_target_activity_metadata.tsv"
target_expression_metadata.to_csv(target_expression_metadata_path, sep="\t", index=False)
target_activity_metadata.to_csv(target_activity_metadata_path, sep="\t", index=False)

print("Target expression matrix:", target_expression.shape)
print("Target activity matrix:", target_activity.shape)
print("Target activity source:", target_activity_source)
print("Saved:", target_expression_metadata_path)
print("Saved:", target_activity_metadata_path)
display(target_expression_metadata.head())
display(target_activity_metadata.head())"""
    ),
    code(
        r"""def standardize_by_timepoint(
    matrix: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    z_parts = []

    for timepoint, labels in metadata.groupby(TIMEPOINT_COL, observed=True).groups.items():
        labels = pd.Index(labels).intersection(matrix.index)
        block = matrix.loc[labels].astype(float)
        center = block.mean(axis=0)
        scale = block.std(axis=0, ddof=1).replace(0, np.nan)
        z_block = (block - center).divide(scale, axis=1)
        z_parts.append(z_block)

    return pd.concat(z_parts, axis=0).loc[matrix.index]


target_expression_z = standardize_by_timepoint(target_expression, target_expression_metadata)
target_activity_z = standardize_by_timepoint(target_activity, target_activity_metadata)

target_activity_z_path = PLOT_DATA_DIR / "HT29_TReK_metacell_target_viper_activity_timepoint_zscore.tsv.gz"
target_activity_z.to_csv(target_activity_z_path, sep="\t", compression="gzip")

target_matrix_summary = pd.DataFrame(
    [
        {
            "matrix": "target_expression_log2fc",
            "n_rows": target_expression.shape[0],
            "n_features": target_expression.shape[1],
            "aggregation": TARGET_AGGREGATION_METHOD,
            "source": str(SIGNATURE_H5AD_PATH),
        },
        {
            "matrix": "target_viper_activity",
            "n_rows": target_activity.shape[0],
            "n_features": target_activity.shape[1],
            "aggregation": TARGET_ACTIVITY_MATRIX_MODE,
            "source": target_activity_source,
        },
    ]
)

target_matrix_summary_path = SUMMARY_DIR / "HT29_TReK_notebook06b_target_matrix_summary.tsv"
target_matrix_summary.to_csv(target_matrix_summary_path, sep="\t", index=False)

print("Saved:", target_activity_z_path)
print("Saved:", target_matrix_summary_path)
display(target_matrix_summary)"""
    ),
    markdown(
        """## 6. Self-inactivation after TR silencing

Purpose: ask whether silencing a regulator lowers its own inferred VIPER activity in target-level metacell summaries.

Expected output: a self-activity table, a timepoint summary, and two figures.

How to interpret: `self_activity_zscore` is computed within timepoint against other target-gene metacell summaries for the same regulator. Negative values mean the silenced regulator has lower inferred activity than the same-timepoint target-level background. This is an effect-size screen, not a cell-level Mann-Whitney test.
"""
    ),
    code(
        r"""self_records = []

for group_label, row in target_activity_metadata.iterrows():
    timepoint = str(row[TIMEPOINT_COL])
    target = str(row[TARGET_COL])

    if target in EXCLUDE_TARGET_LABELS or target not in target_activity.columns:
        continue
    if group_label not in target_activity.index:
        continue

    background_labels = target_activity_metadata.index[
        (target_activity_metadata[TIMEPOINT_COL].astype(str) == timepoint)
        & (target_activity_metadata[TARGET_COL].astype(str) != target)
    ]
    background_labels = pd.Index(background_labels).intersection(target_activity.index)

    if len(background_labels) < 2:
        continue

    background_values = target_activity.loc[background_labels, target].astype(float)
    background_mean = float(background_values.mean())
    background_sd = float(background_values.std(ddof=1))
    self_activity_value = float(target_activity.loc[group_label, target])
    self_activity_zscore = (
        (self_activity_value - background_mean) / background_sd
        if background_sd > 0
        else np.nan
    )

    self_records.append(
        {
            "group_label": group_label,
            TIMEPOINT_COL: timepoint,
            TARGET_COL: target,
            "regulator": target,
            "n_signatures": row.get("n_signatures", np.nan),
            "self_activity": self_activity_value,
            "background_mean_self_activity": background_mean,
            "background_sd_self_activity": background_sd,
            "self_activity_zscore": self_activity_zscore,
        }
    )

self_activity = pd.DataFrame(self_records)

if self_activity.empty:
    raise ValueError("No target-level self-activity rows could be evaluated.")

self_activity["strong_self_inactivation"] = (
    self_activity["self_activity_zscore"] <= SELF_ACTIVITY_Z_THRESHOLD
)

self_activity = self_activity.sort_values(
    [TIMEPOINT_COL, "self_activity_zscore"],
    ascending=[True, True],
).reset_index(drop=True)

self_activity_path = TABLE_DIR / "HT29_TReK_metacell_self_inactivation_viper_activity.tsv"
self_activity.to_csv(self_activity_path, sep="\t", index=False)

self_summary = (
    self_activity
    .groupby(TIMEPOINT_COL, observed=True)
    .agg(
        n_regulators_tested=("regulator", "nunique"),
        n_strong_self_inactivated=("strong_self_inactivation", "sum"),
        median_self_activity_zscore=("self_activity_zscore", "median"),
    )
    .reset_index()
)
self_summary["fraction_strong_self_inactivated"] = (
    self_summary["n_strong_self_inactivated"] / self_summary["n_regulators_tested"]
)

self_summary_path = SUMMARY_DIR / "HT29_TReK_metacell_self_inactivation_summary.tsv"
self_summary.to_csv(self_summary_path, sep="\t", index=False)

print("Saved:", self_activity_path)
print("Saved:", self_summary_path)
display(self_summary)
display(self_activity.head(40))"""
    ),
    code(
        r"""fig, ax = plt.subplots(figsize=(6, 4))
sns.barplot(
    data=self_summary,
    x=TIMEPOINT_COL,
    y="fraction_strong_self_inactivated",
    color="#4C78A8",
    ax=ax,
)
ax.set_xlabel("Timepoint")
ax.set_ylabel(f"Fraction with self-activity z <= {SELF_ACTIVITY_Z_THRESHOLD:g}")
ax.set_ylim(0, max(0.05, min(1.0, self_summary["fraction_strong_self_inactivated"].max() * 1.25)))
ax.set_title("Metacell VIPER self-inactivation after TR silencing")

for patch, (_, row) in zip(ax.patches, self_summary.iterrows(), strict=False):
    ax.text(
        patch.get_x() + patch.get_width() / 2,
        patch.get_height(),
        f"{int(row['n_strong_self_inactivated'])}/{int(row['n_regulators_tested'])}",
        ha="center",
        va="bottom",
        fontsize=10,
    )

plt.tight_layout()
save_current_figure("metacell_self_inactivation_fraction_by_timepoint")
plt.show()

fig, ax = plt.subplots(figsize=(8, 5))
plot_self = self_activity.copy()
plot_self["n_signatures_plot"] = pd.to_numeric(plot_self["n_signatures"], errors="coerce").fillna(1)

sns.scatterplot(
    data=plot_self,
    x="n_signatures_plot",
    y="self_activity_zscore",
    hue=TIMEPOINT_COL,
    size="n_signatures_plot",
    sizes=(40, 180),
    alpha=0.8,
    ax=ax,
)
ax.axhline(0, color="black", linewidth=1, linestyle="--")
ax.axhline(SELF_ACTIVITY_Z_THRESHOLD, color="#1F77B4", linewidth=1, linestyle=":")
ax.set_xlabel("Guide/construct signatures per target")
ax.set_ylabel("Self-activity z-score within timepoint")
ax.set_title("Metacell self-inactivation strength and signature support")

label_df = self_activity.sort_values("self_activity_zscore").groupby(TIMEPOINT_COL, observed=True).head(8)
for _, row in label_df.iterrows():
    ax.text(
        max(float(row.get("n_signatures", 1)), 1.0),
        row["self_activity_zscore"],
        row["regulator"],
        fontsize=8,
        ha="left",
        va="center",
    )

plt.tight_layout()
save_current_figure("metacell_self_activity_zscore_by_signature_support")
plt.show()"""
    ),
    markdown(
        """## 7. Expression and VIPER activity identity checks

Purpose: compare targeted transcript reduction in notebook-02b metacell expression signatures with matched VIPER self-activity reduction from notebook 05b.

Expected output: expression identity tables, selected expression heatmaps, a matched expression/VIPER diagonal table, a correlation summary, and paired identity plots.

How to interpret: values are same-timepoint target-level z-scores. Negative expression values mean lower expression signature for the measured gene after the row perturbation. Negative VIPER values mean lower inferred activity for the measured regulator after the row perturbation. The strongest matched identity signal appears in the lower-left quadrant of the scatter plot.
"""
    ),
    code(
        r"""expression_identity_records = []

for group_label, row in target_expression_metadata.iterrows():
    timepoint = str(row[TIMEPOINT_COL])
    target = str(row[TARGET_COL])

    if target in EXCLUDE_TARGET_LABELS or target not in target_expression.columns:
        continue
    if group_label not in target_expression.index:
        continue

    expression_identity_records.append(
        {
            "group_label": group_label,
            TIMEPOINT_COL: timepoint,
            TARGET_COL: target,
            "target_gene": target,
            "n_signatures": row.get("n_signatures", np.nan),
            "target_expression_log2fc": float(target_expression.loc[group_label, target]),
            "expression_effect_zscore": float(target_expression_z.loc[group_label, target]),
        }
    )

expression_identity = pd.DataFrame(expression_identity_records)

if expression_identity.empty:
    raise ValueError("No target-level expression identity rows could be evaluated.")

expression_identity["strong_expression_reduction"] = (
    expression_identity["expression_effect_zscore"] <= EXPRESSION_EFFECT_Z_THRESHOLD
)
expression_identity["identity_label"] = (
    expression_identity[TIMEPOINT_COL].astype(str)
    + " | "
    + expression_identity["target_gene"].astype(str)
)

expression_identity = expression_identity.sort_values(
    [TIMEPOINT_COL, "expression_effect_zscore"],
    ascending=[True, True],
).reset_index(drop=True)

expression_identity_path = TABLE_DIR / "HT29_TReK_metacell_gene_expression_identity_diagonal.tsv"
expression_identity.to_csv(expression_identity_path, sep="\t", index=False)

expression_identity_summary = (
    expression_identity
    .groupby(TIMEPOINT_COL, observed=True)
    .agg(
        n_targets_tested=("target_gene", "nunique"),
        n_strong_expression_reduced=("strong_expression_reduction", "sum"),
        median_expression_effect_zscore=("expression_effect_zscore", "median"),
    )
    .reset_index()
)
expression_identity_summary["fraction_strong_expression_reduced"] = (
    expression_identity_summary["n_strong_expression_reduced"]
    / expression_identity_summary["n_targets_tested"]
)

expression_identity_summary_path = SUMMARY_DIR / "HT29_TReK_metacell_gene_expression_identity_summary.tsv"
expression_identity_summary.to_csv(expression_identity_summary_path, sep="\t", index=False)

print("Saved:", expression_identity_path)
print("Saved:", expression_identity_summary_path)
display(expression_identity_summary)
display(expression_identity.head(40))"""
    ),
    code(
        r"""selected_expression_identity_parts = []

for timepoint, group in expression_identity.groupby(TIMEPOINT_COL, observed=True):
    strongest = group.nsmallest(
        GENE_EXPRESSION_IDENTITY_TOP_N,
        "expression_effect_zscore",
    ).assign(selection_group="strongest_reduced")
    weakest = group.nlargest(
        GENE_EXPRESSION_IDENTITY_TOP_N,
        "expression_effect_zscore",
    ).assign(selection_group="weakest_or_increased")
    selected_expression_identity_parts.append(pd.concat([strongest, weakest], ignore_index=True))

selected_expression_identity = (
    pd.concat(selected_expression_identity_parts, ignore_index=True)
    .drop_duplicates(subset=[TIMEPOINT_COL, "target_gene"], keep="first")
    .sort_values([TIMEPOINT_COL, "selection_group", "expression_effect_zscore"])
    .reset_index(drop=True)
)

selected_expression_identity_path = TABLE_DIR / "HT29_TReK_metacell_gene_expression_identity_top_bottom_targets.tsv"
selected_expression_identity.to_csv(selected_expression_identity_path, sep="\t", index=False)

expression_diagonal_heatmap = selected_expression_identity.set_index("identity_label")[
    ["expression_effect_zscore"]
].rename(columns={"expression_effect_zscore": "Target transcript expression z-score"})

expression_diagonal_heatmap_path = (
    PLOT_DATA_DIR / "HT29_TReK_metacell_gene_expression_identity_top_bottom_diagonal.tsv"
)
expression_diagonal_heatmap.to_csv(expression_diagonal_heatmap_path, sep="\t")

fig_height = max(5, min(24, 0.08 * expression_diagonal_heatmap.shape[0] + 2))
fig, ax = plt.subplots(figsize=(6, fig_height))
sns.heatmap(
    expression_diagonal_heatmap,
    cmap="vlag",
    center=0,
    linewidths=0.1,
    linecolor="white",
    yticklabels=expression_diagonal_heatmap.shape[0] <= 120,
    cbar_kws={"label": "Target-level expression z-score"},
    ax=ax,
)
ax.set_xlabel("")
ax.set_ylabel("Timepoint | silenced gene")
ax.set_title("Metacell expression identity diagonal")
plt.tight_layout()
save_current_figure("metacell_gene_expression_identity_diagonal_top_bottom")
plt.show()

expression_identity_matrix_paths = []

for timepoint, selected_group in selected_expression_identity.groupby(TIMEPOINT_COL, observed=True):
    timepoint_label = sanitize_label(str(timepoint))
    selected_group = selected_group.sort_values(
        ["selection_group", "expression_effect_zscore"],
        ascending=[True, True],
    )
    selected_genes = selected_group["target_gene"].astype(str).drop_duplicates().tolist()
    row_labels = selected_group["identity_label"].astype(str).tolist()
    row_group_labels = selected_group["group_label"].astype(str).tolist()

    expression_identity_matrix_selected = target_expression_z.loc[
        row_group_labels,
        selected_genes,
    ].copy()
    expression_identity_matrix_selected.index = row_labels

    expression_identity_matrix_path = (
        PLOT_DATA_DIR
        / f"HT29_TReK_metacell_gene_expression_identity_matrix_{timepoint_label}_top_bottom.tsv"
    )
    expression_identity_matrix_selected.to_csv(expression_identity_matrix_path, sep="\t")
    expression_identity_matrix_paths.append(expression_identity_matrix_path)

    fig_width = max(8, min(24, 0.08 * expression_identity_matrix_selected.shape[1] + 5))
    fig_height = max(6, min(24, 0.06 * expression_identity_matrix_selected.shape[0] + 4))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    sns.heatmap(
        expression_identity_matrix_selected.astype(float),
        cmap="vlag",
        center=0,
        xticklabels=expression_identity_matrix_selected.shape[1] <= 60,
        yticklabels=expression_identity_matrix_selected.shape[0] <= 80,
        cbar_kws={"label": "Measured gene expression z-score"},
        ax=ax,
    )
    ax.set_xlabel("Measured expression gene")
    ax.set_ylabel("Silenced gene")
    ax.set_title(f"Metacell expression identity matrix, {timepoint}")
    plt.tight_layout()
    save_current_figure(f"metacell_gene_expression_identity_matrix_{timepoint_label}_top_bottom")
    plt.show()

print("Saved:", selected_expression_identity_path)
print("Saved:", expression_diagonal_heatmap_path)
for path in expression_identity_matrix_paths:
    print("Saved:", path)"""
    ),
    code(
        r"""paired_records = []
shared_target_rows = pd.Index(target_expression.index).intersection(target_activity.index)

for group_label in shared_target_rows:
    target = str(target_expression_metadata.loc[group_label, TARGET_COL])
    timepoint = str(target_expression_metadata.loc[group_label, TIMEPOINT_COL])

    if target in EXCLUDE_TARGET_LABELS:
        continue
    if target not in target_expression.columns or target not in target_activity.columns:
        continue

    expression_z = float(target_expression_z.loc[group_label, target])
    activity_z = float(target_activity_z.loc[group_label, target])

    paired_records.append(
        {
            "group_label": group_label,
            TIMEPOINT_COL: timepoint,
            TARGET_COL: target,
            "regulator": target,
            "n_expression_signatures": target_expression_metadata.loc[group_label].get("n_signatures", np.nan),
            "n_activity_signatures": target_activity_metadata.loc[group_label].get("n_signatures", np.nan)
            if group_label in target_activity_metadata.index
            else np.nan,
            "target_expression_log2fc": float(target_expression.loc[group_label, target]),
            "matched_viper_activity": float(target_activity.loc[group_label, target]),
            "expression_effect_zscore": expression_z,
            "viper_activity_effect_zscore": activity_z,
            "matched_reduction_score": max(expression_z, activity_z),
            "identity_product_score": expression_z * activity_z,
        }
    )

identity_diagonal = pd.DataFrame(paired_records)

if identity_diagonal.empty:
    raise ValueError("No matched target-level expression and VIPER identity pairs were found.")

identity_diagonal["both_reduced"] = (
    (identity_diagonal["expression_effect_zscore"] < 0)
    & (identity_diagonal["viper_activity_effect_zscore"] < 0)
)
identity_diagonal["identity_label"] = (
    identity_diagonal[TIMEPOINT_COL].astype(str)
    + " | "
    + identity_diagonal["regulator"].astype(str)
)

identity_diagonal = identity_diagonal.sort_values(
    [TIMEPOINT_COL, "matched_reduction_score"],
    ascending=[True, True],
).reset_index(drop=True)

identity_diagonal_path = TABLE_DIR / "HT29_TReK_metacell_gene_expression_viper_activity_identity_diagonal.tsv"
identity_diagonal.to_csv(identity_diagonal_path, sep="\t", index=False)

print("Saved:", identity_diagonal_path)
display(identity_diagonal.head(60))"""
    ),
    code(
        r"""def correlation_record(label: str, data: pd.DataFrame) -> dict[str, object]:
    data = data.dropna(subset=["expression_effect_zscore", "viper_activity_effect_zscore"])
    record = {
        "timepoint": label,
        "n_identity_pairs": data.shape[0],
        "pearson_r": np.nan,
        "pearson_p": np.nan,
        "spearman_rho": np.nan,
        "spearman_p": np.nan,
    }

    if (
        data.shape[0] >= 3
        and data["expression_effect_zscore"].nunique(dropna=True) > 1
        and data["viper_activity_effect_zscore"].nunique(dropna=True) > 1
    ):
        pearson = stats.pearsonr(data["expression_effect_zscore"], data["viper_activity_effect_zscore"])
        spearman = stats.spearmanr(data["expression_effect_zscore"], data["viper_activity_effect_zscore"])
        record.update(
            {
                "pearson_r": pearson.statistic,
                "pearson_p": pearson.pvalue,
                "spearman_rho": spearman.statistic,
                "spearman_p": spearman.pvalue,
            }
        )

    return record


identity_correlation = pd.DataFrame(
    [correlation_record("all", identity_diagonal)]
    + [
        correlation_record(str(timepoint), group)
        for timepoint, group in identity_diagonal.groupby(TIMEPOINT_COL, observed=True)
    ]
)

identity_correlation_path = SUMMARY_DIR / "HT29_TReK_metacell_gene_expression_viper_activity_identity_correlation.tsv"
identity_correlation.to_csv(identity_correlation_path, sep="\t", index=False)

print("Saved:", identity_correlation_path)
display(identity_correlation)

plot_identity = identity_diagonal.dropna(
    subset=["expression_effect_zscore", "viper_activity_effect_zscore"]
).copy()

fig, ax = plt.subplots(figsize=(7, 6))
sns.scatterplot(
    data=plot_identity,
    x="expression_effect_zscore",
    y="viper_activity_effect_zscore",
    hue=TIMEPOINT_COL,
    size="n_expression_signatures",
    sizes=(35, 180),
    alpha=0.75,
    ax=ax,
)

ax.axhline(0, color="black", linewidth=1, linestyle="--")
ax.axvline(0, color="black", linewidth=1, linestyle="--")
ax.set_xlabel("Target transcript expression z-score")
ax.set_ylabel("Matched VIPER activity z-score")

overall_rho = identity_correlation.loc[
    identity_correlation["timepoint"] == "all",
    "spearman_rho",
].iloc[0]
overall_p = identity_correlation.loc[
    identity_correlation["timepoint"] == "all",
    "spearman_p",
].iloc[0]

if np.isfinite(overall_rho):
    ax.set_title(f"Metacell expression vs matched VIPER identity\nSpearman rho={overall_rho:.2f}, p={overall_p:.2g}")
else:
    ax.set_title("Metacell expression vs matched VIPER identity")

label_identity = pd.concat(
    [
        plot_identity.loc[plot_identity["regulator"].isin(FOCUS_GENES)],
        plot_identity.sort_values("matched_reduction_score").head(12),
    ],
    ignore_index=True,
).drop_duplicates(subset=[TIMEPOINT_COL, "regulator"])

for _, row in label_identity.iterrows():
    ax.text(
        row["expression_effect_zscore"],
        row["viper_activity_effect_zscore"],
        row["regulator"],
        fontsize=8,
        ha="left",
        va="center",
    )

ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left")
plt.tight_layout()
save_current_figure("metacell_gene_expression_vs_viper_activity_identity_scatter")
plt.show()

selected_identity = pd.concat(
    [
        identity_diagonal.loc[identity_diagonal["regulator"].isin(FOCUS_GENES)],
        identity_diagonal.sort_values("matched_reduction_score").head(GENE_ACTIVITY_IDENTITY_TOP_N),
    ],
    ignore_index=True,
).drop_duplicates(subset=[TIMEPOINT_COL, "regulator"])

selected_identity = selected_identity.sort_values(
    [TIMEPOINT_COL, "matched_reduction_score"],
    ascending=[True, True],
).reset_index(drop=True)

identity_heatmap = selected_identity.set_index("identity_label")[
    ["expression_effect_zscore", "viper_activity_effect_zscore"]
].rename(
    columns={
        "expression_effect_zscore": "Transcript expression z-score",
        "viper_activity_effect_zscore": "VIPER activity z-score",
    }
)

identity_heatmap_path = PLOT_DATA_DIR / "HT29_TReK_metacell_gene_expression_viper_activity_identity_heatmap.tsv"
identity_heatmap.to_csv(identity_heatmap_path, sep="\t")

fig_height = max(4, min(18, 0.25 * identity_heatmap.shape[0] + 1.5))
fig, ax = plt.subplots(figsize=(7, fig_height))
sns.heatmap(
    identity_heatmap,
    cmap="vlag",
    center=0,
    linewidths=0.2,
    linecolor="white",
    cbar_kws={"label": "Target-level z-score"},
    ax=ax,
)
ax.set_xlabel("")
ax.set_ylabel("Timepoint | silenced gene")
ax.set_title("Metacell identity diagonal: expression and matched VIPER activity")
plt.tight_layout()
save_current_figure("metacell_gene_expression_viper_activity_identity_heatmap")
plt.show()

print("Saved:", identity_heatmap_path)"""
    ),
    markdown(
        """## 8. Activity-regulating edge table

Purpose: build a lightweight activity-regulating edge table from target-level metacell VIPER activity profiles.

Expected output: a full perturbation-to-activity effect table, thresholded edge tables, an edge-count summary, and a count plot.

How to interpret: each source is a silenced target gene and each target is a VIPER regulator. Negative z-scores indicate lower inferred target-regulator activity than other same-timepoint perturbations; positive z-scores indicate higher inferred activity. These are exploratory activity associations, not finalized causal ARN edges.
"""
    ),
    code(
        r"""effect_z_long = (
    target_activity_z
    .rename_axis("group_label")
    .stack(dropna=True)
    .rename("activity_zscore")
    .reset_index()
    .rename(columns={"level_1": "target_regulator"})
)

effect_mean_long = (
    target_activity
    .rename_axis("group_label")
    .stack(dropna=True)
    .rename("activity")
    .reset_index()
    .rename(columns={"level_1": "target_regulator"})
)

effect_table = effect_z_long.merge(
    effect_mean_long,
    on=["group_label", "target_regulator"],
    how="left",
)

effect_metadata = target_activity_metadata.reset_index(drop=True)
effect_metadata_cols = [
    col
    for col in ["group_label", TIMEPOINT_COL, TARGET_COL, "n_signatures"]
    if col in effect_metadata.columns
]
effect_table = effect_table.merge(
    effect_metadata[effect_metadata_cols],
    on="group_label",
    how="left",
)

effect_table = effect_table.rename(columns={TARGET_COL: "source_perturbation"})
effect_table["edge_mode"] = np.where(effect_table["activity_zscore"] >= 0, "activation", "repression")
effect_table["is_self_edge"] = (
    effect_table["source_perturbation"].astype(str)
    == effect_table["target_regulator"].astype(str)
)
effect_table["abs_activity_zscore"] = effect_table["activity_zscore"].abs()

edge_table = (
    effect_table
    .loc[effect_table["abs_activity_zscore"] >= ACTIVITY_EDGE_Z_THRESHOLD]
    .sort_values([TIMEPOINT_COL, "abs_activity_zscore"], ascending=[True, False])
    .reset_index(drop=True)
)

effect_table_path = TABLE_DIR / "HT29_TReK_metacell_activity_effect_table.tsv.gz"
edge_table_path = TABLE_DIR / "HT29_TReK_metacell_exploratory_activity_regulating_edges.tsv"
top_edge_path = TABLE_DIR / f"HT29_TReK_metacell_top{N_TOP_EDGES_PER_TIMEPOINT}_activity_edges_by_timepoint.tsv"

effect_table.to_csv(effect_table_path, sep="\t", index=False, compression="gzip")
edge_table.to_csv(edge_table_path, sep="\t", index=False)

top_edges = (
    edge_table
    .groupby(TIMEPOINT_COL, observed=True)
    .head(N_TOP_EDGES_PER_TIMEPOINT)
    .reset_index(drop=True)
)
top_edges.to_csv(top_edge_path, sep="\t", index=False)

print("All effect table rows:", effect_table.shape[0])
print("Edges passing threshold:", edge_table.shape[0])
print("Saved:", effect_table_path)
print("Saved:", edge_table_path)
print("Saved:", top_edge_path)
display(top_edges.head(80))"""
    ),
    code(
        r"""edge_summary = (
    edge_table
    .groupby([TIMEPOINT_COL, "edge_mode"], observed=True)
    .agg(
        n_edges=("target_regulator", "size"),
        n_source_perturbations=("source_perturbation", "nunique"),
        n_target_regulators=("target_regulator", "nunique"),
    )
    .reset_index()
)

edge_summary_path = SUMMARY_DIR / "HT29_TReK_metacell_activity_edge_summary.tsv"
edge_summary.to_csv(edge_summary_path, sep="\t", index=False)

print("Saved:", edge_summary_path)
display(edge_summary)

fig, ax = plt.subplots(figsize=(7, 4))
sns.barplot(
    data=edge_summary,
    x=TIMEPOINT_COL,
    y="n_edges",
    hue="edge_mode",
    palette={"activation": "#D62728", "repression": "#1F77B4"},
    ax=ax,
)
ax.set_xlabel("Timepoint")
ax.set_ylabel(f"Edges with abs(z) >= {ACTIVITY_EDGE_Z_THRESHOLD}")
ax.set_title("Metacell exploratory activity-regulating edges")
plt.tight_layout()
save_current_figure("metacell_activity_edge_counts_by_timepoint")
plt.show()"""
    ),
    markdown(
        """## 9. Wnt/TGF/MYC and E2F module heatmaps

Purpose: focus the metacell activity-effect matrix on manuscript-relevant Wnt/TGF/MYC and E2F regulators.

Expected output: focus heatmaps and a thresholded focus-module edge table, with an optional network plot if `networkx` is installed.

How to interpret: rows are silenced target-gene summaries and columns are VIPER regulators. Negative values indicate reduced inferred regulator activity relative to same-timepoint target-level background.
"""
    ),
    code(
        r"""def plot_focus_heatmap(
    focus_name: str,
    focus_genes: list[str],
    figure_stem: str,
) -> pd.DataFrame:
    available_columns = [gene for gene in focus_genes if gene in target_activity_z.columns]
    available_rows = target_activity_metadata[TARGET_COL].isin(focus_genes)

    if not available_columns or not bool(available_rows.any()):
        print(f"Skipping {focus_name}: no matching rows or columns.")
        return pd.DataFrame()

    plot_data = target_activity_z.loc[available_rows, available_columns].copy()
    plot_metadata = target_activity_metadata.loc[plot_data.index].copy()

    if "n_signatures" in plot_metadata.columns:
        n_signature_labels = (
            pd.to_numeric(plot_metadata["n_signatures"], errors="coerce")
            .fillna(0)
            .astype(int)
            .astype(str)
        )
    else:
        n_signature_labels = pd.Series("NA", index=plot_metadata.index)

    row_labels = (
        plot_metadata[TIMEPOINT_COL].astype(str)
        + " | "
        + plot_metadata[TARGET_COL].astype(str)
        + " (n="
        + n_signature_labels
        + ")"
    )
    plot_data.index = row_labels

    height = max(4, min(12, 0.35 * plot_data.shape[0] + 1.5))
    width = max(6, min(14, 0.55 * plot_data.shape[1] + 3))

    fig, ax = plt.subplots(figsize=(width, height))
    sns.heatmap(
        plot_data,
        cmap="vlag",
        center=0,
        linewidths=0.25,
        linecolor="white",
        cbar_kws={"label": "Activity z-score within timepoint"},
        ax=ax,
    )
    ax.set_xlabel("VIPER activity regulator")
    ax.set_ylabel("Silenced target")
    ax.set_title(f"{focus_name}: metacell perturbation-to-activity effects")
    plt.tight_layout()
    save_current_figure(figure_stem)
    plt.show()

    plot_data_path = PLOT_DATA_DIR / f"HT29_TReK_{figure_stem}_complete_rows.tsv"
    plot_data.to_csv(plot_data_path, sep="\t")
    print("Saved:", plot_data_path)

    return plot_data


wnt_tgf_myc_heatmap = plot_focus_heatmap(
    focus_name="Wnt/TGF/MYC module",
    focus_genes=WNT_TGF_MYC_GENES,
    figure_stem="metacell_wnt_tgf_myc_activity_heatmap",
)

e2f_heatmap = plot_focus_heatmap(
    focus_name="E2F and cell-cycle module",
    focus_genes=E2F_CELL_CYCLE_GENES,
    figure_stem="metacell_e2f_cell_cycle_activity_heatmap",
)"""
    ),
    code(
        r"""focus_edge_table = edge_table.loc[
    edge_table["source_perturbation"].isin(FOCUS_GENES)
    & edge_table["target_regulator"].isin(FOCUS_GENES)
].copy()

focus_edge_path = TABLE_DIR / "HT29_TReK_metacell_focus_module_activity_edges.tsv"
focus_edge_table.to_csv(focus_edge_path, sep="\t", index=False)

print("Saved:", focus_edge_path)
display(focus_edge_table.head(100))

try:
    import networkx as nx

    if focus_edge_table.empty:
        print("No focus-module edges passed the threshold.")
    else:
        for timepoint, timepoint_edges in focus_edge_table.groupby(TIMEPOINT_COL, observed=True):
            graph = nx.DiGraph()
            for gene in sorted(set(timepoint_edges["source_perturbation"]) | set(timepoint_edges["target_regulator"])):
                graph.add_node(gene)

            for _, row in timepoint_edges.iterrows():
                graph.add_edge(
                    row["source_perturbation"],
                    row["target_regulator"],
                    weight=float(row["abs_activity_zscore"]),
                    mode=row["edge_mode"],
                )

            pos = nx.spring_layout(graph, seed=RANDOM_SEED, k=0.9)
            edge_colors = [
                "#D62728" if graph.edges[edge]["mode"] == "activation" else "#1F77B4"
                for edge in graph.edges
            ]
            edge_widths = [
                max(1.0, min(6.0, graph.edges[edge]["weight"]))
                for edge in graph.edges
            ]

            fig, ax = plt.subplots(figsize=(8, 6))
            nx.draw_networkx_nodes(
                graph,
                pos,
                node_color="#F2F2F2",
                edgecolors="#333333",
                linewidths=1.0,
                node_size=900,
                ax=ax,
            )
            nx.draw_networkx_labels(graph, pos, font_size=9, ax=ax)
            nx.draw_networkx_edges(
                graph,
                pos,
                edge_color=edge_colors,
                width=edge_widths,
                arrows=True,
                arrowsize=14,
                connectionstyle="arc3,rad=0.08",
                ax=ax,
            )
            ax.set_title(f"Metacell focus-module activity edges, {timepoint}")
            ax.axis("off")
            plt.tight_layout()
            save_current_figure(f"metacell_focus_module_activity_network_{sanitize_label(timepoint)}")
            plt.show()
except ImportError:
    print("networkx is not installed; skipping focus network plot.")"""
    ),
    markdown(
        """## 10. MYC, MAX, and upstream activity modulators

Purpose: rank perturbations by their metacell VIPER activity effect on selected target regulators.

Expected output: a ranked table and a signed bar plot for focus-target modulators.

How to interpret: positive z-scores mean the target regulator's inferred activity is high in the source perturbation group; negative z-scores mean it is low. These rankings nominate candidate modulators for follow-up.
"""
    ),
    code(
        r"""def top_modulators_for_target(
    target_regulator: str,
    n: int = 20,
) -> pd.DataFrame:
    target_df = effect_table.loc[
        effect_table["target_regulator"].astype(str) == target_regulator
    ].copy()

    if target_df.empty:
        print(f"Target regulator {target_regulator!r} is not present in effect_table.")
        return pd.DataFrame()

    target_df = target_df.sort_values(
        [TIMEPOINT_COL, "abs_activity_zscore"],
        ascending=[True, False],
    )
    return target_df.groupby(TIMEPOINT_COL, observed=True).head(n).reset_index(drop=True)


target_modulator_tables = []
for target in ["MYC", "MAX", "CTNNB1", "TCF7L2", "E2F7", "MYBL2"]:
    if target in target_activity_z.columns:
        table = top_modulators_for_target(target, n=20)
        table.insert(0, "queried_target", target)
        target_modulator_tables.append(table)

if target_modulator_tables:
    target_modulators = pd.concat(target_modulator_tables, axis=0, ignore_index=True)
else:
    target_modulators = pd.DataFrame()

target_modulator_path = TABLE_DIR / "HT29_TReK_metacell_top_activity_modulators_for_focus_targets.tsv"
target_modulators.to_csv(target_modulator_path, sep="\t", index=False)

print("Saved:", target_modulator_path)
display(target_modulators.head(120))"""
    ),
    code(
        r"""if not target_modulators.empty:
    plot_targets = [
        target
        for target in ["MYC", "MAX", "CTNNB1", "TCF7L2", "E2F7", "MYBL2"]
        if target in target_modulators["queried_target"].unique()
    ]
    plot_data = target_modulators.loc[target_modulators["queried_target"].isin(plot_targets)].copy()
    plot_data = plot_data.loc[
        plot_data["source_perturbation"].isin(FOCUS_GENES)
        | (plot_data["abs_activity_zscore"] >= ACTIVITY_EDGE_Z_THRESHOLD)
    ]

    if not plot_data.empty:
        fig, ax = plt.subplots(figsize=(10, max(4, 0.25 * plot_data.shape[0])))
        plot_data["label"] = (
            plot_data[TIMEPOINT_COL].astype(str)
            + " | "
            + plot_data["source_perturbation"].astype(str)
            + " -> "
            + plot_data["queried_target"].astype(str)
        )
        plot_data = plot_data.sort_values("activity_zscore")

        colors = np.where(plot_data["activity_zscore"] >= 0, "#D62728", "#1F77B4")
        ax.barh(plot_data["label"], plot_data["activity_zscore"], color=colors)
        ax.axvline(0, color="black", linewidth=1)
        ax.set_xlabel("Activity z-score within timepoint")
        ax.set_ylabel("")
        ax.set_title("Metacell focus-target activity modulators")
        plt.tight_layout()
        save_current_figure("metacell_focus_target_activity_modulators")
        plt.show()"""
    ),
    markdown(
        """## 11. Timepoint sign flips and mode-inversion candidates

Purpose: screen for source-to-target activity effects that reverse sign between the early and late timepoints.

Expected output: a sign-flip table and a scatter plot comparing early and late metacell activity effects.

How to interpret: sign flips are candidate delayed feedback or mode-inversion events when both timepoints pass the activity threshold. They are exploratory and should be interpreted with source-target coverage and broader module behavior.
"""
    ),
    code(
        r"""available_timepoints = sorted(effect_table[TIMEPOINT_COL].dropna().astype(str).unique())
print("Available timepoints:", available_timepoints)

early_timepoint = EARLY_TIMEPOINT if EARLY_TIMEPOINT in available_timepoints else available_timepoints[0]
late_timepoint = LATE_TIMEPOINT if LATE_TIMEPOINT in available_timepoints else available_timepoints[-1]

if early_timepoint == late_timepoint:
    raise ValueError("Need at least two timepoints for sign-flip analysis.")

effect_wide = (
    effect_table
    .pivot_table(
        index=["source_perturbation", "target_regulator"],
        columns=TIMEPOINT_COL,
        values="activity_zscore",
        aggfunc="mean",
    )
)

sign_flip_table = effect_wide.dropna(subset=[early_timepoint, late_timepoint]).copy()
sign_flip_table["early_timepoint"] = early_timepoint
sign_flip_table["late_timepoint"] = late_timepoint
sign_flip_table["early_activity_zscore"] = sign_flip_table[early_timepoint]
sign_flip_table["late_activity_zscore"] = sign_flip_table[late_timepoint]
sign_flip_table["early_abs_activity_zscore"] = sign_flip_table["early_activity_zscore"].abs()
sign_flip_table["late_abs_activity_zscore"] = sign_flip_table["late_activity_zscore"].abs()
sign_flip_table["sign_flip"] = (
    np.sign(sign_flip_table["early_activity_zscore"])
    * np.sign(sign_flip_table["late_activity_zscore"])
    < 0
)
sign_flip_table["passes_threshold_both_timepoints"] = (
    (sign_flip_table["early_abs_activity_zscore"] >= ACTIVITY_EDGE_Z_THRESHOLD)
    & (sign_flip_table["late_abs_activity_zscore"] >= ACTIVITY_EDGE_Z_THRESHOLD)
)

sign_flip_table = (
    sign_flip_table
    .reset_index()
    .loc[lambda frame: frame["sign_flip"] & frame["passes_threshold_both_timepoints"]]
    .assign(
        minimum_abs_activity_zscore=lambda frame: frame[
            ["early_abs_activity_zscore", "late_abs_activity_zscore"]
        ].min(axis=1),
        is_self_edge=lambda frame: frame["source_perturbation"].astype(str) == frame["target_regulator"].astype(str),
    )
    .sort_values("minimum_abs_activity_zscore", ascending=False)
    .reset_index(drop=True)
)

sign_flip_path = TABLE_DIR / "HT29_TReK_metacell_timepoint_sign_flip_activity_edges.tsv"
sign_flip_table.to_csv(sign_flip_path, sep="\t", index=False)

print("Early timepoint:", early_timepoint)
print("Late timepoint:", late_timepoint)
print("Sign-flip edges passing threshold:", sign_flip_table.shape[0])
print("Saved:", sign_flip_path)
display(sign_flip_table.head(80))

focus_flips = sign_flip_table.loc[
    sign_flip_table["source_perturbation"].isin(FOCUS_GENES)
    | sign_flip_table["target_regulator"].isin(FOCUS_GENES)
].copy()
display(focus_flips.head(80))"""
    ),
    code(
        r"""scatter_df = (
    effect_wide
    .dropna(subset=[early_timepoint, late_timepoint])
    .reset_index()
    .rename(columns={early_timepoint: "early_activity_zscore", late_timepoint: "late_activity_zscore"})
)

scatter_df["is_focus_pair"] = (
    scatter_df["source_perturbation"].isin(FOCUS_GENES)
    | scatter_df["target_regulator"].isin(FOCUS_GENES)
)
scatter_df["is_sign_flip"] = (
    np.sign(scatter_df["early_activity_zscore"])
    * np.sign(scatter_df["late_activity_zscore"])
    < 0
)
scatter_df["abs_max"] = scatter_df[["early_activity_zscore", "late_activity_zscore"]].abs().max(axis=1)

plot_scatter = pd.concat(
    [
        scatter_df.loc[~scatter_df["is_focus_pair"]].sample(
            n=min(20_000, int((~scatter_df["is_focus_pair"]).sum())),
            random_state=RANDOM_SEED,
        ),
        scatter_df.loc[scatter_df["is_focus_pair"]],
    ],
    axis=0,
)

fig, ax = plt.subplots(figsize=(7, 7))
sns.scatterplot(
    data=plot_scatter,
    x="early_activity_zscore",
    y="late_activity_zscore",
    hue="is_focus_pair",
    style="is_sign_flip",
    alpha=0.45,
    s=25,
    ax=ax,
)
limit = float(np.nanmax(np.abs(plot_scatter[["early_activity_zscore", "late_activity_zscore"]].to_numpy())))
limit = max(3.0, min(limit, 10.0))
ax.axhline(0, color="black", linewidth=1)
ax.axvline(0, color="black", linewidth=1)
ax.plot([-limit, limit], [-limit, limit], color="#555555", linestyle="--", linewidth=1)
ax.set_xlim(-limit, limit)
ax.set_ylim(-limit, limit)
ax.set_xlabel(f"{early_timepoint} activity z-score")
ax.set_ylabel(f"{late_timepoint} activity z-score")
ax.set_title("Metacell perturbation-to-activity effects across timepoints")

label_df = (
    scatter_df
    .loc[scatter_df["is_focus_pair"] & scatter_df["is_sign_flip"]]
    .sort_values("abs_max", ascending=False)
    .head(20)
)
for _, row in label_df.iterrows():
    ax.text(
        row["early_activity_zscore"],
        row["late_activity_zscore"],
        f"{row['source_perturbation']}->{row['target_regulator']}",
        fontsize=8,
    )

plt.tight_layout()
save_current_figure("metacell_activity_effect_timepoint_sign_flip_scatter")
plt.show()"""
    ),
    markdown(
        """## 12. Signature-level support for selected self-activity effects

Purpose: replace notebook 06's cell-downsampling saturation analysis with a metacell-appropriate guide/signature support check.

Expected output: signature-level self-activity z-scores for selected targets, a summary table, and a strip plot.

How to interpret: each point is a guide/construct metacell signature. Negative values mean that the signature has lower self-activity than other same-timepoint signatures for the same regulator. This checks consistency across available signatures; it is not a cell-count saturation curve.
"""
    ),
    code(
        r"""support_candidates = pd.concat(
    [
        self_activity.loc[self_activity["regulator"].isin(SIGNATURE_SUPPORT_FOCUS_GENES)],
        self_activity.sort_values("self_activity_zscore").head(MAX_SUPPORT_TARGETS),
    ],
    ignore_index=True,
).drop_duplicates(subset=[TIMEPOINT_COL, "regulator"])

support_candidates = (
    support_candidates
    .sort_values([TIMEPOINT_COL, "self_activity_zscore"])
    .head(MAX_SUPPORT_TARGETS)
    .reset_index(drop=True)
)

activity_regulator_to_idx = {
    regulator: idx
    for idx, regulator in enumerate(adata_activity.var_names.astype(str))
}

support_records = []

for _, candidate in support_candidates.iterrows():
    timepoint = str(candidate[TIMEPOINT_COL])
    target = str(candidate["regulator"])

    if target not in activity_regulator_to_idx:
        continue

    regulator_idx = activity_regulator_to_idx[target]
    same_timepoint = signature_obs[TIMEPOINT_COL].astype(str) == timepoint
    target_mask = same_timepoint & (signature_obs[TARGET_COL].astype(str) == target)
    background_mask = same_timepoint & (signature_obs[TARGET_COL].astype(str) != target)

    target_positions = np.flatnonzero(target_mask.to_numpy())
    background_positions = np.flatnonzero(background_mask.to_numpy())

    if target_positions.shape[0] == 0 or background_positions.shape[0] < 2:
        continue

    background_values = activity_matrix[background_positions, regulator_idx]
    background_mean = float(np.mean(background_values))
    background_sd = float(np.std(background_values, ddof=1))

    if background_sd <= 0:
        continue

    for position in target_positions:
        signature_id = str(adata_activity.obs_names[position])
        value = float(activity_matrix[position, regulator_idx])
        support_records.append(
            {
                "signature_id": signature_id,
                TIMEPOINT_COL: timepoint,
                TARGET_COL: target,
                "regulator": target,
                PERTURBATION_UNIT_COL: str(signature_obs.iloc[position][PERTURBATION_UNIT_COL]),
                "signature_self_activity": value,
                "background_mean_self_activity": background_mean,
                "background_sd_self_activity": background_sd,
                "signature_self_activity_zscore": (value - background_mean) / background_sd,
            }
        )

signature_support = pd.DataFrame(support_records)

support_path = TABLE_DIR / "HT29_TReK_metacell_signature_self_activity_support.tsv"
signature_support.to_csv(support_path, sep="\t", index=False)

if signature_support.empty:
    support_summary = pd.DataFrame()
else:
    support_summary = (
        signature_support
        .groupby([TIMEPOINT_COL, TARGET_COL], observed=True)
        .agg(
            n_signatures=("signature_id", "size"),
            median_signature_self_activity_zscore=("signature_self_activity_zscore", "median"),
            q25_signature_self_activity_zscore=("signature_self_activity_zscore", lambda values: float(np.quantile(values, 0.25))),
            q75_signature_self_activity_zscore=("signature_self_activity_zscore", lambda values: float(np.quantile(values, 0.75))),
            fraction_signatures_below_zero=("signature_self_activity_zscore", lambda values: float((values < 0).mean())),
            fraction_signatures_below_threshold=(
                "signature_self_activity_zscore",
                lambda values: float((values <= SELF_ACTIVITY_Z_THRESHOLD).mean()),
            ),
        )
        .reset_index()
    )

support_summary_path = SUMMARY_DIR / "HT29_TReK_metacell_signature_self_activity_support_summary.tsv"
support_summary.to_csv(support_summary_path, sep="\t", index=False)

print("Saved:", support_path)
print("Saved:", support_summary_path)
display(support_candidates)
display(support_summary.head(50))"""
    ),
    code(
        r"""if signature_support.empty:
    print("No signature-level support records to plot.")
else:
    plot_support = signature_support.copy()
    plot_support["label"] = plot_support[TIMEPOINT_COL].astype(str) + " | " + plot_support[TARGET_COL].astype(str)
    label_order = (
        support_summary
        .assign(label=lambda frame: frame[TIMEPOINT_COL].astype(str) + " | " + frame[TARGET_COL].astype(str))
        .sort_values("median_signature_self_activity_zscore")
        ["label"]
        .tolist()
    )

    fig, ax = plt.subplots(figsize=(max(8, 0.5 * len(label_order)), 5))
    sns.stripplot(
        data=plot_support,
        x="label",
        y="signature_self_activity_zscore",
        order=label_order,
        hue=TIMEPOINT_COL,
        dodge=False,
        jitter=0.25,
        size=6,
        alpha=0.8,
        ax=ax,
    )
    ax.axhline(0, color="black", linewidth=1, linestyle="--")
    ax.axhline(SELF_ACTIVITY_Z_THRESHOLD, color="#1F77B4", linewidth=1, linestyle=":")
    ax.set_xlabel("")
    ax.set_ylabel("Signature self-activity z-score")
    ax.set_title("Guide/signature support for selected metacell self-activity effects")
    ax.tick_params(axis="x", rotation=45)
    plt.tight_layout()
    save_current_figure("metacell_signature_self_activity_support")
    plt.show()"""
    ),
    markdown(
        """## 13. Export a compact run manifest

Purpose: save the input paths, thresholds, object dimensions, and key result counts for provenance.

Expected output: a single run-manifest TSV.

How to interpret: use this file first when comparing reruns after changing paths, aggregation mode, or z-score thresholds.
"""
    ),
    code(
        r"""run_manifest = pd.Series(
    {
        "signature_h5ad_path": str(SIGNATURE_H5AD_PATH),
        "activity_h5ad_path": str(ACTIVITY_H5AD_PATH),
        "target_activity_path": str(TARGET_ACTIVITY_PATH),
        "target_activity_source": target_activity_source,
        "n_aligned_signatures": adata_signature.n_obs,
        "n_expression_features": adata_signature.n_vars,
        "n_activity_regulators": adata_activity.n_vars,
        "n_common_expression_activity_genes": len(common_expression_activity_genes),
        "n_target_expression_rows": target_expression.shape[0],
        "n_target_activity_rows": target_activity.shape[0],
        "n_self_inactivation_tests": self_activity.shape[0],
        "n_strong_self_inactivated": int(self_activity["strong_self_inactivation"].sum()),
        "n_expression_identity_targets": expression_identity.shape[0],
        "n_expression_identity_targets_strong_reduced": int(expression_identity["strong_expression_reduction"].sum()),
        "n_gene_expression_viper_identity_pairs": identity_diagonal.shape[0],
        "n_gene_expression_viper_identity_pairs_both_reduced": int(identity_diagonal["both_reduced"].sum()),
        "n_activity_edges": edge_table.shape[0],
        "activity_edge_z_threshold": ACTIVITY_EDGE_Z_THRESHOLD,
        "n_timepoint_sign_flips": sign_flip_table.shape[0],
        "n_signature_support_rows": signature_support.shape[0],
        "target_aggregation_method": TARGET_AGGREGATION_METHOD,
        "target_activity_matrix_mode": TARGET_ACTIVITY_MATRIX_MODE,
        "min_signatures_per_target": MIN_SIGNATURES_PER_TARGET,
        "self_activity_z_threshold": SELF_ACTIVITY_Z_THRESHOLD,
        "expression_effect_z_threshold": EXPRESSION_EFFECT_Z_THRESHOLD,
    },
    name="value",
)

manifest_path = SUMMARY_DIR / "HT29_TReK_notebook06b_run_manifest.tsv"
run_manifest.to_frame().to_csv(manifest_path, sep="\t")

print("Saved:", manifest_path)
display(run_manifest.to_frame())"""
    ),
    markdown(
        """## 14. Session info

Purpose: record package versions for reproducibility.

Expected output: a `session_info` report when the package is installed.

How to interpret: compare this section when reruns differ unexpectedly before assuming a biological difference.
"""
    ),
    code(
        r"""try:
    import session_info

    session_info.show()
except ImportError:
    print("session_info is not installed.")"""
    ),
]


notebook = {
    "cells": cells,
    "metadata": {
        "kernelspec": {
            "display_name": "Python (ht29_trek)",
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
            "version": "3.11",
        },
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}


def main() -> None:
    NOTEBOOK_PATH.parent.mkdir(parents=True, exist_ok=True)
    NOTEBOOK_PATH.write_text(json.dumps(notebook, indent=1) + "\n")
    print(f"Wrote {NOTEBOOK_PATH}")


if __name__ == "__main__":
    main()
