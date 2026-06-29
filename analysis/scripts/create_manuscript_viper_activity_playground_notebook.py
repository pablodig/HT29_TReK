#!/usr/bin/env python3
"""Create the HT29 TReK manuscript-inspired VIPER activity notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path("analysis/notebooks/06_ht29_trek_manuscript_viper_activity_playground.ipynb")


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
        """# HT29 TReK manuscript-inspired VIPER activity playground

This notebook follows `05_ht29_trek_viper_activity_inference.ipynb` and starts from the single-cell protein activity objects generated there.

The attached bioRxiv manuscript, Tan/Worley et al. 2021 (`10.1101/2021.06.28.449297`), uses the HT-29 TReK perturbation dataset to validate causal gene regulatory networks, infer protein activity after transcriptional-regulator silencing, build activity-regulating network edges, inspect Wnt/TGF/MYC and E2F examples, and run saturation-style checks.

This notebook recreates lightweight, notebook-5-native versions of those analyses and extends them with exploratory summaries:

1. Load the notebook-5 VIPER activity AnnData and perturbation-level mean activity table.
2. Quantify self-inactivation: does silencing a regulator lower its own inferred VIPER activity?
3. Check expression-only silencing identity matrices for the strongest and weakest targeted transcript knockdowns.
4. Compare targeted transcript silencing with matched VIPER activity inactivation along the gene identity diagonal.
5. Summarize manuscript-style activity-regulating edges from perturbation-level activity profiles.
6. Revisit Wnt/TGF/MYC, MAX/MYC, and E2F7 examples in protein-activity space.
7. Identify timepoint sign flips as candidate feedback or mode-inversion events.
8. Run a small saturation analysis to see how stable selected activity effects are as cells are downsampled.

These analyses are intentionally exploratory. When same-timepoint control cells are present, this notebook uses them as the background. When controls are absent or below the minimum cell threshold, it falls back to same-timepoint, all-other perturbations.

Notebook-5 activity matrices remain large and are read from the cluster data directory. Notebook-6 summaries, tables, plot-data extracts, and figures are written into the project repository under `analysis/results/06_manuscript_viper_activity_playground/` so they are easy to sync and review with the rest of the analysis outputs.
"""
    ),
    markdown(
        """## 1. Setup

This section loads the scientific Python stack and the small helper functions shared with notebook 5. The most important check is that `REPO_ROOT` resolves to the project checkout, because all notebook-6 report outputs are written relative to that project root.

What happens here:

- Import AnnData, Scanpy, pandas, numpy, scipy statistics, statsmodels FDR correction, seaborn, and matplotlib.
- Configure plotting defaults so all saved figures have consistent resolution and styling.
- Find the repository root from the current working directory, then add `analysis/scripts/` to `sys.path`.
- Import small helpers from `viper_activity_utils.py` for column checks, safe labels, and figure saving.

How to interpret this section:

- If `Repo root` prints `/groups/ac2248_gp/pd2853/projects/HT29_TReK`, the notebook is running from the expected cluster project checkout.
- If the helper import fails, the notebook is probably being run outside the repo or from an environment that cannot see `analysis/scripts/`.
"""
    ),
    code(
        r"""from pathlib import Path
import sys
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

import matplotlib.pyplot as plt
from IPython.display import display

warnings.filterwarnings("default")

sc.settings.verbosity = 2
sc.settings.set_figure_params(
    dpi=100,
    facecolor="white",
    frameon=False,
)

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

Inputs are read from notebook 5 in the dataset data tree, while all notebook-6 reports are saved in the project tree. Adjust the thresholds here before rerunning if you want a stricter or looser exploratory screen: lower `MIN_CELLS_PER_PERTURBATION` recovers more manuscript-focus perturbations but increases noise, and lower `ACTIVITY_EDGE_Z_THRESHOLD` produces denser activity-edge tables.

Main inputs:

- `ACTIVITY_H5AD_PATH`: the single-cell VIPER protein activity AnnData produced by notebook 5.
- `EXPRESSION_H5AD_PATH`: the notebook-1 gene-expression AnnData used to measure whether each targeted transcript is actually reduced.
- `GROUP_MEAN_ACTIVITY_PATH`: the compact timepoint-by-perturbation mean activity matrix from notebook 5.
- `GROUP_SIZE_PATH`: the cell counts for each group-mean row.

Main outputs:

- `SUMMARY_DIR`: compact run summaries, counts, manifests, and interpretation-support tables.
- `TABLE_DIR`: larger downstream result tables such as self-inactivation tests, exploratory activity edges, focus modulators, sign flips, and saturation results.
- `PLOT_DATA_DIR`: intermediate plot-ready matrices, especially the timepoint-standardized group-mean activity matrix.
- `FIGURE_OUTDIR`: PNG/PDF figures.

Important settings:

- `BASELINE_MODE` controls whether self-inactivation uses control cells when present or falls back to all other same-timepoint perturbations.
- `MIN_CELLS_PER_PERTURBATION` controls the minimum single-cell group size for self-inactivation tests.
- `GENE_EXPRESSION_IDENTITY_TOP_N` controls how many strongest and weakest expression knockdowns per timepoint are plotted in the expression-only identity matrices.
- `GENE_ACTIVITY_IDENTITY_MIN_CELLS` controls the minimum group size for the paired gene-expression versus VIPER-activity identity analysis.
- `ACTIVITY_EDGE_Z_THRESHOLD` controls how extreme a perturbation-to-activity z-score must be before it is called an exploratory edge.
- `FOCUS_GENES` controls which Wnt/TGF/MYC and E2F regulators are highlighted in the manuscript-inspired sections.
"""
    ),
    code(
        r"""PROJECT_ROOT = Path("/groups/ac2248_gp/pd2853/projects/HT29_TReK")
DATASET_NAME = "HT29_TReK_AJ065G_salvaged"
DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data") / DATASET_NAME

NOTEBOOK01_OUTDIR = DATA_ROOT / "analysis" / "initial_matrix_exploration"
NOTEBOOK05_OUTDIR = DATA_ROOT / "analysis" / "05_single_cell_viper_activity_inference"
NOTEBOOK05_SUMMARY_DIR = NOTEBOOK05_OUTDIR / "summary"
NOTEBOOK05_TABLE_DIR = NOTEBOOK05_OUTDIR / "tables"
NOTEBOOK05_MATRIX_DIR = NOTEBOOK05_OUTDIR / "matrices"

EXPRESSION_H5AD_PATH = NOTEBOOK01_OUTDIR / "HT29_TReK_qc_gene_level_perturbation_cells.h5ad"
ACTIVITY_H5AD_PATH = NOTEBOOK05_MATRIX_DIR / "HT29_TReK_single_cell_viper_activity.h5ad"
GROUP_MEAN_ACTIVITY_PATH = NOTEBOOK05_MATRIX_DIR / "HT29_TReK_group_mean_viper_activity_by_timepoint_target.tsv.gz"
GROUP_SIZE_PATH = NOTEBOOK05_SUMMARY_DIR / "HT29_TReK_group_mean_viper_activity_group_sizes.tsv"

OUT_DIR = PROJECT_ROOT / "analysis" / "results" / "06_manuscript_viper_activity_playground"
SUMMARY_DIR = OUT_DIR / "summary"
TABLE_DIR = OUT_DIR / "tables"
PLOT_DATA_DIR = OUT_DIR / "plot_data"
FIGURE_OUTDIR = OUT_DIR

for directory in [
    OUT_DIR,
    SUMMARY_DIR,
    TABLE_DIR,
    PLOT_DATA_DIR,
    FIGURE_OUTDIR,
]:
    directory.mkdir(parents=True, exist_ok=True)


def save_current_figure(stem: str, dpi: int = 300) -> None:
    for suffix in ["png", "pdf"]:
        outfile = FIGURE_OUTDIR / f"{stem}.{suffix}"
        save_figure_path(outfile, dpi=dpi)


TIMEPOINT_COL = "timepoint"
PERTURBATION_COL = "legacy_silenced_gene"
ASSIGNMENT_CLASS_COL = "perturbation_assignment_class"

EXCLUDE_PERTURBATION_LABELS = {
    "NA",
    "UNASSIGNED",
    "LEGACY_MISSING",
    "MULTIPLE_GUIDES",
    "MULTI_GUIDE_MULTI_GENE",
    "nan",
    "None",
}

CONTROL_LABEL_CANDIDATES = {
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

BASELINE_MODE = "controls_if_present_else_all_other"
MIN_CELLS_PER_PERTURBATION = 30
MAX_BASELINE_CELLS_FOR_TEST = 5_000
SELF_INACTIVATION_FDR = 0.05
GENE_EXPRESSION_IDENTITY_MIN_CELLS = 30
GENE_EXPRESSION_IDENTITY_TOP_N = 100
GENE_EXPRESSION_IDENTITY_FDR = 0.05
GENE_ACTIVITY_IDENTITY_MIN_CELLS = 30
GENE_ACTIVITY_IDENTITY_TOP_N = 50
EXPRESSION_NORMALIZE_TARGET_SUM = 10_000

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

SATURATION_CELL_STEPS = [5, 10, 15, 20, 30, 40, 60, 80, 100]
SATURATION_REPLICATES = 20
MAX_SATURATION_PERTURBATIONS = 8
SATURATION_FOCUS_GENES = ["MYC", "MAX", "E2F7", "CTNNB1", "TCF7L2", "MYBL2"]

path_check = pd.DataFrame(
    [
        {"label": "EXPRESSION_H5AD_PATH", "path": EXPRESSION_H5AD_PATH, "exists": EXPRESSION_H5AD_PATH.is_file()},
        {"label": "ACTIVITY_H5AD_PATH", "path": ACTIVITY_H5AD_PATH, "exists": ACTIVITY_H5AD_PATH.is_file()},
        {
            "label": "GROUP_MEAN_ACTIVITY_PATH",
            "path": GROUP_MEAN_ACTIVITY_PATH,
            "exists": GROUP_MEAN_ACTIVITY_PATH.is_file(),
        },
        {"label": "GROUP_SIZE_PATH", "path": GROUP_SIZE_PATH, "exists": GROUP_SIZE_PATH.is_file()},
        {"label": "OUT_DIR", "path": OUT_DIR, "exists": OUT_DIR.exists()},
        {"label": "FIGURE_OUTDIR", "path": FIGURE_OUTDIR, "exists": FIGURE_OUTDIR.exists()},
    ]
)

display(path_check)

print("Notebook 5 output directory:", NOTEBOOK05_OUTDIR)
print("Notebook 6 output directory:", OUT_DIR)
print("Notebook 6 figure directory:", FIGURE_OUTDIR)"""
    ),
    markdown(
        """## 3. Manuscript analysis map

The manuscript analyses that are most directly accessible from notebook 5 outputs are:

- Figure 2B-D: VIPER-inferred activity decrease after silencing the same TR, plus associations with effect strength or coverage.
- Figure 3C-E: Wnt/TGF/MYC module behavior in expression and protein activity space.
- Figure 4 and Figure S8-S9: dosage and feedback examples, especially MYC, CTNNB1, MYBL2, and E2F7.
- Figure S6: saturation of VIPER-measured activity as more cells are sampled.

The full paper also reconstructs integrated GRN/TRN/ARN networks from GLM and ARACNe components. This notebook focuses on the downstream protein-activity layer available from notebook 5.

Use this table as an orientation guide: it links each notebook section to the closest manuscript figure family and records which notebook-5 artifact is being reused. It is not a claim that each panel is reproduced exactly; rather, it documents the nearest analysis analogue available from the current VIPER objects.

How to use this map:

- Treat it as the notebook's table of contents for biological intent.
- `Figure 2B-D` corresponds to self-inactivation and activity-validation logic.
- `Figure 3C-E` corresponds to module-level activity behavior and simplified activity-edge views.
- `Figure 4, S8, S9` corresponds to feedback, delayed response, or mode-inversion hypotheses.
- `Figure S6` corresponds to sampling-depth stability of protein activity effects.

The saved map is useful when comparing reruns because it records what each notebook-6 section was designed to approximate.
"""
    ),
    code(
        r"""manuscript_map = pd.DataFrame(
    [
        {
            "manuscript_anchor": "Figure 2B-D",
            "question": "Do silenced TRs show reduced inferred activity?",
            "notebook_6_analysis": "Self-inactivation tests from single-cell VIPER activity.",
            "notebook_5_inputs": "HT29_TReK_single_cell_viper_activity.h5ad",
        },
        {
            "manuscript_anchor": "Figure 2B-D extension",
            "question": "Are targeted transcripts actually reduced in the expression matrix?",
            "notebook_6_analysis": "Expression-only gene silencing identity diagonal and top/bottom identity matrices.",
            "notebook_5_inputs": "notebook-1 gene-expression AnnData",
        },
        {
            "manuscript_anchor": "Figure 2B-D extension",
            "question": "Does observed transcript silencing track matched VIPER activity inactivation?",
            "notebook_6_analysis": "Gene silencing versus VIPER activity identity-diagonal analysis.",
            "notebook_5_inputs": "HT29_TReK_single_cell_viper_activity.h5ad plus notebook-1 gene-expression AnnData",
        },
        {
            "manuscript_anchor": "Figure 3C-E",
            "question": "Which perturbations alter activity of Wnt/TGF/MYC regulators?",
            "notebook_6_analysis": "Module heatmaps and focus network from perturbation mean activity.",
            "notebook_5_inputs": "group mean activity by timepoint and target",
        },
        {
            "manuscript_anchor": "Figure 4, S8, S9",
            "question": "Which regulators show feedback-like or timepoint-inverted effects?",
            "notebook_6_analysis": "Timepoint sign-flip screen and focused E2F7/MYC summaries.",
            "notebook_5_inputs": "group mean activity by timepoint and target",
        },
        {
            "manuscript_anchor": "Figure S6",
            "question": "How stable are selected activity effects as cell counts vary?",
            "notebook_6_analysis": "Downsampled self-activity saturation curves.",
            "notebook_5_inputs": "single-cell VIPER activity AnnData",
        },
    ]
)

display(manuscript_map)

manuscript_map_path = SUMMARY_DIR / "HT29_TReK_notebook06_manuscript_analysis_map.tsv"
manuscript_map.to_csv(manuscript_map_path, sep="\t", index=False)
print("Saved:", manuscript_map_path)"""
    ),
    markdown(
        """## 4. Load notebook 5 VIPER activity object

This section loads the single-cell VIPER activity AnnData and checks that the expected perturbation metadata are present. The cell-count table is a first QC readout: groups with very low coverage are less stable, while unusually large special groups such as controls or multi-guide cells should be interpreted according to the filtering choices used upstream.

Analysis performed:

1. Load the notebook-5 VIPER activity AnnData from `ACTIVITY_H5AD_PATH`.
2. Confirm that the activity object contains `timepoint` and `legacy_silenced_gene`.
3. Print a metadata-presence checklist for useful columns such as barcode, assignment status, guide assignment, QC metrics, and perturbation class.
4. Count cells per `timepoint` x `legacy_silenced_gene`.
5. Count cells by perturbation assignment class when that metadata exists.
6. Convert the activity matrix to a numeric in-memory array and check that all values are finite.

How to interpret the outputs:

- The AnnData shape tells you how many cells and VIPER regulators are available for all downstream analyses.
- The cell-count table tells you which perturbations are well-covered enough for reliable group-level summaries.
- Large control or multi-guide groups are expected, but they should not be interpreted as ordinary gene perturbations.
- A finite-value fraction below 1.0 would indicate a corrupted or numerically unstable activity matrix and should stop downstream analysis.
"""
    ),
    code(
        r"""if not ACTIVITY_H5AD_PATH.is_file():
    raise FileNotFoundError(
        f"VIPER activity AnnData not found:\n{ACTIVITY_H5AD_PATH}\n\n"
        "Run notebook 05 first with SAVE_ACTIVITY_H5AD=True, or update ACTIVITY_H5AD_PATH."
    )

adata_pa = ad.read_h5ad(ACTIVITY_H5AD_PATH)
adata_pa.var_names_make_unique()

required_obs = [TIMEPOINT_COL, PERTURBATION_COL]
require_columns(adata_pa.obs, required_obs, "adata_pa.obs")

adata_pa.obs[TIMEPOINT_COL] = adata_pa.obs[TIMEPOINT_COL].astype(str)
adata_pa.obs[PERTURBATION_COL] = adata_pa.obs[PERTURBATION_COL].astype(str)

print("Loaded VIPER protein activity AnnData:")
print(adata_pa)

obs_presence = pd.Series(
    {
        column: column in adata_pa.obs.columns
        for column in [
            "dataset",
            "timepoint",
            "cellranger_id",
            "barcode",
            "legacy_assignment_status",
            "legacy_assigned_feature_name",
            "legacy_silenced_gene",
            "perturbation_assignment_class",
            "total_counts",
            "n_genes_by_counts",
            "pct_counts_mt",
        ]
    },
    name="present",
)

display(obs_presence.to_frame())

cell_counts = (
    adata_pa.obs
    .groupby([TIMEPOINT_COL, PERTURBATION_COL], observed=True)
    .size()
    .rename("n_cells")
    .reset_index()
    .sort_values([TIMEPOINT_COL, "n_cells"], ascending=[True, False])
)

cell_counts_path = SUMMARY_DIR / "HT29_TReK_notebook06_activity_cell_counts.tsv"
cell_counts.to_csv(cell_counts_path, sep="\t", index=False)

print("Saved:", cell_counts_path)
display(cell_counts.head(40))

if ASSIGNMENT_CLASS_COL in adata_pa.obs.columns:
    assignment_counts = (
        adata_pa.obs
        .groupby([TIMEPOINT_COL, ASSIGNMENT_CLASS_COL], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values([TIMEPOINT_COL, "n_cells"], ascending=[True, False])
    )
    display(assignment_counts)"""
    ),
    code(
        r"""def activity_matrix_as_array(adata_activity: ad.AnnData) -> np.ndarray:
    X = adata_activity.X
    if sparse.issparse(X):
        X = X.toarray()
    X = np.asarray(X)
    if not np.issubdtype(X.dtype, np.floating):
        X = X.astype(float)
    return X


activity_matrix = activity_matrix_as_array(adata_pa)
if activity_matrix.dtype == np.float64:
    activity_matrix = activity_matrix.astype(np.float32, copy=False)

regulator_to_idx = {
    regulator: idx
    for idx, regulator in enumerate(adata_pa.var_names.astype(str))
}

print("Activity matrix shape:", activity_matrix.shape)
print("Activity matrix dtype:", activity_matrix.dtype)
print("Regulators available:", len(regulator_to_idx))

finite_fraction = float(np.isfinite(activity_matrix).mean())
print("Finite value fraction:", finite_fraction)

if finite_fraction < 1.0:
    raise ValueError("Activity matrix contains non-finite values. Inspect notebook 05 outputs before continuing.")"""
    ),
    markdown(
        """## 5. Self-inactivation after silencing

The manuscript uses VIPER to ask whether a network can detect inactivation of a TR in cells where that same TR was silenced. Here we run a notebook-5-native version of that idea.

If non-targeting controls are present, they are used as the background. Otherwise the background is all other perturbations from the same timepoint.

Interpretation: negative self-activity z-scores mean the silenced regulator has lower inferred activity than the selected background. The FDR-adjusted one-sided p-value is the main evidence column. A strong manuscript-like validation signal would show many regulators with negative z-scores and significant adjusted p-values; a flat distribution around zero suggests either weak knockdown/activity coupling, an unsuitable background, insufficient coverage, or that the current interactome/activity object is not capturing self-inactivation well.

Analysis performed:

1. For each perturbation group, keep only groups whose silenced gene is also present as a VIPER regulator.
2. Require at least `MIN_CELLS_PER_PERTURBATION` cells.
3. Extract the VIPER activity values for the silenced regulator itself.
4. Build a same-timepoint background, preferring control cells when available under `BASELINE_MODE`.
5. Compare the perturbation cells to the background with a one-sided Mann-Whitney U test asking whether self-activity is lower.
6. Adjust p-values within each timepoint using Benjamini-Hochberg FDR.
7. Save the full per-regulator test table and a compact timepoint summary.

Plots in this section:

- `self_inactivation_fraction_by_timepoint`: fraction of tested regulators whose self-activity is significantly lower after silencing.
- `self_activity_zscore_by_coverage`: each point is one tested regulator; x-axis is cell coverage and y-axis is self-activity z-score versus background.

How to read the plots:

- Points below zero suggest lower activity after silencing; points above zero suggest higher activity.
- Larger points have smaller adjusted p-values.
- A strong validation result should show many labeled or large points below zero and a nonzero fraction in the bar plot.
- If the bar plot is zero and points cluster near zero, the self-inactivation validation is not supported under the current baseline and thresholds.
"""
    ),
    code(
        r"""def sample_background(values: np.ndarray, max_cells: int | None) -> np.ndarray:
    values = np.asarray(values)
    if max_cells is None or values.shape[0] <= max_cells:
        return values
    selected = rng.choice(values.shape[0], size=max_cells, replace=False)
    return values[selected]


def choose_baseline_mask(
    obs: pd.DataFrame,
    timepoint: str,
    perturbation: str,
    min_cells: int,
) -> tuple[pd.Series, str]:
    same_timepoint = obs[TIMEPOINT_COL].astype(str) == str(timepoint)
    control_labels = {label.upper() for label in CONTROL_LABEL_CANDIDATES}
    controls = same_timepoint & obs[PERTURBATION_COL].astype(str).str.upper().isin(control_labels)

    if BASELINE_MODE == "controls_if_present_else_all_other" and int(controls.sum()) >= min_cells:
        return controls, "controls"

    all_other = same_timepoint & (obs[PERTURBATION_COL].astype(str) != str(perturbation))
    return all_other, "same_timepoint_all_other"


obs = adata_pa.obs[[TIMEPOINT_COL, PERTURBATION_COL]].copy()
obs[TIMEPOINT_COL] = obs[TIMEPOINT_COL].astype(str)
obs[PERTURBATION_COL] = obs[PERTURBATION_COL].astype(str)

valid_perturbation_mask = ~obs[PERTURBATION_COL].isin(EXCLUDE_PERTURBATION_LABELS)
valid_perturbation_positions = np.flatnonzero(valid_perturbation_mask.to_numpy())

self_records = []

for (timepoint, perturbation), local_group_index in obs.loc[valid_perturbation_mask].groupby(
    [TIMEPOINT_COL, PERTURBATION_COL],
    observed=True,
).indices.items():
    perturbation = str(perturbation)
    timepoint = str(timepoint)
    group_index = valid_perturbation_positions[np.asarray(local_group_index)]

    if perturbation not in regulator_to_idx:
        continue
    if len(group_index) < MIN_CELLS_PER_PERTURBATION:
        continue

    regulator_idx = regulator_to_idx[perturbation]
    group_values = activity_matrix[group_index, regulator_idx]

    baseline_mask, baseline_label = choose_baseline_mask(
        obs=obs,
        timepoint=timepoint,
        perturbation=perturbation,
        min_cells=MIN_CELLS_PER_PERTURBATION,
    )
    baseline_index = np.flatnonzero(baseline_mask.to_numpy())

    if baseline_index.shape[0] < MIN_CELLS_PER_PERTURBATION:
        continue

    baseline_values_full = activity_matrix[baseline_index, regulator_idx]
    baseline_values = sample_background(
        baseline_values_full,
        max_cells=MAX_BASELINE_CELLS_FOR_TEST,
    )

    baseline_mean = float(np.mean(baseline_values_full))
    baseline_sd = float(np.std(baseline_values_full, ddof=1))
    mean_activity = float(np.mean(group_values))
    median_activity = float(np.median(group_values))
    delta = mean_activity - baseline_mean
    zscore = delta / baseline_sd if baseline_sd > 0 else np.nan

    try:
        p_less = stats.mannwhitneyu(
            group_values,
            baseline_values,
            alternative="less",
        ).pvalue
        p_two_sided = stats.mannwhitneyu(
            group_values,
            baseline_values,
            alternative="two-sided",
        ).pvalue
    except ValueError:
        p_less = np.nan
        p_two_sided = np.nan

    self_records.append(
        {
            TIMEPOINT_COL: timepoint,
            PERTURBATION_COL: perturbation,
            "regulator": perturbation,
            "n_cells": len(group_index),
            "n_baseline_cells": int(baseline_index.shape[0]),
            "baseline": baseline_label,
            "mean_self_activity": mean_activity,
            "median_self_activity": median_activity,
            "baseline_mean_self_activity": baseline_mean,
            "baseline_sd_self_activity": baseline_sd,
            "delta_self_activity": delta,
            "self_activity_zscore": zscore,
            "p_inactivation": p_less,
            "p_two_sided": p_two_sided,
        }
    )

self_activity = pd.DataFrame(self_records)

if self_activity.empty:
    raise ValueError(
        "No perturbation groups could be matched to VIPER regulators with enough cells. "
        "Consider lowering MIN_CELLS_PER_PERTURBATION or checking perturbation labels."
    )

self_activity["p_inactivation_adj"] = np.nan
self_activity["p_two_sided_adj"] = np.nan

for _, row_index in self_activity.groupby(TIMEPOINT_COL, observed=True).groups.items():
    pvals = self_activity.loc[row_index, "p_inactivation"].fillna(1.0)
    self_activity.loc[row_index, "p_inactivation_adj"] = multipletests(
        pvals,
        method="fdr_bh",
    )[1]

    pvals_two = self_activity.loc[row_index, "p_two_sided"].fillna(1.0)
    self_activity.loc[row_index, "p_two_sided_adj"] = multipletests(
        pvals_two,
        method="fdr_bh",
    )[1]

self_activity["significant_self_inactivation"] = (
    (self_activity["self_activity_zscore"] < 0)
    & (self_activity["p_inactivation_adj"] <= SELF_INACTIVATION_FDR)
)

self_activity = self_activity.sort_values(
    [TIMEPOINT_COL, "self_activity_zscore", "p_inactivation_adj"],
    ascending=[True, True, True],
).reset_index(drop=True)

self_activity_path = TABLE_DIR / "HT29_TReK_self_inactivation_viper_activity.tsv"
self_activity.to_csv(self_activity_path, sep="\t", index=False)

print("Saved:", self_activity_path)
display(self_activity.head(30))"""
    ),
    code(
        r"""self_summary = (
    self_activity
    .groupby(TIMEPOINT_COL, observed=True)
    .agg(
        n_regulators_tested=("regulator", "nunique"),
        n_significant_self_inactivated=("significant_self_inactivation", "sum"),
        median_self_activity_zscore=("self_activity_zscore", "median"),
    )
    .reset_index()
)

self_summary["fraction_significant_self_inactivated"] = (
    self_summary["n_significant_self_inactivated"]
    / self_summary["n_regulators_tested"]
)

self_summary_path = SUMMARY_DIR / "HT29_TReK_self_inactivation_summary.tsv"
self_summary.to_csv(self_summary_path, sep="\t", index=False)

print("Saved:", self_summary_path)
display(self_summary)

fig, ax = plt.subplots(figsize=(6, 4))
sns.barplot(
    data=self_summary,
    x=TIMEPOINT_COL,
    y="fraction_significant_self_inactivated",
    color="#4C78A8",
    ax=ax,
)
ax.set_xlabel("Timepoint")
ax.set_ylabel("Fraction self-inactivated")
ax.set_ylim(0, max(0.05, min(1.0, self_summary["fraction_significant_self_inactivated"].max() * 1.25)))
ax.set_title("VIPER self-inactivation after TR silencing")

for patch, (_, row) in zip(ax.patches, self_summary.iterrows(), strict=False):
    ax.text(
        patch.get_x() + patch.get_width() / 2,
        patch.get_height(),
        f"{int(row['n_significant_self_inactivated'])}/{int(row['n_regulators_tested'])}",
        ha="center",
        va="bottom",
        fontsize=10,
    )

plt.tight_layout()
save_current_figure("self_inactivation_fraction_by_timepoint")
plt.show()"""
    ),
    code(
        r"""fig, ax = plt.subplots(figsize=(8, 5))
plot_df = self_activity.copy()
plot_df["neg_log10_fdr"] = -np.log10(plot_df["p_inactivation_adj"].clip(lower=1e-300))

sns.scatterplot(
    data=plot_df,
    x="n_cells",
    y="self_activity_zscore",
    hue=TIMEPOINT_COL,
    size="neg_log10_fdr",
    sizes=(25, 180),
    alpha=0.8,
    ax=ax,
)

ax.axhline(0, color="black", linewidth=1, linestyle="--")
ax.set_xscale("log")
ax.set_xlabel("Cells in perturbation group")
ax.set_ylabel("Self-activity z-score vs background")
ax.set_title("Self-inactivation strength and perturbation coverage")

label_df = (
    self_activity
    .sort_values("self_activity_zscore")
    .groupby(TIMEPOINT_COL, observed=True)
    .head(8)
)

for _, row in label_df.iterrows():
    ax.text(
        row["n_cells"],
        row["self_activity_zscore"],
        row["regulator"],
        fontsize=8,
        ha="left",
        va="center",
    )

plt.tight_layout()
save_current_figure("self_activity_zscore_by_coverage")
plt.show()"""
    ),
    markdown(
        """## 6. Gene expression and VIPER activity identity matrices

The self-inactivation section asks whether the inferred VIPER activity of the targeted regulator is lower after that regulator is silenced. This section adds two identity-matrix checks.

First, it checks gene expression alone: for each perturbation gene found in the expression matrix, it measures whether the targeted transcript itself is reduced. This is the direct knockdown QC. The full diagonal table is saved for all testable genes, and the plotted expression matrices focus on the top `GENE_EXPRESSION_IDENTITY_TOP_N` strongest and bottom `GENE_EXPRESSION_IDENTITY_TOP_N` weakest knockdowns per timepoint so the figure remains readable.

Second, it runs the paired transcript-versus-VIPER check: for each perturbation gene that is also present as a VIPER regulator, it measures both targeted gene expression and matched VIPER activity in the same single cells.

The two measurements are on different scales, so both are normalized in the same way before comparison. Within each timepoint, the perturbation group is compared to the selected background from `choose_baseline_mask`: controls when enough same-timepoint controls exist, otherwise all other same-timepoint perturbations. The expression effect and the VIPER activity effect are each converted to a baseline-relative z-score:

`z = (mean perturbation value - mean baseline value) / baseline standard deviation`

The signs are then flipped for easier interpretation:

- `expression_silencing_zscore` is positive when the targeted transcript is lower in the silenced group.
- `viper_activity_inactivation_zscore` is positive when the matched VIPER activity is lower in the silenced group.

For expression-only matrices, rows are silenced genes and columns are measured genes. Values are sign-flipped expression z-scores, so positive values mean the measured gene is lower after the row perturbation. The diagonal is the direct targeted transcript knockdown check. For the paired VIPER table, the retained diagonal entry is where the silenced gene and the measured VIPER regulator are identical.

Analysis performed:

1. Load the notebook-1 gene-expression AnnData and align it to the notebook-5 VIPER activity cells.
2. Normalize expression with per-cell library-size scaling to `EXPRESSION_NORMALIZE_TARGET_SUM` followed by `log1p`.
3. Build an expression-only diagonal table for every testable silenced gene found in the expression matrix.
4. Select the top and bottom knockdowns per timepoint and build expression-response identity matrices across those selected genes.
5. For each perturbation whose silenced gene exists in both the expression matrix and the VIPER regulator set, extract the targeted transcript and the matched VIPER activity.
6. Convert the expression and VIPER effects to same-timepoint, baseline-relative z-scores.
7. Flip both signs so that positive values mean stronger transcript silencing and stronger VIPER activity inactivation.
8. Save the expression-only outputs, the paired VIPER diagonal table, a correlation summary, and sparse diagonal identity matrices for expression and VIPER activity.

How to interpret the outputs:

- In the expression-only identity matrix, a strong positive diagonal means the targeted transcript is reduced as expected.
- A weak, zero, or negative diagonal means the target transcript is not clearly knocked down under the current baseline.
- Off-diagonal values show broader expression consequences among the selected genes; they are useful context but are not direct knockdown validation.
- Upper-right points in the scatter are the cleanest identity signal: the transcript is reduced and the inferred protein activity is also reduced.
- Lower-right points suggest successful transcript knockdown without matched VIPER activity inactivation.
- Upper-left points suggest apparent VIPER activity inactivation without strong observed transcript silencing; these may reflect indirect regulation, timing, noisy transcript measurement, or guide/assignment issues.
- Points near zero on either axis are weak or ambiguous under the selected baseline.
- A positive Spearman correlation means stronger transcript silencing tends to coincide with stronger matched VIPER activity inactivation across the diagonal pairs.
"""
    ),
    code(
        r"""if not EXPRESSION_H5AD_PATH.is_file():
    raise FileNotFoundError(
        f"Gene-expression AnnData not found:\n{EXPRESSION_H5AD_PATH}\n\n"
        "Run notebook 01 first, or update EXPRESSION_H5AD_PATH."
    )

adata_expr = ad.read_h5ad(EXPRESSION_H5AD_PATH)
adata_expr.var_names_make_unique()

adata_expr.obs_names = adata_expr.obs_names.astype(str)
adata_pa.obs_names = adata_pa.obs_names.astype(str)

activity_cell_index = pd.Index(adata_pa.obs_names.astype(str))
expression_cell_index = pd.Index(adata_expr.obs_names.astype(str))
common_cells = activity_cell_index[activity_cell_index.isin(expression_cell_index)]

if common_cells.empty:
    raise ValueError("No overlapping cells were found between expression and VIPER activity AnnData objects.")

adata_expr_identity = adata_expr[common_cells, :].copy()
activity_positions = pd.Series(np.arange(adata_pa.n_obs), index=activity_cell_index)
activity_identity_matrix = activity_matrix[activity_positions.loc[common_cells].to_numpy(), :]

identity_obs = adata_pa.obs.loc[common_cells, [TIMEPOINT_COL, PERTURBATION_COL]].copy()
identity_obs[TIMEPOINT_COL] = identity_obs[TIMEPOINT_COL].astype(str)
identity_obs[PERTURBATION_COL] = identity_obs[PERTURBATION_COL].astype(str)

print("Expression AnnData:", adata_expr)
print("Cells shared with VIPER activity object:", len(common_cells))
print("Expression genes available:", adata_expr_identity.n_vars)
print("VIPER regulators available:", adata_pa.n_vars)

identity_group_counts = (
    identity_obs
    .groupby([TIMEPOINT_COL, PERTURBATION_COL], observed=True)
    .size()
    .rename("n_shared_cells")
    .reset_index()
    .sort_values([TIMEPOINT_COL, "n_shared_cells"], ascending=[True, False])
)

display(identity_group_counts.head(40))"""
    ),
    code(
        r"""def get_expression_matrix_for_identity(adata_expression: ad.AnnData):
    if "counts" in adata_expression.layers:
        return adata_expression.layers["counts"], "layers['counts']"
    return adata_expression.X, "X"


def matrix_column_as_vector(matrix, column_index: int) -> np.ndarray:
    column = matrix[:, column_index]
    if sparse.issparse(column):
        column = column.toarray()
    return np.asarray(column).ravel().astype(float, copy=False)


expression_matrix_for_identity, expression_matrix_source = get_expression_matrix_for_identity(adata_expr_identity)

if "total_counts" in adata_expr_identity.obs.columns:
    expression_total_counts = pd.to_numeric(
        adata_expr_identity.obs["total_counts"],
        errors="coerce",
    ).to_numpy(dtype=float)
else:
    expression_total_counts = np.asarray(expression_matrix_for_identity.sum(axis=1)).ravel().astype(float)

if (
    expression_total_counts.shape[0] != adata_expr_identity.n_obs
    or not np.isfinite(expression_total_counts).all()
    or np.any(expression_total_counts <= 0)
):
    expression_total_counts = np.asarray(expression_matrix_for_identity.sum(axis=1)).ravel().astype(float)


def lognormalized_expression_vector(gene: str) -> np.ndarray:
    gene_index = int(adata_expr_identity.var_names.get_loc(gene))
    values = matrix_column_as_vector(expression_matrix_for_identity, gene_index)
    normalized = np.divide(
        values,
        expression_total_counts,
        out=np.zeros(values.shape[0], dtype=float),
        where=expression_total_counts > 0,
    )
    normalized = normalized * EXPRESSION_NORMALIZE_TARGET_SUM
    return np.log1p(normalized)


def effect_zscore(group_values: np.ndarray, baseline_values: np.ndarray) -> tuple[float, float, float, float]:
    baseline_mean = float(np.mean(baseline_values))
    baseline_sd = float(np.std(baseline_values, ddof=1))
    group_mean = float(np.mean(group_values))
    delta = group_mean - baseline_mean
    zscore = delta / baseline_sd if baseline_sd > 0 else np.nan
    return group_mean, baseline_mean, baseline_sd, zscore


def expression_effect_for_group(
    group_index: np.ndarray,
    baseline_index: np.ndarray,
    measured_gene: str,
    expression_cache: dict[str, np.ndarray] | None = None,
    compute_p_value: bool = True,
) -> dict[str, float]:
    if expression_cache is not None:
        if measured_gene not in expression_cache:
            expression_cache[measured_gene] = lognormalized_expression_vector(measured_gene)
        expression_values = expression_cache[measured_gene]
    else:
        expression_values = lognormalized_expression_vector(measured_gene)

    group_expression = expression_values[group_index]
    baseline_expression_full = expression_values[baseline_index]

    expression_mean, expression_baseline_mean, expression_baseline_sd, expression_effect_zscore = effect_zscore(
        group_expression,
        baseline_expression_full,
    )

    expression_p_lower = np.nan
    if compute_p_value:
        baseline_expression = sample_background(
            baseline_expression_full,
            max_cells=MAX_BASELINE_CELLS_FOR_TEST,
        )
        try:
            expression_p_lower = stats.mannwhitneyu(
                group_expression,
                baseline_expression,
                alternative="less",
            ).pvalue
        except ValueError:
            expression_p_lower = np.nan

    return {
        "mean_target_expression_lognorm": expression_mean,
        "baseline_mean_target_expression_lognorm": expression_baseline_mean,
        "baseline_sd_target_expression_lognorm": expression_baseline_sd,
        "expression_effect_zscore": expression_effect_zscore,
        "expression_silencing_zscore": -expression_effect_zscore,
        "expression_p_lower": expression_p_lower,
    }


expression_gene_set = set(adata_expr_identity.var_names.astype(str))
identity_valid_mask = ~identity_obs[PERTURBATION_COL].isin(EXCLUDE_PERTURBATION_LABELS)
identity_valid_positions = np.flatnonzero(identity_valid_mask.to_numpy())

expression_identity_group_indices: dict[tuple[str, str], np.ndarray] = {}
expression_identity_baseline_indices: dict[tuple[str, str], np.ndarray] = {}
expression_identity_records = []

for (timepoint, perturbation), local_group_index in identity_obs.loc[identity_valid_mask].groupby(
    [TIMEPOINT_COL, PERTURBATION_COL],
    observed=True,
).indices.items():
    timepoint = str(timepoint)
    perturbation = str(perturbation)
    group_index = identity_valid_positions[np.asarray(local_group_index)]

    if len(group_index) < GENE_EXPRESSION_IDENTITY_MIN_CELLS:
        continue
    if perturbation not in expression_gene_set:
        continue

    baseline_mask, baseline_label = choose_baseline_mask(
        obs=identity_obs,
        timepoint=timepoint,
        perturbation=perturbation,
        min_cells=GENE_EXPRESSION_IDENTITY_MIN_CELLS,
    )
    baseline_index = np.flatnonzero(baseline_mask.to_numpy())

    if baseline_index.shape[0] < GENE_EXPRESSION_IDENTITY_MIN_CELLS:
        continue

    expression_effect = expression_effect_for_group(
        group_index=group_index,
        baseline_index=baseline_index,
        measured_gene=perturbation,
        expression_cache=None,
        compute_p_value=True,
    )

    key = (timepoint, perturbation)
    expression_identity_group_indices[key] = group_index
    expression_identity_baseline_indices[key] = baseline_index

    expression_identity_records.append(
        {
            TIMEPOINT_COL: timepoint,
            PERTURBATION_COL: perturbation,
            "target_gene": perturbation,
            "n_cells": len(group_index),
            "n_baseline_cells": int(baseline_index.shape[0]),
            "baseline": baseline_label,
            "expression_matrix_source": expression_matrix_source,
            **expression_effect,
        }
    )

expression_identity = pd.DataFrame(expression_identity_records)

if expression_identity.empty:
    raise ValueError(
        "No perturbation groups had enough cells and matching target genes for the expression identity analysis."
    )

expression_identity["expression_p_lower_adj"] = np.nan

for _, row_index in expression_identity.groupby(TIMEPOINT_COL, observed=True).groups.items():
    expression_pvals = expression_identity.loc[row_index, "expression_p_lower"].fillna(1.0)
    expression_identity.loc[row_index, "expression_p_lower_adj"] = multipletests(
        expression_pvals,
        method="fdr_bh",
    )[1]

expression_identity["significant_expression_silencing"] = (
    (expression_identity["expression_silencing_zscore"] > 0)
    & (expression_identity["expression_p_lower_adj"] <= GENE_EXPRESSION_IDENTITY_FDR)
)

expression_identity["identity_label"] = (
    expression_identity[TIMEPOINT_COL].astype(str)
    + " | "
    + expression_identity["target_gene"].astype(str)
)

expression_identity = expression_identity.sort_values(
    [TIMEPOINT_COL, "expression_silencing_zscore"],
    ascending=[True, False],
).reset_index(drop=True)

expression_identity_path = TABLE_DIR / "HT29_TReK_gene_expression_silencing_identity_diagonal.tsv"
expression_identity.to_csv(expression_identity_path, sep="\t", index=False)

expression_identity_summary = (
    expression_identity
    .groupby(TIMEPOINT_COL, observed=True)
    .agg(
        n_targets_tested=("target_gene", "nunique"),
        n_significant_expression_silenced=("significant_expression_silencing", "sum"),
        median_expression_silencing_zscore=("expression_silencing_zscore", "median"),
    )
    .reset_index()
)
expression_identity_summary["fraction_significant_expression_silenced"] = (
    expression_identity_summary["n_significant_expression_silenced"]
    / expression_identity_summary["n_targets_tested"]
)

expression_identity_summary_path = SUMMARY_DIR / "HT29_TReK_gene_expression_silencing_identity_summary.tsv"
expression_identity_summary.to_csv(expression_identity_summary_path, sep="\t", index=False)

print("Saved:", expression_identity_path)
print("Saved:", expression_identity_summary_path)
display(expression_identity_summary)
display(expression_identity.head(40))

selected_expression_identity_parts = []
for timepoint, group in expression_identity.groupby(TIMEPOINT_COL, observed=True):
    top_group = group.nlargest(
        GENE_EXPRESSION_IDENTITY_TOP_N,
        "expression_silencing_zscore",
    ).assign(selection_group="top_silenced")
    bottom_group = group.nsmallest(
        GENE_EXPRESSION_IDENTITY_TOP_N,
        "expression_silencing_zscore",
    ).assign(selection_group="bottom_silenced")
    selected_expression_identity_parts.append(pd.concat([top_group, bottom_group], ignore_index=True))

selected_expression_identity = (
    pd.concat(selected_expression_identity_parts, ignore_index=True)
    .drop_duplicates(subset=[TIMEPOINT_COL, "target_gene"], keep="first")
    .sort_values([TIMEPOINT_COL, "selection_group", "expression_silencing_zscore"], ascending=[True, False, False])
    .reset_index(drop=True)
)

selected_expression_identity_path = TABLE_DIR / "HT29_TReK_gene_expression_silencing_identity_top_bottom_targets.tsv"
selected_expression_identity.to_csv(selected_expression_identity_path, sep="\t", index=False)

expression_diagonal_heatmap = selected_expression_identity.set_index("identity_label")[
    ["expression_silencing_zscore"]
].rename(columns={"expression_silencing_zscore": "Target transcript silencing z-score"})

expression_diagonal_heatmap_path = PLOT_DATA_DIR / "HT29_TReK_gene_expression_silencing_identity_top_bottom_diagonal.tsv"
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
    cbar_kws={"label": "Baseline-relative silencing z-score"},
    ax=ax,
)
ax.set_xlabel("")
ax.set_ylabel("Timepoint | silenced gene")
ax.set_title("Expression identity diagonal: top and bottom targeted transcript knockdowns")
plt.tight_layout()
save_current_figure("gene_expression_silencing_identity_diagonal_top_bottom")
plt.show()

selected_expression_matrix_cache: dict[str, np.ndarray] = {}
expression_identity_matrix_paths = []

for timepoint, selected_group in selected_expression_identity.groupby(TIMEPOINT_COL, observed=True):
    timepoint_label = sanitize_label(str(timepoint))
    selected_group = selected_group.sort_values(
        ["selection_group", "expression_silencing_zscore"],
        ascending=[False, False],
    )
    selected_genes = selected_group["target_gene"].astype(str).drop_duplicates().tolist()
    row_labels = selected_group["identity_label"].astype(str).tolist()
    expression_identity_matrix_selected = pd.DataFrame(
        np.nan,
        index=row_labels,
        columns=selected_genes,
    )

    for _, source_row in selected_group.iterrows():
        source_gene = str(source_row["target_gene"])
        key = (str(source_row[TIMEPOINT_COL]), source_gene)
        group_index = expression_identity_group_indices[key]
        baseline_index = expression_identity_baseline_indices[key]

        for measured_gene in selected_genes:
            expression_effect = expression_effect_for_group(
                group_index=group_index,
                baseline_index=baseline_index,
                measured_gene=measured_gene,
                expression_cache=selected_expression_matrix_cache,
                compute_p_value=False,
            )
            expression_identity_matrix_selected.loc[
                source_row["identity_label"],
                measured_gene,
            ] = expression_effect["expression_silencing_zscore"]

    expression_identity_matrix_path = (
        PLOT_DATA_DIR
        / f"HT29_TReK_gene_expression_silencing_identity_matrix_{timepoint_label}_top_bottom.tsv"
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
        cbar_kws={"label": "Measured gene silencing z-score"},
        ax=ax,
    )
    ax.set_xlabel("Measured expression gene")
    ax.set_ylabel("Silenced gene")
    ax.set_title(
        f"Expression identity matrix, {timepoint}: "
        f"top/bottom {GENE_EXPRESSION_IDENTITY_TOP_N} target knockdowns"
    )
    plt.tight_layout()
    save_current_figure(f"gene_expression_silencing_identity_matrix_{timepoint_label}_top_bottom")
    plt.show()

print("Saved:", selected_expression_identity_path)
print("Saved:", expression_diagonal_heatmap_path)
print("Saved expression identity matrices:")
for path in expression_identity_matrix_paths:
    print(" -", path)

selected_expression_matrix_cache.clear()


expression_gene_set = set(adata_expr_identity.var_names.astype(str))
identity_valid_mask = ~identity_obs[PERTURBATION_COL].isin(EXCLUDE_PERTURBATION_LABELS)
identity_valid_positions = np.flatnonzero(identity_valid_mask.to_numpy())

expression_vector_cache: dict[str, np.ndarray] = {}
identity_records = []

for (timepoint, perturbation), local_group_index in identity_obs.loc[identity_valid_mask].groupby(
    [TIMEPOINT_COL, PERTURBATION_COL],
    observed=True,
).indices.items():
    timepoint = str(timepoint)
    perturbation = str(perturbation)
    group_index = identity_valid_positions[np.asarray(local_group_index)]

    if len(group_index) < GENE_ACTIVITY_IDENTITY_MIN_CELLS:
        continue
    if perturbation not in expression_gene_set or perturbation not in regulator_to_idx:
        continue

    baseline_mask, baseline_label = choose_baseline_mask(
        obs=identity_obs,
        timepoint=timepoint,
        perturbation=perturbation,
        min_cells=GENE_ACTIVITY_IDENTITY_MIN_CELLS,
    )
    baseline_index = np.flatnonzero(baseline_mask.to_numpy())

    if baseline_index.shape[0] < GENE_ACTIVITY_IDENTITY_MIN_CELLS:
        continue

    if perturbation not in expression_vector_cache:
        expression_vector_cache[perturbation] = lognormalized_expression_vector(perturbation)

    expression_values = expression_vector_cache[perturbation]
    activity_values = activity_identity_matrix[:, regulator_to_idx[perturbation]]

    group_expression = expression_values[group_index]
    baseline_expression_full = expression_values[baseline_index]
    baseline_expression = sample_background(
        baseline_expression_full,
        max_cells=MAX_BASELINE_CELLS_FOR_TEST,
    )

    group_activity = activity_values[group_index]
    baseline_activity_full = activity_values[baseline_index]
    baseline_activity = sample_background(
        baseline_activity_full,
        max_cells=MAX_BASELINE_CELLS_FOR_TEST,
    )

    expression_mean, expression_baseline_mean, expression_baseline_sd, expression_effect_zscore = effect_zscore(
        group_expression,
        baseline_expression_full,
    )
    activity_mean, activity_baseline_mean, activity_baseline_sd, activity_effect_zscore = effect_zscore(
        group_activity,
        baseline_activity_full,
    )

    try:
        expression_p_lower = stats.mannwhitneyu(
            group_expression,
            baseline_expression,
            alternative="less",
        ).pvalue
    except ValueError:
        expression_p_lower = np.nan

    try:
        activity_p_lower = stats.mannwhitneyu(
            group_activity,
            baseline_activity,
            alternative="less",
        ).pvalue
    except ValueError:
        activity_p_lower = np.nan

    expression_silencing_zscore = -expression_effect_zscore
    viper_activity_inactivation_zscore = -activity_effect_zscore

    identity_records.append(
        {
            TIMEPOINT_COL: timepoint,
            PERTURBATION_COL: perturbation,
            "regulator": perturbation,
            "n_cells": len(group_index),
            "n_baseline_cells": int(baseline_index.shape[0]),
            "baseline": baseline_label,
            "expression_matrix_source": expression_matrix_source,
            "mean_target_expression_lognorm": expression_mean,
            "baseline_mean_target_expression_lognorm": expression_baseline_mean,
            "baseline_sd_target_expression_lognorm": expression_baseline_sd,
            "expression_effect_zscore": expression_effect_zscore,
            "expression_silencing_zscore": expression_silencing_zscore,
            "expression_p_lower": expression_p_lower,
            "mean_matched_viper_activity": activity_mean,
            "baseline_mean_matched_viper_activity": activity_baseline_mean,
            "baseline_sd_matched_viper_activity": activity_baseline_sd,
            "viper_activity_effect_zscore": activity_effect_zscore,
            "viper_activity_inactivation_zscore": viper_activity_inactivation_zscore,
            "viper_activity_p_lower": activity_p_lower,
            "identity_product_score": expression_silencing_zscore * viper_activity_inactivation_zscore,
        }
    )

identity_diagonal = pd.DataFrame(identity_records)

if identity_diagonal.empty:
    raise ValueError(
        "No perturbation groups had enough cells and matching expression/VIPER regulator names for the identity analysis."
    )

identity_diagonal["expression_p_lower_adj"] = np.nan
identity_diagonal["viper_activity_p_lower_adj"] = np.nan

for _, row_index in identity_diagonal.groupby(TIMEPOINT_COL, observed=True).groups.items():
    expression_pvals = identity_diagonal.loc[row_index, "expression_p_lower"].fillna(1.0)
    identity_diagonal.loc[row_index, "expression_p_lower_adj"] = multipletests(
        expression_pvals,
        method="fdr_bh",
    )[1]

    activity_pvals = identity_diagonal.loc[row_index, "viper_activity_p_lower"].fillna(1.0)
    identity_diagonal.loc[row_index, "viper_activity_p_lower_adj"] = multipletests(
        activity_pvals,
        method="fdr_bh",
    )[1]

identity_diagonal = identity_diagonal.sort_values(
    [TIMEPOINT_COL, "identity_product_score"],
    ascending=[True, False],
).reset_index(drop=True)

identity_diagonal["identity_label"] = (
    identity_diagonal[TIMEPOINT_COL].astype(str)
    + " | "
    + identity_diagonal["regulator"].astype(str)
)

identity_diagonal_path = TABLE_DIR / "HT29_TReK_gene_silencing_viper_activity_identity_diagonal.tsv"
identity_diagonal.to_csv(identity_diagonal_path, sep="\t", index=False)

identity_gene_columns = sorted(identity_diagonal["regulator"].astype(str).unique())
expression_identity_matrix = pd.DataFrame(
    np.nan,
    index=identity_diagonal["identity_label"],
    columns=identity_gene_columns,
)
viper_identity_matrix = pd.DataFrame(
    np.nan,
    index=identity_diagonal["identity_label"],
    columns=identity_gene_columns,
)

for _, row in identity_diagonal.iterrows():
    expression_identity_matrix.loc[row["identity_label"], row["regulator"]] = row["expression_silencing_zscore"]
    viper_identity_matrix.loc[row["identity_label"], row["regulator"]] = row["viper_activity_inactivation_zscore"]

expression_identity_matrix_path = PLOT_DATA_DIR / "HT29_TReK_expression_silencing_identity_diagonal_matrix.tsv"
viper_identity_matrix_path = PLOT_DATA_DIR / "HT29_TReK_viper_activity_identity_diagonal_matrix.tsv"
expression_identity_matrix.to_csv(expression_identity_matrix_path, sep="\t")
viper_identity_matrix.to_csv(viper_identity_matrix_path, sep="\t")

print("Saved:", identity_diagonal_path)
print("Saved:", expression_identity_matrix_path)
print("Saved:", viper_identity_matrix_path)
display(identity_diagonal.head(40))"""
    ),
    code(
        r"""def correlation_record(label: str, data: pd.DataFrame) -> dict[str, object]:
    data = data.dropna(
        subset=[
            "expression_silencing_zscore",
            "viper_activity_inactivation_zscore",
        ]
    )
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
        and data["expression_silencing_zscore"].nunique(dropna=True) > 1
        and data["viper_activity_inactivation_zscore"].nunique(dropna=True) > 1
    ):
        pearson = stats.pearsonr(
            data["expression_silencing_zscore"],
            data["viper_activity_inactivation_zscore"],
        )
        spearman = stats.spearmanr(
            data["expression_silencing_zscore"],
            data["viper_activity_inactivation_zscore"],
        )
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

identity_correlation_path = SUMMARY_DIR / "HT29_TReK_gene_silencing_viper_activity_identity_correlation.tsv"
identity_correlation.to_csv(identity_correlation_path, sep="\t", index=False)

print("Saved:", identity_correlation_path)
display(identity_correlation)

plot_identity = identity_diagonal.dropna(
    subset=[
        "expression_silencing_zscore",
        "viper_activity_inactivation_zscore",
    ]
).copy()

fig, ax = plt.subplots(figsize=(7, 6))
sns.scatterplot(
    data=plot_identity,
    x="expression_silencing_zscore",
    y="viper_activity_inactivation_zscore",
    hue=TIMEPOINT_COL,
    size="n_cells",
    sizes=(25, 180),
    alpha=0.75,
    ax=ax,
)

ax.axhline(0, color="black", linewidth=1, linestyle="--")
ax.axvline(0, color="black", linewidth=1, linestyle="--")
ax.set_xlabel("Target transcript silencing z-score")
ax.set_ylabel("Matched VIPER activity inactivation z-score")

overall_rho = identity_correlation.loc[
    identity_correlation["timepoint"] == "all",
    "spearman_rho",
].iloc[0]
overall_p = identity_correlation.loc[
    identity_correlation["timepoint"] == "all",
    "spearman_p",
].iloc[0]

if np.isfinite(overall_rho):
    ax.set_title(f"Gene silencing vs matched VIPER activity identity pairs\nSpearman rho={overall_rho:.2f}, p={overall_p:.2g}")
else:
    ax.set_title("Gene silencing vs matched VIPER activity identity pairs")

label_identity = pd.concat(
    [
        plot_identity.loc[plot_identity["regulator"].isin(FOCUS_GENES)],
        plot_identity.sort_values("identity_product_score", ascending=False).head(12),
    ],
    ignore_index=True,
).drop_duplicates(subset=[TIMEPOINT_COL, "regulator"])

for _, row in label_identity.iterrows():
    ax.text(
        row["expression_silencing_zscore"],
        row["viper_activity_inactivation_zscore"],
        row["regulator"],
        fontsize=8,
        ha="left",
        va="center",
    )

ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left")
plt.tight_layout()
save_current_figure("gene_silencing_vs_viper_activity_identity_scatter")
plt.show()

ranked_identity = identity_diagonal.copy()
ranked_identity["identity_rank_score"] = ranked_identity[
    [
        "expression_silencing_zscore",
        "viper_activity_inactivation_zscore",
    ]
].min(axis=1)

selected_identity = pd.concat(
    [
        ranked_identity.loc[ranked_identity["regulator"].isin(FOCUS_GENES)],
        ranked_identity.sort_values("identity_rank_score", ascending=False).head(GENE_ACTIVITY_IDENTITY_TOP_N),
    ],
    ignore_index=True,
).drop_duplicates(subset=[TIMEPOINT_COL, "regulator"])

selected_identity = selected_identity.sort_values(
    [TIMEPOINT_COL, "identity_rank_score"],
    ascending=[True, False],
).reset_index(drop=True)

identity_heatmap = selected_identity.set_index("identity_label")[
    [
        "expression_silencing_zscore",
        "viper_activity_inactivation_zscore",
    ]
].rename(
    columns={
        "expression_silencing_zscore": "Transcript silencing z-score",
        "viper_activity_inactivation_zscore": "VIPER activity inactivation z-score",
    }
)

identity_heatmap_path = PLOT_DATA_DIR / "HT29_TReK_gene_silencing_viper_activity_identity_heatmap.tsv"
identity_heatmap.to_csv(identity_heatmap_path, sep="\t")

fig_height = max(4, min(18, 0.25 * identity_heatmap.shape[0] + 1.5))
fig, ax = plt.subplots(figsize=(7, fig_height))
sns.heatmap(
    identity_heatmap,
    cmap="vlag",
    center=0,
    linewidths=0.2,
    linecolor="white",
    cbar_kws={"label": "Baseline-relative z-score"},
    ax=ax,
)
ax.set_xlabel("")
ax.set_ylabel("Timepoint | silenced gene")
ax.set_title("Identity diagonal: observed transcript silencing and matched VIPER inactivation")
plt.tight_layout()
save_current_figure("gene_silencing_viper_activity_identity_heatmap")
plt.show()

print("Saved:", identity_heatmap_path)"""
    ),
    markdown(
        """## 7. Load or compute perturbation-level mean activity

Notebook 5 writes a compact mean activity matrix with rows representing `timepoint` x `legacy_silenced_gene` groups and columns representing VIPER regulators. That is the most convenient starting point for manuscript-style activity-regulating network exploration.

Interpretation: each row is the average activity profile of cells assigned to one silenced gene at one timepoint. Groups below `MIN_CELLS_PER_RANK_GROUP` in notebook 5 may be absent from the saved mean table, so missing rows often reflect coverage rather than biology. The timepoint z-score table centers each regulator within a timepoint, making perturbation effects comparable across regulators but not equivalent to a formal differential-activity test.

Analysis performed:

1. Read the group-mean VIPER activity matrix saved by notebook 5.
2. Parse row labels such as `timepoint=1d|legacy_silenced_gene=MYC` into metadata columns.
3. Join group sizes from notebook 5 when available.
4. If the saved group-mean table is missing, compute group means directly from the single-cell activity object as a fallback.
5. Standardize each regulator's group-mean activity within each timepoint to produce a z-score matrix.

Why this matters:

- Raw VIPER activity scales differ by regulator, so direct comparisons across regulators can be misleading.
- Timepoint-standardized z-scores ask: for this target regulator, is this perturbation group high or low relative to other perturbation groups at the same timepoint?
- This standardization makes heatmaps and exploratory edges easier to read, but it does not replace a cell-level statistical model.

Main saved outputs:

- `HT29_TReK_group_mean_activity_metadata_notebook06.tsv`
- `HT29_TReK_group_mean_viper_activity_timepoint_zscore.tsv.gz`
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


def compute_group_mean_activity_from_anndata(
    adata_activity: ad.AnnData,
    matrix: np.ndarray,
    min_cells: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    group_obs = adata_activity.obs[[TIMEPOINT_COL, PERTURBATION_COL]].astype(str).copy()
    valid = ~group_obs[PERTURBATION_COL].isin(EXCLUDE_PERTURBATION_LABELS)
    group_obs = group_obs.loc[valid].copy()
    valid_positions = np.flatnonzero(valid.to_numpy())

    records = []
    mean_rows = []

    grouped = group_obs.groupby([TIMEPOINT_COL, PERTURBATION_COL], observed=True).indices
    for group_key, local_positions in grouped.items():
        if not isinstance(group_key, tuple):
            group_key = (group_key,)
        timepoint, perturbation = [str(value) for value in group_key]
        global_positions = valid_positions[np.asarray(local_positions)]

        if global_positions.shape[0] < min_cells:
            continue

        group_label = f"{TIMEPOINT_COL}={timepoint}|{PERTURBATION_COL}={perturbation}"
        mean_values = matrix[global_positions, :].mean(axis=0)
        mean_rows.append(pd.Series(mean_values, index=adata_activity.var_names.astype(str), name=group_label))
        records.append(
            {
                TIMEPOINT_COL: timepoint,
                PERTURBATION_COL: perturbation,
                "group_label": group_label,
                "n_cells": int(global_positions.shape[0]),
            }
        )

    if not mean_rows:
        raise ValueError("No group means could be computed with the current MIN_CELLS_PER_PERTURBATION.")

    return pd.concat(mean_rows, axis=1).T, pd.DataFrame(records)


if GROUP_MEAN_ACTIVITY_PATH.is_file():
    group_mean_activity = pd.read_csv(
        GROUP_MEAN_ACTIVITY_PATH,
        sep="\t",
        index_col=0,
    )
    group_mean_metadata = pd.DataFrame(
        [parse_group_label(label) for label in group_mean_activity.index],
        index=group_mean_activity.index,
    )
    group_mean_metadata.insert(0, "group_label", group_mean_activity.index.astype(str))

    if GROUP_SIZE_PATH.is_file():
        group_sizes = pd.read_csv(GROUP_SIZE_PATH, sep="\t")
        if "group_label" in group_sizes.columns:
            group_mean_metadata = group_mean_metadata.merge(
                group_sizes,
                how="left",
                on="group_label",
                suffixes=("", "_from_group_size_table"),
            ).set_index("group_label", drop=False)
else:
    print("Notebook 5 group-mean activity table not found. Computing it from the single-cell activity object.")
    group_mean_activity, group_mean_metadata = compute_group_mean_activity_from_anndata(
        adata_activity=adata_pa,
        matrix=activity_matrix,
        min_cells=MIN_CELLS_PER_PERTURBATION,
    )

group_mean_metadata = group_mean_metadata.copy()
group_mean_metadata.index = group_mean_activity.index

for column in [TIMEPOINT_COL, PERTURBATION_COL]:
    if column not in group_mean_metadata.columns:
        raise ValueError(
            f"Could not recover {column!r} from group mean activity row labels. "
            "Inspect GROUP_MEAN_ACTIVITY_PATH or use the single-cell fallback."
        )
    group_mean_metadata[column] = group_mean_metadata[column].astype(str)

if "n_cells" not in group_mean_metadata.columns:
    group_mean_metadata = group_mean_metadata.merge(
        cell_counts,
        how="left",
        on=[TIMEPOINT_COL, PERTURBATION_COL],
    ).set_index(group_mean_activity.index)

group_mean_activity = group_mean_activity.astype(float)

group_mean_metadata_path = SUMMARY_DIR / "HT29_TReK_group_mean_activity_metadata_notebook06.tsv"
group_mean_metadata.to_csv(group_mean_metadata_path, sep="\t", index=False)

print("Group mean activity shape:", group_mean_activity.shape)
print("Saved:", group_mean_metadata_path)
display(group_mean_metadata.head(20))
display(group_mean_activity.iloc[:5, :10])"""
    ),
    code(
        r"""def standardize_group_mean_by_timepoint(
    mean_activity: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    z_parts = []

    for timepoint, labels in metadata.groupby(TIMEPOINT_COL, observed=True).groups.items():
        block = mean_activity.loc[labels].copy()
        center = block.mean(axis=0)
        scale = block.std(axis=0, ddof=1).replace(0, np.nan)
        z_block = (block - center).divide(scale, axis=1).fillna(0.0)
        z_parts.append(z_block)

    return pd.concat(z_parts, axis=0).loc[mean_activity.index]


group_mean_z = standardize_group_mean_by_timepoint(
    mean_activity=group_mean_activity,
    metadata=group_mean_metadata,
)

group_mean_z_path = PLOT_DATA_DIR / "HT29_TReK_group_mean_viper_activity_timepoint_zscore.tsv.gz"
group_mean_z.to_csv(group_mean_z_path, sep="\t", compression="gzip")

print("Saved:", group_mean_z_path)
display(group_mean_z.iloc[:5, :10])"""
    ),
    markdown(
        """## 8. Activity-regulating edge table

For a lightweight ARN-like view, treat each perturbation as a source regulator and each VIPER activity column as a target regulator. The edge score is the perturbation group's mean activity, standardized against other perturbation groups from the same timepoint.

Interpretation: positive z-scores are labeled activation-like and negative z-scores repression-like. These are exploratory perturbation-to-activity associations, not finalized ARN edges: high-degree source perturbations may reflect broad cell-state changes, technical effects, or pathway-level shifts. Use the edge-count plot to assess whether one timepoint or mode dominates, and inspect top source perturbations before treating individual edges as mechanistic.

Analysis performed:

1. Convert the timepoint-z-scored group-mean activity matrix into long format.
2. Treat each row as a candidate source perturbation and each activity column as a target regulator.
3. Mark effects with z-score >= 0 as activation-like and z-score < 0 as repression-like.
4. Keep only effects with `abs(activity_zscore) >= ACTIVITY_EDGE_Z_THRESHOLD`.
5. Save the full thresholded edge table and the top `N_TOP_EDGES_PER_TIMEPOINT` per timepoint.
6. Summarize edge counts by timepoint and mode.

How to interpret the edge table:

- `source_perturbation`: the silenced gene group.
- `target_regulator`: the VIPER regulator whose activity is shifted.
- `activity_zscore`: standardized mean activity shift within the same timepoint.
- `mean_activity`: the original group-mean VIPER activity before z-scoring.
- `is_self_edge`: whether the source perturbation and target regulator are the same gene.

How to interpret the edge-count plot:

- Balanced activation and repression counts suggest both directions are represented.
- A large timepoint imbalance may indicate time-dependent biology or a thresholding artifact.
- Many edges from a small number of source perturbations should be treated cautiously because they can reflect broad state shifts.
"""
    ),
    code(
        r"""effect_z_long = (
    group_mean_z
    .rename_axis("group_label")
    .stack()
    .rename("activity_zscore")
    .reset_index()
    .rename(columns={"level_1": "target_regulator"})
)

effect_mean_long = (
    group_mean_activity
    .rename_axis("group_label")
    .stack()
    .rename("mean_activity")
    .reset_index()
    .rename(columns={"level_1": "target_regulator"})
)

effect_table = effect_z_long.merge(
    effect_mean_long,
    on=["group_label", "target_regulator"],
    how="left",
)

effect_table = effect_table.merge(
    group_mean_metadata[[TIMEPOINT_COL, PERTURBATION_COL, "n_cells"]].reset_index(drop=True).assign(
        group_label=group_mean_metadata.index.astype(str).to_numpy()
    ),
    on="group_label",
    how="left",
)

effect_table = effect_table.rename(columns={PERTURBATION_COL: "source_perturbation"})
effect_table["edge_mode"] = np.where(effect_table["activity_zscore"] >= 0, "activation", "repression")
effect_table["is_self_edge"] = effect_table["source_perturbation"].astype(str) == effect_table["target_regulator"].astype(str)
effect_table["abs_activity_zscore"] = effect_table["activity_zscore"].abs()

edge_table = (
    effect_table
    .loc[effect_table["abs_activity_zscore"] >= ACTIVITY_EDGE_Z_THRESHOLD]
    .sort_values([TIMEPOINT_COL, "abs_activity_zscore"], ascending=[True, False])
    .reset_index(drop=True)
)

edge_table_path = TABLE_DIR / "HT29_TReK_exploratory_activity_regulating_edges.tsv"
edge_table.to_csv(edge_table_path, sep="\t", index=False)

top_edge_path = TABLE_DIR / f"HT29_TReK_top{N_TOP_EDGES_PER_TIMEPOINT}_activity_edges_by_timepoint.tsv"
top_edges = (
    edge_table
    .groupby(TIMEPOINT_COL, observed=True)
    .head(N_TOP_EDGES_PER_TIMEPOINT)
    .reset_index(drop=True)
)
top_edges.to_csv(top_edge_path, sep="\t", index=False)

print("All effect table rows:", effect_table.shape[0])
print("Edges passing threshold:", edge_table.shape[0])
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

edge_summary_path = SUMMARY_DIR / "HT29_TReK_activity_edge_summary.tsv"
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
ax.set_title("Exploratory activity-regulating edges")
plt.tight_layout()
save_current_figure("activity_edge_counts_by_timepoint")
plt.show()"""
    ),
    markdown(
        """## 9. Wnt/TGF/MYC and E2F module heatmaps

These heatmaps focus on the manuscript's MYC/Wnt/TGF and E2F examples. Rows are perturbation groups and columns are VIPER activity regulators; colors show the perturbation group's within-timepoint activity z-score for each regulator. Red indicates higher activity than other same-timepoint perturbations and blue indicates lower activity.

Interpretation: coherent rows or columns can suggest module-level regulation, but sparse rows usually mean key perturbations did not pass the cell-count threshold. The small network plot only includes focus-module edges above the global activity-edge threshold, so an empty or sparse network is a thresholded result rather than proof that the module has no weaker structure.

Analysis performed:

1. Define two focus gene sets: Wnt/TGF/MYC regulators and E2F/cell-cycle regulators.
2. Keep group-mean rows where the silenced gene is in the focus set.
3. Keep activity columns where the VIPER regulator is in the focus set.
4. Plot timepoint-standardized mean activity as a heatmap.
5. Extract thresholded focus-module edges from the global exploratory edge table.
6. Draw a small directed network for focus-module edges when any pass the threshold.

How to interpret the heatmaps:

- Each row answers: after silencing this gene at this timepoint, which focus regulators have higher or lower inferred activity?
- Each column answers: which perturbations alter the activity of this focus regulator?
- Row labels include cell counts; low counts mean noisier estimates.
- Missing manuscript genes usually mean the perturbation group did not pass the cell-count threshold, not that the gene was absent from the experiment.

How to interpret the network:

- Arrows point from silenced gene to affected VIPER activity regulator.
- Red/blue edge color follows activation-like/repression-like mode.
- A sparse network means few focus-pair effects crossed the global threshold; weaker structure may still be visible in the heatmap.
"""
    ),
    code(
        r"""def plot_focus_heatmap(
    focus_name: str,
    focus_genes: list[str],
    figure_stem: str,
) -> pd.DataFrame:
    available_columns = [gene for gene in focus_genes if gene in group_mean_z.columns]
    available_rows = group_mean_metadata[PERTURBATION_COL].isin(focus_genes)

    if not available_columns or not bool(available_rows.any()):
        print(f"Skipping {focus_name}: no matching rows or columns.")
        return pd.DataFrame()

    plot_data = group_mean_z.loc[available_rows, available_columns].copy()
    plot_metadata = group_mean_metadata.loc[plot_data.index].copy()

    row_labels = (
        plot_metadata[TIMEPOINT_COL].astype(str)
        + " | "
        + plot_metadata[PERTURBATION_COL].astype(str)
        + " (n="
        + plot_metadata["n_cells"].fillna(0).astype(int).astype(str)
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
        cbar_kws={"label": "Mean activity z-score within timepoint"},
        ax=ax,
    )
    ax.set_xlabel("VIPER activity regulator")
    ax.set_ylabel("Silenced gene group")
    ax.set_title(f"{focus_name}: perturbation-to-activity effects")
    plt.tight_layout()
    save_current_figure(figure_stem)
    plt.show()

    return plot_data


wnt_tgf_myc_heatmap = plot_focus_heatmap(
    focus_name="Wnt/TGF/MYC module",
    focus_genes=WNT_TGF_MYC_GENES,
    figure_stem="wnt_tgf_myc_activity_heatmap",
)

e2f_heatmap = plot_focus_heatmap(
    focus_name="E2F and cell-cycle module",
    focus_genes=E2F_CELL_CYCLE_GENES,
    figure_stem="e2f_cell_cycle_activity_heatmap",
)"""
    ),
    code(
        r"""focus_edge_table = edge_table.loc[
    edge_table["source_perturbation"].isin(FOCUS_GENES)
    & edge_table["target_regulator"].isin(FOCUS_GENES)
].copy()

focus_edge_path = TABLE_DIR / "HT29_TReK_focus_module_activity_edges.tsv"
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
            ax.set_title(f"Focus-module activity edges, {timepoint}")
            ax.axis("off")
            plt.tight_layout()
            save_current_figure(f"focus_module_activity_network_{sanitize_label(timepoint)}")
            plt.show()
except ImportError:
    print("networkx is not installed; skipping focus network plot.")"""
    ),
    markdown(
        """## 10. MYC, MAX, and upstream activity modulators

The manuscript uses MAX/MYC and Wnt/TGF examples to reason about upstream modulators and module behavior. This section ranks perturbations by their effect on selected activity regulators.

Interpretation: for each queried target regulator, the table lists perturbations with the largest absolute activity z-scores. Bars to the right indicate higher target activity and bars to the left indicate lower target activity relative to other perturbations in the same timepoint. Treat these as candidate modulators to triage, especially when the same source perturbation affects many targets or when the mean activity is shifted by a small but low-variance regulator.

Analysis performed:

1. Query selected target regulators such as `MYC`, `MAX`, `CTNNB1`, `TCF7L2`, `E2F7`, and `MYBL2`.
2. For each target, rank all source perturbations by the absolute value of their activity z-score.
3. Keep the top modulators per target and timepoint.
4. Save the combined ranked table.
5. Plot the strongest focus-target effects as a signed horizontal bar chart.

How to interpret the table and plot:

- A positive score means the target regulator's inferred activity is high in that source-perturbation group.
- A negative score means the target regulator's inferred activity is low in that source-perturbation group.
- For a silenced source, positive target activity can indicate that the source normally represses the target, while negative target activity can indicate that the source normally supports the target.
- This is a ranking analysis. It nominates hypotheses for follow-up; it does not by itself prove direct regulation.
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
    if target in group_mean_z.columns:
        table = top_modulators_for_target(target, n=20)
        table.insert(0, "queried_target", target)
        target_modulator_tables.append(table)

if target_modulator_tables:
    target_modulators = pd.concat(target_modulator_tables, axis=0, ignore_index=True)
else:
    target_modulators = pd.DataFrame()

target_modulator_path = TABLE_DIR / "HT29_TReK_top_activity_modulators_for_focus_targets.tsv"
target_modulators.to_csv(target_modulator_path, sep="\t", index=False)

print("Saved:", target_modulator_path)
display(target_modulators.head(120))"""
    ),
    code(
        r"""if not target_modulators.empty:
    plot_targets = [target for target in ["MYC", "MAX", "CTNNB1", "TCF7L2", "E2F7", "MYBL2"] if target in target_modulators["queried_target"].unique()]
    plot_data = target_modulators.loc[target_modulators["queried_target"].isin(plot_targets)].copy()
    plot_data = plot_data.loc[plot_data["source_perturbation"].isin(FOCUS_GENES) | (plot_data["abs_activity_zscore"] >= ACTIVITY_EDGE_Z_THRESHOLD)]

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
        ax.set_title("Focus-target activity modulators")
        plt.tight_layout()
        save_current_figure("focus_target_activity_modulators")
        plt.show()"""
    ),
    markdown(
        """## 11. Timepoint sign flips and mode-inversion candidates

The manuscript highlights cases where perturbation effects can change direction over time, including E2F7-associated behavior. This section screens for source-to-target activity effects that reverse sign between the early and late timepoints.

Interpretation: a sign flip requires the same source-target pair to pass the activity threshold in both timepoints but with opposite signs. These are useful candidates for delayed feedback or mode inversion, but they can also arise when one timepoint is driven by a high-degree source perturbation. The scatter plot shows whether focus pairs sit in the sign-flip quadrants and whether their effects are extreme relative to the full perturbation-to-activity background.

Analysis performed:

1. Pivot the full perturbation-to-activity effect table so each source-target pair has a `1d` and `4d` score.
2. Keep pairs observed at both timepoints.
3. Mark pairs whose scores have opposite signs.
4. Require both timepoints to pass `ACTIVITY_EDGE_Z_THRESHOLD`.
5. Save the sign-flip table sorted by the weaker of the two absolute z-scores.
6. Plot early versus late effects for the full background, highlighting focus pairs.

How to interpret the scatter plot:

- Points near the diagonal behave similarly at `1d` and `4d`.
- Points in opposite-sign quadrants are candidate mode inversions.
- The farther a point is from zero in both axes, the stronger the evidence for a time-dependent direction change.
- Label overlap is expected when many focus-pair candidates cluster; the table is the cleaner source for exact values.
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

sign_flip_path = TABLE_DIR / "HT29_TReK_timepoint_sign_flip_activity_edges.tsv"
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
ax.set_title("Perturbation-to-activity effects across timepoints")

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
save_current_figure("activity_effect_timepoint_sign_flip_scatter")
plt.show()"""
    ),
    markdown(
        """## 12. Downsampled saturation of selected self-activity effects

This mirrors the spirit of Figure S6: for selected perturbations, repeatedly downsample cells and recompute the self-activity effect. The plotted mean z-score is easier to compare across sample sizes than Stouffer's combined z-score, but both are saved.

Interpretation: stable curves that move away from zero as cell count increases suggest a reproducible activity effect. Curves that remain near zero or bounce around indicate that the self-activity signal is weak relative to background variance. Wide ribbons at low cell counts are expected; the behavior at the largest downsampled sizes is the more useful diagnostic.

Analysis performed:

1. Select a small set of perturbations for saturation, prioritizing focus genes when available and otherwise the strongest self-activity decreases.
2. For each selected perturbation, standardize individual-cell self-activity against the selected background.
3. Repeatedly sample fixed numbers of cells without replacement.
4. Record the median, lower quartile, and upper quartile of the mean z-score across replicates.
5. Also save Stouffer-style combined z-scores for reference.

How to interpret the saturation curve:

- The x-axis is the number of cells sampled from a perturbation group.
- The y-axis is the median mean self-activity z-score across repeated downsamplings.
- A stable negative curve supports reproducible self-inactivation.
- A curve that shrinks toward zero suggests that apparent effects at small sample sizes are unstable.
- The ribbon shows replicate variability; narrower ribbons indicate more stable estimates.
"""
    ),
    code(
        r"""def select_saturation_candidates(self_activity_table: pd.DataFrame) -> pd.DataFrame:
    max_requested_cells = max(SATURATION_CELL_STEPS)
    candidates = self_activity_table.loc[
        self_activity_table["n_cells"] >= min(max_requested_cells, self_activity_table["n_cells"].max())
    ].copy()

    focus_candidates = candidates.loc[
        candidates[PERTURBATION_COL].isin(SATURATION_FOCUS_GENES)
    ].copy()

    strongest_candidates = (
        candidates
        .sort_values("self_activity_zscore")
        .head(MAX_SATURATION_PERTURBATIONS)
    )

    selected = pd.concat([focus_candidates, strongest_candidates], axis=0)
    selected = (
        selected
        .drop_duplicates(subset=[TIMEPOINT_COL, PERTURBATION_COL])
        .sort_values([TIMEPOINT_COL, "self_activity_zscore"])
        .head(MAX_SATURATION_PERTURBATIONS)
        .reset_index(drop=True)
    )
    return selected


saturation_candidates = select_saturation_candidates(self_activity)
display(saturation_candidates[[TIMEPOINT_COL, PERTURBATION_COL, "n_cells", "self_activity_zscore", "p_inactivation_adj"]])

saturation_records = []

for _, candidate in saturation_candidates.iterrows():
    timepoint = str(candidate[TIMEPOINT_COL])
    perturbation = str(candidate[PERTURBATION_COL])
    if perturbation not in regulator_to_idx:
        continue

    regulator_idx = regulator_to_idx[perturbation]
    group_mask = (
        (obs[TIMEPOINT_COL].astype(str) == timepoint)
        & (obs[PERTURBATION_COL].astype(str) == perturbation)
    )
    group_index = np.flatnonzero(group_mask.to_numpy())

    baseline_mask, baseline_label = choose_baseline_mask(
        obs=obs,
        timepoint=timepoint,
        perturbation=perturbation,
        min_cells=MIN_CELLS_PER_PERTURBATION,
    )
    baseline_index = np.flatnonzero(baseline_mask.to_numpy())
    baseline_values = activity_matrix[baseline_index, regulator_idx]
    baseline_mean = float(np.mean(baseline_values))
    baseline_sd = float(np.std(baseline_values, ddof=1))
    if baseline_sd <= 0:
        continue

    group_values = activity_matrix[group_index, regulator_idx]
    individual_z = (group_values - baseline_mean) / baseline_sd

    for n_cells in SATURATION_CELL_STEPS:
        if n_cells > individual_z.shape[0]:
            continue
        replicate_mean_zscores = []
        replicate_stouffer_zscores = []

        for replicate in range(SATURATION_REPLICATES):
            selected_index = rng.choice(individual_z.shape[0], size=n_cells, replace=False)
            sampled_z = individual_z[selected_index]
            replicate_mean_zscores.append(float(np.mean(sampled_z)))
            replicate_stouffer_zscores.append(float(np.sum(sampled_z) / np.sqrt(n_cells)))

        saturation_records.append(
            {
                TIMEPOINT_COL: timepoint,
                PERTURBATION_COL: perturbation,
                "regulator": perturbation,
                "baseline": baseline_label,
                "n_available_cells": int(individual_z.shape[0]),
                "n_sampled_cells": int(n_cells),
                "n_replicates": SATURATION_REPLICATES,
                "median_mean_zscore": float(np.median(replicate_mean_zscores)),
                "q25_mean_zscore": float(np.quantile(replicate_mean_zscores, 0.25)),
                "q75_mean_zscore": float(np.quantile(replicate_mean_zscores, 0.75)),
                "median_stouffer_zscore": float(np.median(replicate_stouffer_zscores)),
                "q25_stouffer_zscore": float(np.quantile(replicate_stouffer_zscores, 0.25)),
                "q75_stouffer_zscore": float(np.quantile(replicate_stouffer_zscores, 0.75)),
            }
        )

saturation_summary = pd.DataFrame(saturation_records)
saturation_path = TABLE_DIR / "HT29_TReK_self_activity_saturation_downsampling.tsv"
saturation_summary.to_csv(saturation_path, sep="\t", index=False)

print("Saved:", saturation_path)
display(saturation_summary.head(80))"""
    ),
    code(
        r"""if saturation_summary.empty:
    print("No saturation results to plot. Lower MAX_SATURATION_PERTURBATIONS or cell-step requirements.")
else:
    plot_data = saturation_summary.copy()
    plot_data["label"] = plot_data[TIMEPOINT_COL].astype(str) + " | " + plot_data[PERTURBATION_COL].astype(str)

    fig, ax = plt.subplots(figsize=(8, 5))
    sns.lineplot(
        data=plot_data,
        x="n_sampled_cells",
        y="median_mean_zscore",
        hue="label",
        marker="o",
        ax=ax,
    )

    for label, group in plot_data.groupby("label", observed=True):
        ax.fill_between(
            group["n_sampled_cells"],
            group["q25_mean_zscore"],
            group["q75_mean_zscore"],
            alpha=0.12,
        )

    ax.axhline(0, color="black", linewidth=1, linestyle="--")
    ax.set_xlabel("Downsampled cells")
    ax.set_ylabel("Median mean self-activity z-score")
    ax.set_title("Saturation of selected self-activity effects")
    ax.legend(title="Perturbation", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    save_current_figure("self_activity_saturation_downsampling")
    plt.show()"""
    ),
    markdown(
        """## 13. Export a compact run manifest

This final summary records the key inputs, thresholds, and row counts from the run. It is useful for comparing reruns after changing paths, baselines, cell-count thresholds, or activity-edge cutoffs.

Analysis performed:

- Save the exact input paths used by the run.
- Save key object dimensions and result counts.
- Save thresholds and baseline settings that affect interpretation.

How to interpret it:

- Use this file as a compact provenance record.
- If two notebook runs disagree, this manifest is the first place to check for changed paths, thresholds, or baseline choices.
"""
    ),
    code(
        r"""run_manifest = pd.Series(
    {
        "expression_h5ad_path": str(EXPRESSION_H5AD_PATH),
        "activity_h5ad_path": str(ACTIVITY_H5AD_PATH),
        "group_mean_activity_path": str(GROUP_MEAN_ACTIVITY_PATH),
        "n_cells": adata_pa.n_obs,
        "n_regulators": adata_pa.n_vars,
        "n_self_inactivation_tests": self_activity.shape[0],
        "n_gene_expression_identity_targets": expression_identity.shape[0],
        "n_gene_expression_identity_targets_significant": int(
            expression_identity["significant_expression_silencing"].sum()
        ),
        "gene_expression_identity_top_n": GENE_EXPRESSION_IDENTITY_TOP_N,
        "n_gene_silencing_viper_identity_pairs": identity_diagonal.shape[0],
        "n_gene_silencing_viper_identity_pairs_both_positive": int(
            (
                (identity_diagonal["expression_silencing_zscore"] > 0)
                & (identity_diagonal["viper_activity_inactivation_zscore"] > 0)
            ).sum()
        ),
        "n_activity_edges": edge_table.shape[0],
        "activity_edge_z_threshold": ACTIVITY_EDGE_Z_THRESHOLD,
        "n_timepoint_sign_flips": sign_flip_table.shape[0],
        "n_saturation_rows": saturation_summary.shape[0],
        "baseline_mode": BASELINE_MODE,
        "min_cells_per_perturbation": MIN_CELLS_PER_PERTURBATION,
        "gene_expression_identity_min_cells": GENE_EXPRESSION_IDENTITY_MIN_CELLS,
        "gene_activity_identity_min_cells": GENE_ACTIVITY_IDENTITY_MIN_CELLS,
        "expression_normalize_target_sum": EXPRESSION_NORMALIZE_TARGET_SUM,
    },
    name="value",
)

manifest_path = SUMMARY_DIR / "HT29_TReK_notebook06_run_manifest.tsv"
run_manifest.to_frame().to_csv(manifest_path, sep="\t")

print("Saved:", manifest_path)
display(run_manifest.to_frame())"""
    ),
    markdown(
        """## 14. Session info

The session-info output records package versions for reproducibility. It is mostly diagnostic; biological interpretation should rely on the saved summary and table outputs above.

How to use this section:

- Keep it with executed notebook outputs when sharing results.
- If a rerun changes behavior unexpectedly, compare package versions before assuming a biological difference.
- Warnings from this cell are usually package deprecation notes unless an import fails.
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
