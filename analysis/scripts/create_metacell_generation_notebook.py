#!/usr/bin/env python3
"""Create the HT29 TReK pyVIPER metacell generation notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path("analysis/notebooks/02_ht29_trek_metacell_generation_pyviper.ipynb")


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
        """# HT29 TReK pyVIPER metacell generation

This notebook follows `01_ht29_trek_matrix_initial_exploration.ipynb` and prepares representative metacells for downstream ARACNe/VIPER network generation.

Workflow:

1. Load the QC-filtered, gene-level perturbation AnnData written by notebook 01.
2. Confirm the count matrix, perturbation metadata, and grouping variables.
3. Build a pyVIPER working subset with a bounded number of cells per metacell group.
4. Run pyVIPER-style preprocessing on count data.
5. Estimate sparsity before metacell generation.
6. Compute PCA and pyVIPER correlation distance.
7. Generate representative metacells by timepoint or another configured group.
8. Inspect metacell matrices and diagnostics.
9. Export ARACNe-ready expression matrices with genes as rows and metacells as columns.

The default grouping creates separate metacell matrices for `1d` and `4d` cells. Set `METACELL_GROUPING = "all_cells"` if you want a pooled HT29 network input instead.
"""
    ),
    code(
        r"""from pathlib import Path
import re

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

import matplotlib.pyplot as plt
from matplotlib import rc_context

import pyviper

RANDOM_STATE = 42
np.random.seed(RANDOM_STATE)

DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data/HT29_TReK")

NOTEBOOK01_OUTDIR = DATA_ROOT / "analysis" / "initial_matrix_exploration"
OUTDIR = DATA_ROOT / "analysis" / "02_metacell_generation_pyviper"
ARACNE_OUTDIR = OUTDIR / "aracne_input"
METADATA_OUTDIR = OUTDIR / "metadata"

for path in [OUTDIR, ARACNE_OUTDIR, METADATA_OUTDIR]:
    path.mkdir(parents=True, exist_ok=True)

INPUT_H5AD_CANDIDATES = {
    "gene_level_perturbation": NOTEBOOK01_OUTDIR / "HT29_TReK_qc_gene_level_perturbation_cells.h5ad",
    "qc": NOTEBOOK01_OUTDIR / "HT29_TReK_qc_matrix_with_legacy_assignments.h5ad",
    "joined": NOTEBOOK01_OUTDIR / "HT29_TReK_joined_matrix_with_legacy_assignments.h5ad",
}

INPUT_MODE = "gene_level_perturbation"
INPUT_H5AD = INPUT_H5AD_CANDIDATES[INPUT_MODE]

print("Input mode:", INPUT_MODE)
print("Input AnnData:", INPUT_H5AD)
print("Input exists:", INPUT_H5AD.exists())
print("Output directory:", OUTDIR)
print("ARACNe input directory:", ARACNE_OUTDIR)"""
    ),
    markdown(
        """## 1. Load the notebook 01 AnnData output

The preferred input is `HT29_TReK_qc_gene_level_perturbation_cells.h5ad`, which contains QC-filtered cells assigned to a single guide or multiple guides targeting the same gene. If you want to use a broader working set, change `INPUT_MODE` above to `qc` or `joined` and rerun from the top.
"""
    ),
    code(
        r"""if not INPUT_H5AD.is_file():
    raise FileNotFoundError(
        f"Input AnnData not found: {INPUT_H5AD}\n"
        "Run notebook 01 with SAVE_H5AD=True, or update INPUT_H5AD."
    )

adata = ad.read_h5ad(INPUT_H5AD)
adata.var_names_make_unique()

print("Loaded AnnData:")
print(adata)

print("\nLayers:")
print(list(adata.layers.keys()))

print("\nFirst 10 var_names:")
print(adata.var_names[:10].tolist())

print("\nKey obs columns present:")
key_obs_cols = [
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
display(pd.Series({col: col in adata.obs.columns for col in key_obs_cols}, name="present"))"""
    ),
    markdown(
        """## 2. Confirm perturbation and timepoint composition

Metacells are intended to summarize cells that passed the QC and perturbation filters from notebook 01. These tables confirm the number of cells available per timepoint, assignment class, and silenced gene before any pyVIPER-specific downsampling.
"""
    ),
    code(
        r"""required_obs = {
    "timepoint",
    "legacy_assignment_status",
    "legacy_silenced_gene",
    "perturbation_assignment_class",
}

missing_obs = required_obs.difference(adata.obs.columns)
if missing_obs:
    raise ValueError(f"Input AnnData is missing required obs columns: {sorted(missing_obs)}")

adata.obs["timepoint"] = adata.obs["timepoint"].astype(str)
adata.obs["legacy_silenced_gene"] = adata.obs["legacy_silenced_gene"].astype("string").fillna("UNASSIGNED")
adata.obs["perturbation_assignment_class"] = adata.obs["perturbation_assignment_class"].astype(str)

timepoint_summary = (
    adata.obs
    .groupby(["timepoint", "perturbation_assignment_class"], observed=True)
    .size()
    .rename("n_cells")
    .reset_index()
    .sort_values(["timepoint", "n_cells"], ascending=[True, False])
)

display(timepoint_summary)

target_summary = (
    adata.obs
    .groupby(["timepoint", "legacy_silenced_gene"], observed=True)
    .size()
    .rename("n_cells")
    .reset_index()
    .sort_values(["timepoint", "n_cells"], ascending=[True, False])
)

display(target_summary.head(30))"""
    ),
    markdown(
        """## 3. Configure metacell groups and pyVIPER working subset

`pyviper.pp.corr_distance()` creates a pairwise cell-cell distance matrix, so memory grows with the square of the number of cells. The HT29 TReK matrix is much larger than the template patient subset, so this notebook defaults to a reproducible cap per metacell group before computing distances.

Raise `MAX_CELLS_PER_METACELL_GROUP` for a production run if the cluster node has enough memory. Lower it for a quick smoke test.
"""
    ),
    code(
        r"""METACELL_GROUPING = "timepoint"  # Options: "timepoint", "all_cells", or any obs column name.
METACELL_GROUP_COL = "metacell_group"

MAX_CELLS_PER_METACELL_GROUP = 5_000
MIN_CELLS_PER_METACELL_GROUP = 200

VALID_PERTURBATION_CLASSES = {"SINGLE_GUIDE", "MULTI_GUIDE_SAME_GENE"}
RESTRICT_TO_GENE_LEVEL_PERTURBATION_CELLS = True

adata_work = adata.copy()

if RESTRICT_TO_GENE_LEVEL_PERTURBATION_CELLS:
    keep_mask = adata_work.obs["perturbation_assignment_class"].isin(VALID_PERTURBATION_CLASSES)
    adata_work = adata_work[keep_mask].copy()

if METACELL_GROUPING == "timepoint":
    adata_work.obs[METACELL_GROUP_COL] = adata_work.obs["timepoint"].astype(str)
elif METACELL_GROUPING == "all_cells":
    adata_work.obs[METACELL_GROUP_COL] = "HT29_TReK_all"
elif METACELL_GROUPING in adata_work.obs.columns:
    adata_work.obs[METACELL_GROUP_COL] = adata_work.obs[METACELL_GROUPING].astype(str)
else:
    raise ValueError(
        f"METACELL_GROUPING={METACELL_GROUPING!r} is not supported and is not an obs column."
    )

group_sizes = (
    adata_work.obs
    .groupby(METACELL_GROUP_COL, observed=True)
    .size()
    .rename("n_cells_available")
    .reset_index()
    .sort_values("n_cells_available", ascending=False)
)

display(group_sizes)

small_groups = group_sizes.loc[
    group_sizes["n_cells_available"] < MIN_CELLS_PER_METACELL_GROUP,
    METACELL_GROUP_COL,
].tolist()

if small_groups:
    print("Groups below MIN_CELLS_PER_METACELL_GROUP and excluded:", small_groups)
    adata_work = adata_work[~adata_work.obs[METACELL_GROUP_COL].isin(small_groups)].copy()

selected_obs_names = []

for group_name, group_obs in adata_work.obs.groupby(METACELL_GROUP_COL, observed=True):
    if group_obs.shape[0] <= MAX_CELLS_PER_METACELL_GROUP:
        selected_obs_names.extend(group_obs.index.tolist())
    else:
        selected = group_obs.sample(
            n=MAX_CELLS_PER_METACELL_GROUP,
            random_state=RANDOM_STATE,
        )
        selected_obs_names.extend(selected.index.tolist())

adata_metacell_input = adata_work[selected_obs_names].copy()

downsample_summary = (
    adata_metacell_input.obs
    .groupby(METACELL_GROUP_COL, observed=True)
    .size()
    .rename("n_cells_selected")
    .reset_index()
    .merge(group_sizes, on=METACELL_GROUP_COL, how="left")
    .assign(selection_fraction=lambda x: x["n_cells_selected"] / x["n_cells_available"])
)

estimated_corr_distance_gb = (adata_metacell_input.n_obs ** 2 * 8) / (1024 ** 3)

display(downsample_summary)
print(f"Selected cells for pyVIPER: {adata_metacell_input.n_obs:,}")
print(f"Estimated dense pairwise distance size: {estimated_corr_distance_gb:.2f} GB")"""
    ),
    markdown(
        """## 4. Prepare count data and run pyVIPER-style preprocessing

This follows the template notebook but keeps the preprocessing anchored to UMI/count-like data. Raw counts are stored in `.layers["counts"]` and `.raw` before normalization, log transformation, highly variable gene selection, scaling, and PCA.
"""
    ),
    code(
        r"""MIN_GENES = 200
MIN_COUNTS_PER_GENE = 10
NORMALIZED_TARGET_SUM = 1e4
N_TOP_GENES = 3_000
N_PCS = 50

if "counts" in adata_metacell_input.layers:
    adata_metacell_input.X = adata_metacell_input.layers["counts"].copy()
    print("Using adata_metacell_input.layers['counts'] as raw input matrix.")
else:
    adata_metacell_input.layers["counts"] = adata_metacell_input.X.copy()
    print("No counts layer found. Treating current X as the raw input matrix.")

adata_metacell_input.var["mt"] = adata_metacell_input.var_names.str.upper().str.startswith("MT-")

sc.pp.calculate_qc_metrics(
    adata_metacell_input,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True,
)

print("Initial pyVIPER input shape:")
print(adata_metacell_input.shape)

sc.pp.filter_cells(adata_metacell_input, min_genes=MIN_GENES)
sc.pp.filter_genes(adata_metacell_input, min_counts=MIN_COUNTS_PER_GENE)

adata_metacell_input.layers["counts"] = adata_metacell_input.X.copy()
adata_metacell_input.raw = adata_metacell_input.copy()

print("\nShape after pyVIPER-style count filters:")
print(adata_metacell_input.shape)

sc.pp.normalize_total(
    adata_metacell_input,
    target_sum=NORMALIZED_TARGET_SUM,
    inplace=True,
)
sc.pp.log1p(adata_metacell_input)

hvg_batch_key = "timepoint" if "timepoint" in adata_metacell_input.obs.columns else None

sc.pp.highly_variable_genes(
    adata_metacell_input,
    flavor="seurat",
    n_top_genes=min(N_TOP_GENES, adata_metacell_input.n_vars),
    batch_key=hvg_batch_key,
    inplace=True,
)

print("Highly variable genes:")
print(int(adata_metacell_input.var["highly_variable"].sum()))"""
    ),
    markdown(
        """## 5. Estimate sparsity before metacell generation

This quantifies dropout in the selected single-cell working set. After metacell generation, the same calculation is repeated on the exported metacell profiles.
"""
    ),
    code(
        r"""def matrix_sparsity(X) -> float:
    if sparse.issparse(X):
        return 1 - (X.nnz / (X.shape[0] * X.shape[1]))
    return float(np.mean(X == 0))


sparsity_records = []

for group_name, obs_group in adata_metacell_input.obs.groupby(METACELL_GROUP_COL, observed=True):
    group_adata = adata_metacell_input[obs_group.index, :]
    X_counts = group_adata.layers["counts"] if "counts" in group_adata.layers else group_adata.X
    sparsity_records.append(
        {
            "metacell_group": group_name,
            "profile_type": "single_cell_input",
            "n_profiles": group_adata.n_obs,
            "n_genes": group_adata.n_vars,
            "sparsity_percent": 100 * matrix_sparsity(X_counts),
            "median_umi_depth": float(np.median(np.asarray(X_counts.sum(axis=1)).ravel())),
        }
    )

single_cell_sparsity = pd.DataFrame(sparsity_records).sort_values("n_profiles", ascending=False)
single_cell_sparsity"""
    ),
    markdown(
        """## 6. Compute PCA and pyVIPER correlation distance

PCA is computed on the highly variable genes, then copied back onto the full gene-filtered object. pyVIPER uses that PCA representation to calculate the correlation-distance matrix required by representative metacell generation.
"""
    ),
    code(
        r"""adata_pca = adata_metacell_input[:, adata_metacell_input.var["highly_variable"]].copy()

sc.pp.scale(
    adata_pca,
    zero_center=False,
    max_value=10,
)

n_pcs = min(N_PCS, adata_pca.n_obs - 1, adata_pca.n_vars - 1)
if n_pcs < 2:
    raise ValueError(f"Need at least 2 PCs, but calculated n_pcs={n_pcs}")

sc.tl.pca(
    adata_pca,
    n_comps=n_pcs,
    svd_solver="arpack",
    random_state=RANDOM_STATE,
)

adata_metacell_input.obsm["X_pca"] = adata_pca.obsm["X_pca"].copy()

print("PCA embedding shape:")
print(adata_metacell_input.obsm["X_pca"].shape)"""
    ),
    code(
        r"""pyviper.pp.corr_distance(adata_metacell_input)

print("Embeddings in obsm:")
print(list(adata_metacell_input.obsm.keys()))

print("\nPairwise matrices in obsp:")
print(list(adata_metacell_input.obsp.keys()))

if "corr_dist" in adata_metacell_input.obsp:
    print("\nCorrelation-distance matrix shape:")
    print(adata_metacell_input.obsp["corr_dist"].shape)
else:
    raise ValueError("'corr_dist' was not found in adata_metacell_input.obsp")"""
    ),
    markdown(
        """## 7. Generate representative metacells with pyVIPER

Metacells are generated within `METACELL_GROUP_COL`, which defaults to timepoint. This prevents `1d` and `4d` cells from being aggregated together while still producing one ARACNe-ready matrix per timepoint.
"""
    ),
    code(
        r"""N_METACELLS_PER_GROUP = 400
MIN_MEDIAN_DEPTH = 250_000
CLUSTERS_SLOT = METACELL_GROUP_COL
METACELL_KEY = "ht29_trek_metacells"

required_slots = {
    "PCA embedding": "X_pca" in adata_metacell_input.obsm,
    "correlation distance": "corr_dist" in adata_metacell_input.obsp,
    "cluster annotation": CLUSTERS_SLOT in adata_metacell_input.obs.columns,
}

for slot_name, slot_exists in required_slots.items():
    if not slot_exists:
        raise ValueError(f"Missing required input for metacell generation: {slot_name}")

print("Metacell generation parameters:")
print(f"N_METACELLS_PER_GROUP: {N_METACELLS_PER_GROUP}")
print(f"MIN_MEDIAN_DEPTH: {MIN_MEDIAN_DEPTH}")
print(f"CLUSTERS_SLOT: {CLUSTERS_SLOT}")
print(f"METACELL_KEY: {METACELL_KEY}")

pyviper.pp.repr_metacells(
    adata_metacell_input,
    counts=None,
    pca_slot="X_pca",
    dist_slot="corr_dist",
    size=N_METACELLS_PER_GROUP,
    min_median_depth=MIN_MEDIAN_DEPTH,
    clusters_slot=CLUSTERS_SLOT,
    key_added=METACELL_KEY,
)

print("Metacell generation complete.")"""
    ),
    markdown(
        """## 8. Inspect generated metacell matrices

pyVIPER stores each generated metacell matrix in `adata_metacell_input.uns` using `METACELL_KEY` as a prefix. Matrix rows are metacells and columns are genes.
"""
    ),
    code(
        r"""METACELL_PREFIX = f"{METACELL_KEY}_"


def safe_label(value: str) -> str:
    value = str(value)
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())
    value = re.sub(r"_+", "_", value).strip("_")
    return value or "group"


def looks_like_metacell_matrix(value) -> bool:
    if not isinstance(value, pd.DataFrame):
        return False
    if value.shape[0] == 0 or value.shape[1] == 0:
        return False
    overlap = pd.Index(value.columns.astype(str)).intersection(adata_metacell_input.var_names.astype(str))
    return len(overlap) >= min(100, max(1, value.shape[1] // 2))


metacell_matrix_keys = sorted(
    key for key, value in adata_metacell_input.uns.items()
    if key.startswith(METACELL_PREFIX) and looks_like_metacell_matrix(value)
)

if len(metacell_matrix_keys) == 0:
    raise ValueError(f"No metacell matrices found with prefix: {METACELL_PREFIX}")

uns_summary = pd.DataFrame(
    [
        {
            "key": key,
            "type": type(adata_metacell_input.uns[key]).__name__,
            "shape": getattr(adata_metacell_input.uns[key], "shape", None),
        }
        for key in sorted(adata_metacell_input.uns.keys())
        if key.startswith(METACELL_PREFIX)
    ]
)

display(uns_summary)

for key in metacell_matrix_keys:
    print(f"{key}: {adata_metacell_input.uns[key].shape}")

first_key = metacell_matrix_keys[0]
print(f"\nPreviewing: {first_key}")
display(adata_metacell_input.uns[first_key].iloc[:5, :5])"""
    ),
    markdown(
        """## 9. Combine metacells and compare sparsity

This creates a single AnnData object containing all generated metacells. It also compares metacell sparsity and UMI depth with the single-cell input selected above.
"""
    ),
    code(
        r"""metacell_dfs = []
metadata_records = []
metacell_gene_index = pd.Index(adata_metacell_input.var_names.astype(str))

for key in metacell_matrix_keys:
    group_name = key.replace(METACELL_PREFIX, "", 1)
    group_label = safe_label(group_name)
    mc = adata_metacell_input.uns[key].copy()
    mc = mc.loc[:, mc.columns.astype(str).isin(metacell_gene_index)]

    original_index = mc.index.astype(str)
    mc.index = [f"{group_label}_metacell_{idx}" for idx in original_index]

    metacell_dfs.append(mc)

    for metacell_id, original_id in zip(mc.index, original_index):
        metadata_records.append(
            {
                "metacell_id": metacell_id,
                "metacell_group": group_name,
                "source_uns_key": key,
                "pyviper_metacell_id": original_id,
                "profile_type": "metacell",
            }
        )

metacell_expr = pd.concat(metacell_dfs, axis=0)
metacell_obs = pd.DataFrame(metadata_records).set_index("metacell_id")

if metacell_expr.index.duplicated().any():
    duplicated_ids = metacell_expr.index[metacell_expr.index.duplicated()].tolist()[:5]
    raise ValueError(f"Duplicated metacell IDs found: {duplicated_ids}")

if metacell_expr.columns.duplicated().any():
    duplicated_genes = metacell_expr.columns[metacell_expr.columns.duplicated()].tolist()[:5]
    raise ValueError(f"Duplicated gene columns found: {duplicated_genes}")

if metacell_expr.isna().to_numpy().any():
    raise ValueError("Combined metacell expression matrix contains missing values.")

if METACELL_GROUPING == "timepoint":
    metacell_obs["timepoint"] = metacell_obs["metacell_group"].astype(str)
else:
    metacell_obs["timepoint"] = "pooled_or_custom"

adata_metacells = ad.AnnData(
    X=metacell_expr.to_numpy(dtype=np.float32),
    obs=metacell_obs.copy(),
    var=pd.DataFrame(index=metacell_expr.columns.astype(str)),
)
adata_metacells.var_names_make_unique()
adata_metacells.layers["counts"] = adata_metacells.X.copy()

print("Combined metacell AnnData:")
print(adata_metacells)

display(adata_metacells.obs.head())"""
    ),
    code(
        r"""metacell_sparsity_records = []

for group_name, obs_group in adata_metacells.obs.groupby("metacell_group", observed=True):
    group_adata = adata_metacells[obs_group.index, :]
    X_counts = group_adata.layers["counts"]
    metacell_sparsity_records.append(
        {
            "metacell_group": group_name,
            "profile_type": "metacell",
            "n_profiles": group_adata.n_obs,
            "n_genes": group_adata.n_vars,
            "sparsity_percent": 100 * matrix_sparsity(X_counts),
            "median_umi_depth": float(np.median(np.asarray(X_counts.sum(axis=1)).ravel())),
        }
    )

metacell_sparsity = pd.DataFrame(metacell_sparsity_records)

sparsity_comparison = pd.concat(
    [single_cell_sparsity, metacell_sparsity],
    ignore_index=True,
).sort_values(["metacell_group", "profile_type"])

sparsity_comparison"""
    ),
    markdown(
        """## 10. Metacell embedding diagnostic

This lightweight plot checks whether metacells separate by the configured group. It uses metacell profiles only, which keeps the diagnostic fast even when the single-cell working set is large.
"""
    ),
    code(
        r"""adata_metacells_plot = adata_metacells.copy()

sc.pp.normalize_total(adata_metacells_plot, target_sum=NORMALIZED_TARGET_SUM, inplace=True)
sc.pp.log1p(adata_metacells_plot)
sc.pp.highly_variable_genes(
    adata_metacells_plot,
    flavor="seurat",
    n_top_genes=min(N_TOP_GENES, adata_metacells_plot.n_vars),
    inplace=True,
)

adata_metacells_plot = adata_metacells_plot[:, adata_metacells_plot.var["highly_variable"]].copy()
sc.pp.scale(adata_metacells_plot, zero_center=False, max_value=10)

n_pcs_plot = min(30, adata_metacells_plot.n_obs - 1, adata_metacells_plot.n_vars - 1)
n_neighbors_plot = min(15, max(2, adata_metacells_plot.n_obs - 1))

if n_pcs_plot >= 2:
    sc.tl.pca(adata_metacells_plot, n_comps=n_pcs_plot, svd_solver="arpack", random_state=RANDOM_STATE)
    sc.pp.neighbors(adata_metacells_plot, n_neighbors=n_neighbors_plot, n_pcs=n_pcs_plot, random_state=RANDOM_STATE)
    sc.tl.umap(adata_metacells_plot, random_state=RANDOM_STATE)

    with rc_context({"figure.figsize": (5, 4)}):
        sc.pl.umap(
            adata_metacells_plot,
            color=["metacell_group", "timepoint"],
            wspace=0.35,
        )
else:
    print("Skipping metacell UMAP because there are too few profiles or genes.")"""
    ),
    markdown(
        """## 11. Optional single-cell versus metacell comparison

This diagnostic samples single cells from the same working set and embeds them with the generated metacells. It is useful for a sanity check, but it can be skipped if you only need ARACNe input matrices.
"""
    ),
    code(
        r"""RUN_SINGLE_CELL_COMPARISON = True
MAX_SINGLE_CELLS_FOR_COMPARISON = 10_000

if RUN_SINGLE_CELL_COMPARISON:
    shared_genes = adata_metacell_input.var_names.intersection(adata_metacells.var_names)

    if adata_metacell_input.n_obs > MAX_SINGLE_CELLS_FOR_COMPARISON:
        sampled_cells = (
            adata_metacell_input.obs
            .sample(n=MAX_SINGLE_CELLS_FOR_COMPARISON, random_state=RANDOM_STATE)
            .index
        )
    else:
        sampled_cells = adata_metacell_input.obs_names

    adata_cells_compare = adata_metacell_input[sampled_cells, shared_genes].copy()
    adata_cells_compare.X = adata_cells_compare.layers["counts"].copy()
    adata_cells_compare.obs["profile_type"] = "single_cell"

    adata_metacells_compare = adata_metacells[:, shared_genes].copy()
    adata_metacells_compare.obs["profile_type"] = "metacell"

    adata_compare = ad.concat(
        {
            "single_cell": adata_cells_compare,
            "metacell": adata_metacells_compare,
        },
        label="profile_type_from_concat",
        index_unique="-",
        join="inner",
    )

    sc.pp.normalize_total(adata_compare, target_sum=NORMALIZED_TARGET_SUM, inplace=True)
    sc.pp.log1p(adata_compare)
    sc.pp.highly_variable_genes(
        adata_compare,
        flavor="seurat",
        n_top_genes=min(N_TOP_GENES, adata_compare.n_vars),
        inplace=True,
    )
    adata_compare = adata_compare[:, adata_compare.var["highly_variable"]].copy()
    sc.pp.scale(adata_compare, zero_center=False, max_value=10)

    n_pcs_compare = min(30, adata_compare.n_obs - 1, adata_compare.n_vars - 1)
    n_neighbors_compare = min(15, max(2, adata_compare.n_obs - 1))

    sc.tl.pca(adata_compare, n_comps=n_pcs_compare, svd_solver="arpack", random_state=RANDOM_STATE)
    sc.pp.neighbors(
        adata_compare,
        n_neighbors=n_neighbors_compare,
        n_pcs=n_pcs_compare,
        random_state=RANDOM_STATE,
    )
    sc.tl.umap(adata_compare, random_state=RANDOM_STATE)

    sc.pl.umap(
        adata_compare,
        color=["profile_type", METACELL_GROUP_COL],
        wspace=0.35,
    )
else:
    print("Skipping single-cell versus metacell comparison.")"""
    ),
    markdown(
        """## 12. Export metacell matrices for ARACNe3

ARACNe expects expression matrices with genes as rows and samples as columns. pyVIPER stores metacell matrices as metacells by genes, so each matrix is transposed before export.
"""
    ),
    code(
        r"""export_records = []

for key in metacell_matrix_keys:
    group_name = key.replace(METACELL_PREFIX, "", 1)
    group_label = safe_label(group_name)
    mc_df = adata_metacell_input.uns[key].copy()
    mc_df = mc_df.loc[:, mc_df.columns.astype(str).isin(metacell_gene_index)]

    original_index = mc_df.index.astype(str)
    mc_df.index = [f"{group_label}_metacell_{idx}" for idx in original_index]

    aracne_df = mc_df.T
    outfile = ARACNE_OUTDIR / f"HT29_TReK_{group_label}_metacells.tsv"

    aracne_df.to_csv(outfile, sep="\t", index=True, header=True)

    export_records.append(
        {
            "metacell_group": group_name,
            "safe_group": group_label,
            "source_uns_key": key,
            "output_tsv": str(outfile),
            "n_genes": aracne_df.shape[0],
            "n_metacells": aracne_df.shape[1],
        }
    )

combined_outfile = ARACNE_OUTDIR / "HT29_TReK_all_exported_metacells.tsv"
metacell_expr.T.to_csv(combined_outfile, sep="\t", index=True, header=True)

metadata_outfile = METADATA_OUTDIR / "HT29_TReK_metacell_metadata.tsv"
metacell_obs.to_csv(metadata_outfile, sep="\t", index=True)

sparsity_outfile = METADATA_OUTDIR / "HT29_TReK_metacell_sparsity_comparison.tsv"
sparsity_comparison.to_csv(sparsity_outfile, sep="\t", index=False)

export_records.append(
    {
        "metacell_group": "all_exported",
        "safe_group": "all_exported",
        "source_uns_key": "combined_metacell_expr",
        "output_tsv": str(combined_outfile),
        "n_genes": metacell_expr.shape[1],
        "n_metacells": metacell_expr.shape[0],
    }
)

export_summary = pd.DataFrame(export_records)

print(f"Saved metadata: {metadata_outfile}")
print(f"Saved sparsity comparison: {sparsity_outfile}")
display(export_summary)"""
    ),
    code(
        r"""# Validate one exported matrix orientation without loading every file fully.

first_export = Path(export_summary.loc[0, "output_tsv"])
test_df = pd.read_csv(first_export, sep="\t", index_col=0, nrows=5)

print("Preview file:", first_export)
print("Preview shape with first 5 genes:", test_df.shape)
display(test_df.iloc[:, :5])"""
    ),
    markdown(
        """## 13. Session info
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
