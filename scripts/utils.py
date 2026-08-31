"""Shared utilities for HT29 TReK analysis notebooks."""

import gc

import anndata as ad
import numpy as np
import pandas as pd
import pyviper
import scanpy as sc
from scipy import sparse


def matrix_sparsity(matrix):
    """Return the fraction of zero entries in a matrix."""
    if sparse.issparse(matrix):
        return 1 - matrix.nnz / (matrix.shape[0] * matrix.shape[1])
    return float(np.mean(np.asarray(matrix) == 0))


def summarize_metacell_qc(
    source_by_metacell,
    raw_source,
    metacell_qc,
    target_sum,
):
    """Return depth, sparsity, and profile-similarity QC metrics."""
    normalized = source_by_metacell.astype(float)
    normalized = normalized.divide(normalized.sum(axis=0), axis=1)
    normalized = np.log1p(normalized * target_sum)
    correlations = normalized.corr().to_numpy()
    pairwise = correlations[np.triu_indices_from(correlations, k=1)]

    return {
        "minimum_umi_depth": float(metacell_qc["linear_umi_depth"].min()),
        "median_umi_depth": float(metacell_qc["linear_umi_depth"].median()),
        "single_cell_sparsity_percent": 100 * matrix_sparsity(raw_source),
        "metacell_sparsity_percent": 100 * matrix_sparsity(
            source_by_metacell
        ),
        "median_pairwise_correlation": float(np.median(pairwise)),
        "p99_pairwise_correlation": float(np.quantile(pairwise, 0.99)),
    }


def prepare_metacell_neighborhoods(
    adata,
    group_column,
    group_value,
    max_source_cells,
    min_source_cells,
    target_sum,
    min_total_linear_cp10k_per_gene,
    n_top_genes,
    n_pcs,
    random_seed,
):
    """Prepare logged PCA neighborhoods while preserving aligned raw UMIs."""
    # Bound the quadratic distance calculation with reproducible sampling.
    obs_names = adata.obs_names[adata.obs[group_column].eq(group_value)]
    if len(obs_names) > max_source_cells:
        selected = (
            adata.obs.loc[obs_names]
            .sample(n=max_source_cells, random_state=random_seed)
            .index
        )
    else:
        selected = obs_names

    working = adata[selected].copy()
    working.layers["raw_counts"] = working.X.copy()

    # Use linear CP10K only to remove genes with negligible total signal.
    sc.pp.normalize_total(working, target_sum=target_sum)
    sc.pp.filter_genes(
        working,
        min_counts=min_total_linear_cp10k_per_gene,
    )
    if working.n_obs < min_source_cells or working.n_vars < 2:
        raise ValueError(
            f"{group_value}: insufficient cells or genes after filtering."
        )

    # pyVIPER reads these aligned raw UMIs during metacell aggregation.
    working.raw = ad.AnnData(
        X=working.layers["raw_counts"].copy(),
        obs=working.obs.copy(),
        var=working.var.copy(),
    )
    del working.layers["raw_counts"]

    # Logged CP10K and highly variable genes define neighborhoods only.
    working.uns.pop("log1p", None)
    sc.pp.log1p(working)
    sc.pp.highly_variable_genes(
        working,
        flavor="seurat",
        n_top_genes=min(n_top_genes, working.n_vars),
    )
    pca_adata = ad.AnnData(
        X=working[:, working.var["highly_variable"]].X.copy()
    )
    sc.pp.scale(pca_adata, zero_center=False, max_value=10)
    available_pcs = min(n_pcs, pca_adata.n_obs - 1, pca_adata.n_vars - 1)
    if available_pcs < 2:
        raise ValueError(f"{group_value}: fewer than two PCA components available.")
    sc.tl.pca(
        pca_adata,
        n_comps=available_pcs,
        svd_solver="arpack",
        random_state=random_seed,
    )
    working.obsm["X_pca"] = pca_adata.obsm["X_pca"].copy()
    del pca_adata
    gc.collect()
    return working


def _run_representative_metacells(
    working,
    n_metacells,
    min_umi_depth,
    random_seed,
    n_jobs,
    cells_per_metacell=None,
):
    """Run pyVIPER with either its depth estimate or a fixed cell count."""
    use_depth_target = cells_per_metacell is None
    working.uns.pop("metacells", None)
    pyviper.pp.repr_metacells(
        working,
        counts=None,
        pca_slot="X_pca",
        dist_slot="corr_dist",
        size=n_metacells,
        n_cells_per_metacell=cells_per_metacell,
        min_median_depth=(min_umi_depth if use_depth_target else None),
        clusters_slot=None,
        key_added="metacells",
        seed=random_seed,
        njobs=n_jobs,
    )


def make_representative_metacells(
    working,
    context_label,
    n_metacells,
    min_umi_depth,
    min_cells_per_metacell,
    max_cells_per_metacell,
    random_seed,
    n_jobs,
):
    """Aggregate metacells and require every realized profile to pass depth QC."""
    pyviper.pp.corr_distance(working)
    _run_representative_metacells(
        working,
        n_metacells,
        min_umi_depth,
        random_seed,
        n_jobs,
    )

    inferred_cells = int(
        working.uns["metacells"].attrs["n_cells_per_metacell"]
    )
    cells_per_metacell = max(inferred_cells, min_cells_per_metacell)
    if cells_per_metacell != inferred_cells:
        _run_representative_metacells(
            working,
            n_metacells,
            min_umi_depth,
            random_seed,
            n_jobs,
            cells_per_metacell,
        )

    # Increase neighborhood size until the least-deep metacell passes.
    while True:
        metacell_linear = working.uns["metacells"].copy()
        final_cells = int(
            metacell_linear.attrs["n_cells_per_metacell"]
        )
        depths = metacell_linear.sum(axis=1).to_numpy(dtype=float)
        minimum_depth = float(depths.min())
        if minimum_depth >= min_umi_depth:
            break

        next_cells = max(
            final_cells + 1,
            int(np.ceil(final_cells * min_umi_depth / minimum_depth)),
        )
        if next_cells > max_cells_per_metacell:
            raise ValueError(
                f"{context_label}: requires more than "
                f"{max_cells_per_metacell} cells per metacell to make every "
                f"profile reach {min_umi_depth:,} UMIs."
            )

        print(
            f"    Minimum depth {minimum_depth:,.0f}; increasing cells "
            f"per metacell {final_cells} -> {next_cells}"
        )
        _run_representative_metacells(
            working,
            n_metacells,
            min_umi_depth,
            random_seed,
            n_jobs,
            next_cells,
        )

    if len(metacell_linear) != n_metacells:
        raise ValueError(
            f"{context_label}: expected {n_metacells} metacells; "
            f"found {len(metacell_linear)}."
        )

    metacell_ids = [
        f"{context_label}_MC{i + 1:03d}" for i in range(n_metacells)
    ]
    metacell_linear.index = pd.Index(metacell_ids, name="metacell_id")
    source_by_metacell = metacell_linear.T
    source_by_metacell.index = pd.Index(
        source_by_metacell.index.astype(str),
        name="gene",
    )

    values = source_by_metacell.to_numpy()
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError(f"{context_label}: metacells contain invalid values.")

    metacell_qc = pd.DataFrame(
        {
            "timepoint": context_label,
            "linear_umi_depth": source_by_metacell.sum(axis=0),
            "detected_genes": (source_by_metacell > 0).sum(axis=0),
            "cells_per_metacell": final_cells,
        },
        index=source_by_metacell.columns,
    )
    metacell_qc.index.name = "metacell_id"
    if metacell_qc["linear_umi_depth"].min() < min_umi_depth:
        raise ValueError(f"{context_label}: at least one metacell failed depth QC.")

    attributes = {
        f"pyviper_{key}": value
        for key, value in metacell_linear.attrs.items()
    }
    attributes["depth_inferred_n_cells_per_metacell"] = inferred_cells
    return source_by_metacell, metacell_qc, attributes
