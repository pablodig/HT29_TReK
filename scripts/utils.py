"""Shared utilities for HT29 TReK analysis notebooks."""

import gc

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import pyviper
import scanpy as sc
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
from scipy import sparse


def matrix_sparsity(matrix):
    """Return the fraction of zero entries in a matrix."""
    if sparse.issparse(matrix):
        return 1 - matrix.nnz / (matrix.shape[0] * matrix.shape[1])
    return float(np.mean(np.asarray(matrix) == 0))


def to_dense(matrix):
    """Return a sparse or dense matrix as a NumPy array."""
    if sparse.issparse(matrix):
        matrix = matrix.toarray()
    return np.asarray(matrix)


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


def _evenly_spaced_positions(labels):
    """Map ordered labels to stable vertical positions."""
    if len(labels) == 1:
        return {labels[0]: 0.5}
    values = np.linspace(0.97, 0.03, len(labels))
    return dict(zip(labels, values, strict=False))


def cancer_panel_coverage(panels, expression_genes, activity_genes,
                          min_members=3, min_fraction=0.5):
    """Audit common expression/activity coverage before retaining cancer panels."""
    expression_genes, activity_genes = set(expression_genes), set(activity_genes)
    records, summaries, retained = [], [], {}
    for panel, genes in panels.items():
        present = [gene for gene in genes
                   if gene in expression_genes and gene in activity_genes]
        eligible = (len(present) >= min_members
                    and len(present) / len(genes) >= min_fraction)
        summaries.append({
            "panel": panel, "n_requested": len(genes), "n_present": len(present),
            "n_dropped": len(genes) - len(present), "eligible": eligible,
            "present": ",".join(present),
            "missing": ",".join(gene for gene in genes if gene not in present),
        })
        for gene in genes:
            records.append({
                "panel": panel, "gene": gene,
                "in_expression_signature": gene in expression_genes,
                "in_viper_activity": gene in activity_genes,
                "represented_in_both": gene in present,
                "panel_eligible": eligible,
                "used_in_network": eligible and gene in present,
            })
        if eligible:
            retained[panel] = present
    return pd.DataFrame(records), pd.DataFrame(summaries), retained


def build_grouped_pathway_effects(
    pathway_effects,
    cohort_membership,
    group_col,
    target_col,
    timepoint_col,
    pathway_order,
):
    """Return paired pathway effects and node metadata for named target groups."""
    membership = cohort_membership[[target_col, group_col]].drop_duplicates()
    cohort_effects = pathway_effects.merge(
        membership,
        on=target_col,
        how="inner",
        validate="many_to_one",
    )

    # Choose one pathway endpoint using both timepoints, then keep it fixed.
    endpoint_scores = (
        cohort_effects.groupby(
            [group_col, "pathway", target_col, "pathway_gene"],
            observed=True,
        )["abs_viper_activity"]
        .max()
        .rename("max_abs_viper_activity_across_time")
        .reset_index()
    )
    selected_endpoints = (
        endpoint_scores.sort_values(
            [group_col, "pathway", target_col,
             "max_abs_viper_activity_across_time", "pathway_gene"],
            ascending=[True, True, True, False, True],
        )
        .groupby(
            [group_col, "pathway", target_col],
            observed=True,
            group_keys=False,
        )
        .head(1)
    )
    edges = cohort_effects.merge(
        selected_endpoints,
        on=[group_col, "pathway", target_col, "pathway_gene"],
        how="inner",
        validate="many_to_one",
    )

    # Assign each target to the pathway containing its strongest paired effect.
    pathway_rank = {pathway: rank for rank, pathway in enumerate(pathway_order)}
    display_assignments = selected_endpoints.copy()
    display_assignments["_pathway_order"] = display_assignments["pathway"].map(
        pathway_rank
    )
    display_assignments = (
        display_assignments.sort_values(
            [group_col, target_col, "max_abs_viper_activity_across_time",
             "_pathway_order"],
            ascending=[True, True, False, True],
        )
        .drop_duplicates([group_col, target_col], keep="first")
        .rename(columns={"pathway": "display_pathway"})
    )
    display_assignments = display_assignments.sort_values(
        [group_col, "_pathway_order", target_col]
    )
    display_assignments["pathway_rank"] = (
        display_assignments.groupby(
            [group_col, "display_pathway"], observed=True
        ).cumcount()
        + 1
    )

    # Keep one source node per target and timepoint in each group.
    metadata_columns = [
        group_col,
        timepoint_col,
        target_col,
        "n_guides",
        "source_self_expression_log2fc",
        "source_self_viper_activity",
    ]
    perturbations = cohort_effects[metadata_columns].drop_duplicates(
        [group_col, timepoint_col, target_col]
    )
    perturbations = perturbations.merge(
        display_assignments[
            [group_col, target_col, "display_pathway", "pathway_rank"]
        ],
        on=[group_col, target_col],
        how="left",
        validate="many_to_one",
    )
    perturbations["_pathway_order"] = perturbations["display_pathway"].map(
        pathway_rank
    )
    perturbations = (
        perturbations.sort_values(
            [group_col, timepoint_col, "_pathway_order", "pathway_rank"]
        )
        .drop(columns="_pathway_order")
        .reset_index(drop=True)
    )
    perturbations["perturbation_rank"] = (
        perturbations.groupby([group_col, timepoint_col], observed=True).cumcount()
        + 1
    )
    return edges, perturbations, selected_endpoints


def plot_turnover_effect_heatmap(
    effects,
    pathway_genes,
    pathway_colors,
    group_colors,
    group_order,
    timepoint_order,
    group_col,
    target_col,
    timepoint_col,
    collection_label="pathway",
):
    """Plot all perturbation-by-protein VIPER responses at both timepoints."""
    gene_order = [gene for genes in pathway_genes.values() for gene in genes]
    pathway_rank = {
        pathway: rank for rank, pathway in enumerate(pathway_genes)
    }
    group_rank = {group: rank for rank, group in enumerate(group_order)}

    # Sort targets within each group by their strongest pathway at the last timepoint.
    final_effects = effects.loc[
        effects[timepoint_col] == timepoint_order[-1]
    ].copy()
    final_effects["_absolute_activity"] = final_effects["viper_activity"].abs()
    target_scores = (
        final_effects.groupby(
            [group_col, target_col, "pathway"], observed=True
        )["_absolute_activity"]
        .mean()
        .rename("mean_absolute_activity")
        .reset_index()
    )
    target_scores["_pathway_rank"] = target_scores["pathway"].map(pathway_rank)
    target_scores = (
        target_scores.sort_values(
            [group_col, target_col, "mean_absolute_activity", "_pathway_rank"],
            ascending=[True, True, False, True],
        )
        .drop_duplicates([group_col, target_col])
    )
    target_scores["_group_rank"] = target_scores[group_col].map(group_rank)
    target_scores = target_scores.sort_values(
        ["_group_rank", "_pathway_rank", "mean_absolute_activity", target_col],
        ascending=[True, True, False, True],
    )
    target_order = target_scores[target_col].tolist()
    target_groups = target_scores.set_index(target_col)[group_col]

    # Align both timepoints to identical row and pathway-protein orders.
    column_order = [
        (timepoint, gene)
        for timepoint in timepoint_order
        for gene in gene_order
    ]
    matrix = effects.pivot(
        index=target_col,
        columns=[timepoint_col, "pathway_gene"],
        values="viper_activity",
    ).reindex(
        index=target_order,
        columns=pd.MultiIndex.from_tuples(column_order),
    )
    values = matrix.to_numpy(dtype=float)
    activity_limit = float(np.nanmax(np.abs(values)))
    if not np.isfinite(activity_limit) or activity_limit == 0:
        activity_limit = 1.0

    figure_width = max(20, 0.26 * matrix.shape[1])
    figure_height = max(18, 0.18 * matrix.shape[0])
    fig, ax = plt.subplots(figsize=(figure_width, figure_height))
    image = ax.imshow(
        np.ma.masked_invalid(values),
        aspect="auto",
        cmap="coolwarm",
        vmin=-activity_limit,
        vmax=activity_limit,
        interpolation="nearest",
    )
    ax.set_xticks(np.arange(matrix.shape[1]))
    ax.set_xticklabels(
        [gene for _, gene in matrix.columns], rotation=90, fontsize=7
    )
    ax.set_yticks(np.arange(matrix.shape[0]))
    ax.set_yticklabels(matrix.index, fontsize=6.5)
    ax.set_xlabel(f"{collection_label.capitalize()} protein, repeated within each timepoint")
    ax.set_ylabel("Perturbed target")

    # Mark pathway and timepoint blocks above the matrix.
    block_start = 0
    for timepoint in timepoint_order:
        timepoint_start = block_start
        for pathway, genes in pathway_genes.items():
            block_end = block_start + len(genes)
            ax.axvline(block_start - 0.5, color="white", linewidth=1.2)
            ax.plot(
                [block_start - 0.45, block_end - 0.55],
                [1.012, 1.012],
                transform=ax.get_xaxis_transform(),
                color=pathway_colors[pathway],
                linewidth=6,
                solid_capstyle="butt",
                clip_on=False,
            )
            ax.text(
                (block_start + block_end - 1) / 2,
                1.022,
                pathway.replace("_", "\n") if collection_label == "panel" else pathway,
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="bottom",
                fontsize=9,
                color=pathway_colors[pathway],
                weight="bold",
            )
            block_start = block_end
        ax.text(
            (timepoint_start + block_start - 1) / 2,
            1.062,
            timepoint,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=12,
            weight="bold",
        )
        ax.axvline(block_start - 0.5, color="black", linewidth=1.5)

    # Add one group strip without replacing the gene-level row labels.
    for group in group_order:
        row_numbers = np.flatnonzero(
            target_groups.reindex(matrix.index).eq(group).to_numpy()
        )
        if not len(row_numbers):
            continue
        start, end = row_numbers.min() - 0.5, row_numbers.max() + 0.5
        ax.add_patch(
            mpl.patches.Rectangle(
                (matrix.shape[1] + 0.15, start),
                0.65,
                end - start,
                facecolor=group_colors[group],
                edgecolor="none",
                clip_on=False,
            )
        )
        ax.text(
            matrix.shape[1] + 1.05,
            (start + end) / 2,
            group,
            ha="left",
            va="center",
            fontsize=9,
            color=group_colors[group],
            weight="bold",
            clip_on=False,
        )
        ax.axhline(end, color="black", linewidth=1.0)

    colorbar = fig.colorbar(image, ax=ax, orientation="horizontal", pad=0.08)
    colorbar.set_label("Signed pyVIPER activity after perturbation")
    fig.suptitle(
        f"All turnover-group perturbations across CRC {collection_label} proteins",
        fontsize=15,
        y=0.995,
    )
    fig.subplots_adjust(left=0.11, right=0.79, top=0.91, bottom=0.13)
    return fig


def summarize_group_protein_effects(
    effects,
    group_col,
    target_col,
    timepoint_col,
    timepoint_order,
    effect_threshold,
):
    """Summarize per-protein group effects at each time and their paired change."""
    index_columns = [group_col, target_col, "pathway", "pathway_gene"]
    paired = effects.pivot(
        index=index_columns,
        columns=timepoint_col,
        values="viper_activity",
    ).dropna(subset=timepoint_order)

    contrast_frames = []
    for timepoint in timepoint_order:
        contrast_frames.append(
            paired[timepoint].rename("response").reset_index().assign(
                contrast=timepoint
            )
        )
    change_label = f"{timepoint_order[-1]} - {timepoint_order[0]}"
    contrast_frames.append(
        (paired[timepoint_order[-1]] - paired[timepoint_order[0]])
        .rename("response")
        .reset_index()
        .assign(contrast=change_label)
    )
    contrasts = pd.concat(contrast_frames, ignore_index=True)
    contrasts["visible_effect"] = contrasts["response"].abs().ge(
        effect_threshold
    )

    return (
        contrasts.groupby(
            [group_col, "pathway", "pathway_gene", "contrast"],
            observed=True,
        )
        .agg(
            median_viper_activity=("response", "median"),
            visible_effect_fraction=("visible_effect", "mean"),
            n_targets=(target_col, "nunique"),
        )
        .reset_index()
    )


def plot_group_protein_dotplot(
    summary,
    pathway_genes,
    pathway_colors,
    group_order,
    contrast_order,
    group_col,
    effect_threshold,
    collection_label="pathway",
):
    """Plot group-median protein responses and the fraction with visible effects."""
    gene_order = [gene for genes in pathway_genes.values() for gene in genes]
    gene_positions = {gene: index for index, gene in enumerate(gene_order)}
    group_positions = {
        group: len(group_order) - index - 1
        for index, group in enumerate(group_order)
    }
    activity_limit = float(summary["median_viper_activity"].abs().max())
    if not np.isfinite(activity_limit) or activity_limit == 0:
        activity_limit = 1.0
    activity_norm = mpl.colors.Normalize(-activity_limit, activity_limit)

    fig, axes = plt.subplots(
        1,
        len(contrast_order),
        figsize=(36, 7),
        sharex=True,
        sharey=True,
    )
    for ax, contrast in zip(axes, contrast_order, strict=False):
        panel = summary.loc[summary["contrast"] == contrast].copy()
        x_values = panel["pathway_gene"].map(gene_positions)
        y_values = panel[group_col].map(group_positions)
        sizes = 30 + 260 * panel["visible_effect_fraction"]
        ax.scatter(
            x_values,
            y_values,
            s=sizes,
            c=panel["median_viper_activity"],
            cmap="coolwarm",
            norm=activity_norm,
            edgecolor="#333333",
            linewidth=0.4,
        )
        ax.axhline(-0.5, color="#777777", linewidth=0.8)
        ax.set_xlim(-0.5, len(gene_order) - 0.5)
        ax.set_ylim(-0.5, len(group_order) - 0.5)
        ax.set_xticks(np.arange(len(gene_order)))
        ax.set_xticklabels(gene_order, rotation=90, fontsize=7.5)
        ax.set_yticks(list(group_positions.values()))
        ax.set_yticklabels(group_order, fontsize=8.5)
        ax.set_title(contrast, fontsize=13, pad=42)
        ax.grid(axis="x", color="#E2E2E2", linewidth=0.5)

        # Use a subtle background and a top bar to show pathway provenance.
        start = 0
        for pathway, genes in pathway_genes.items():
            end = start + len(genes)
            ax.axvspan(
                start - 0.5,
                end - 0.5,
                color=pathway_colors[pathway],
                alpha=0.055,
                zorder=0,
            )
            ax.plot(
                [start - 0.45, end - 0.55],
                [1.015, 1.015],
                transform=ax.get_xaxis_transform(),
                color=pathway_colors[pathway],
                linewidth=6,
                solid_capstyle="butt",
                clip_on=False,
            )
            ax.text(
                (start + end - 1) / 2,
                1.04,
                pathway.replace("_", "\n") if collection_label == "panel" else pathway,
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="bottom",
                fontsize=9,
                color=pathway_colors[pathway],
                weight="bold",
            )
            start = end

    size_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor="#BBBBBB",
            markeredgecolor="#333333",
            markersize=np.sqrt(30 + 260 * fraction),
            label=f"{fraction:.0%}",
        )
        for fraction in [0.25, 0.50, 1.00]
    ]
    fig.legend(
        handles=size_handles,
        title=f"Fraction |activity| >= {effect_threshold:g}",
        loc="lower center",
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.42, 0.0),
    )
    colorbar = fig.colorbar(
        mpl.cm.ScalarMappable(norm=activity_norm, cmap="coolwarm"),
        ax=axes,
        orientation="horizontal",
        fraction=0.035,
        pad=0.28,
    )
    colorbar.set_label("Median signed pyVIPER activity")
    fig.suptitle(
        f"Turnover-group effects across individual CRC {collection_label} proteins",
        fontsize=16,
        y=0.98,
    )
    fig.subplots_adjust(left=0.12, right=0.99, top=0.78, bottom=0.30, wspace=0.08)
    return fig


def build_paired_regulator_activity_changes(
    effects,
    activity_pattern,
    regulators,
    timepoint_order,
    group_col,
    target_col,
    timepoint_col,
):
    """Return paired regulator activities for one perturbation group."""
    selected = effects.loc[
        effects[group_col].eq(activity_pattern)
        & effects["pathway_gene"].isin(regulators),
        [target_col, "pathway_gene", timepoint_col, "viper_activity"],
    ]
    early = selected.loc[
        selected[timepoint_col].eq(timepoint_order[0])
    ].rename(columns={"viper_activity": "viper_activity_1d"})
    late = selected.loc[
        selected[timepoint_col].eq(timepoint_order[-1])
    ].rename(columns={"viper_activity": "viper_activity_4d"})
    paired = early.merge(
        late,
        on=[target_col, "pathway_gene"],
        how="inner",
        validate="one_to_one",
    )
    paired["viper_activity_change_4d_minus_1d"] = (
        paired["viper_activity_4d"] - paired["viper_activity_1d"]
    )
    return paired.sort_values(
        ["pathway_gene", "viper_activity_change_4d_minus_1d", target_col]
    ).reset_index(drop=True)


def plot_paired_regulator_activity_changes(
    activity_changes,
    regulators,
    target_col,
):
    """Plot paired 1d and 4d activities for each perturbation and regulator."""
    activity_limit = float(
        activity_changes[["viper_activity_1d", "viper_activity_4d"]]
        .abs()
        .to_numpy()
        .max()
    )
    if not np.isfinite(activity_limit) or activity_limit == 0:
        activity_limit = 1.0
    activity_limit *= 1.08
    n_targets = activity_changes[target_col].nunique()

    fig, axes = plt.subplots(
        1,
        len(regulators),
        figsize=(17, max(10, 0.34 * n_targets)),
        sharex=True,
    )
    axes = np.atleast_1d(axes)
    for ax, regulator in zip(axes, regulators, strict=False):
        panel = (
            activity_changes.loc[
                activity_changes["pathway_gene"].eq(regulator)
            ]
            .sort_values(
                ["viper_activity_change_4d_minus_1d", target_col]
            )
            .reset_index(drop=True)
        )
        y_values = np.arange(len(panel))
        ax.hlines(
            y_values,
            panel["viper_activity_1d"],
            panel["viper_activity_4d"],
            color="#9A9A9A",
            linewidth=1.4,
            zorder=1,
        )
        ax.scatter(
            panel["viper_activity_1d"],
            y_values,
            color="#2166AC",
            s=42,
            label="1d",
            zorder=2,
        )
        ax.scatter(
            panel["viper_activity_4d"],
            y_values,
            color="#B2182B",
            s=42,
            label="4d",
            zorder=2,
        )
        ax.axvline(0, color="#444444", linewidth=1, linestyle="--")
        ax.set_xlim(-activity_limit, activity_limit)
        ax.set_ylim(-0.8, len(panel) - 0.2)
        ax.set_yticks(y_values)
        ax.set_yticklabels(panel[target_col], fontsize=8)
        ax.set_xlabel("Signed pyVIPER activity after perturbation")
        median_change = panel["viper_activity_change_4d_minus_1d"].median()
        ax.set_title(
            f"{regulator}\nmedian 4d - 1d = {median_change:+.2f}",
            fontsize=13,
        )
        ax.grid(axis="x", color="#E1E1E1", linewidth=0.7)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False)
    fig.suptitle(
        "Late compensatory sign-switch perturbations",
        fontsize=16,
        y=0.99,
    )
    fig.subplots_adjust(
        left=0.15,
        right=0.98,
        top=0.90,
        bottom=0.09,
        wspace=0.34,
    )
    return fig


def build_regulon_support_changes(
    target_expression,
    regulon_edges,
    cohort_targets,
    timepoint_order,
    target_col,
    timepoint_col,
):
    """Calculate a transparent expression-based proxy for regulon support."""
    expression = target_expression.reset_index()
    expression = expression.loc[expression[target_col].isin(cohort_targets)]
    expression = expression.melt(
        id_vars=[timepoint_col, target_col],
        var_name="regulon_target",
        value_name="expression_log2fc",
    )

    edges = regulon_edges[
        ["regulator", "target", "mor", "likelihood"]
    ].rename(columns={"target": "regulon_target"})
    support = expression.merge(
        edges,
        on="regulon_target",
        how="inner",
        validate="many_to_many",
    )
    support["weighted_support_proxy"] = (
        support["expression_log2fc"]
        * support["mor"]
        * support["likelihood"]
    )

    keys = [target_col, "regulator", "regulon_target", "mor", "likelihood"]
    early = support.loc[
        support[timepoint_col].eq(timepoint_order[0]),
        keys + ["expression_log2fc", "weighted_support_proxy"],
    ].rename(
        columns={
            "expression_log2fc": "expression_log2fc_1d",
            "weighted_support_proxy": "weighted_support_proxy_1d",
        }
    )
    late = support.loc[
        support[timepoint_col].eq(timepoint_order[-1]),
        keys + ["expression_log2fc", "weighted_support_proxy"],
    ].rename(
        columns={
            "expression_log2fc": "expression_log2fc_4d",
            "weighted_support_proxy": "weighted_support_proxy_4d",
        }
    )
    paired = early.merge(late, on=keys, how="inner", validate="one_to_one")
    paired["expression_change_4d_minus_1d"] = (
        paired["expression_log2fc_4d"] - paired["expression_log2fc_1d"]
    )
    paired["weighted_support_change_4d_minus_1d"] = (
        paired["weighted_support_proxy_4d"]
        - paired["weighted_support_proxy_1d"]
    )

    # Summaries rank targets for display but retain every pair in the table.
    summary = (
        paired.groupby(
            ["regulator", "regulon_target", "mor", "likelihood"],
            observed=True,
        )
        .agg(
            group_median_expression_1d=("expression_log2fc_1d", "median"),
            group_median_expression_4d=("expression_log2fc_4d", "median"),
            group_median_expression_change=(
                "expression_change_4d_minus_1d",
                "median",
            ),
            group_median_support_change=(
                "weighted_support_change_4d_minus_1d",
                "median",
            ),
            fraction_positive_support_change=(
                "weighted_support_change_4d_minus_1d",
                lambda values: values.gt(0).mean(),
            ),
            n_perturbations=(target_col, "nunique"),
        )
        .reset_index()
    )
    summary["absolute_group_median_support_change"] = summary[
        "group_median_support_change"
    ].abs()
    return paired.merge(
        summary,
        on=["regulator", "regulon_target", "mor", "likelihood"],
        how="left",
        validate="many_to_one",
    )


def plot_regulon_support_changes(
    support_changes,
    activity_changes,
    regulators,
    top_targets,
    target_col,
    heat_limit=None,
    bar_limit=None,
):
    """Plot top regulon support changes across late-switch perturbations."""
    selected_targets = {}
    for regulator in regulators:
        regulator_summary = (
            support_changes.loc[support_changes["regulator"].eq(regulator)]
            .drop_duplicates("regulon_target")
            .nlargest(top_targets, "absolute_group_median_support_change")
            .sort_values("group_median_support_change")
        )
        selected_targets[regulator] = regulator_summary

    selected_rows = pd.concat(
        [
            support_changes.loc[
                support_changes["regulator"].eq(regulator)
                & support_changes["regulon_target"].isin(
                    summary["regulon_target"]
                )
            ]
            for regulator, summary in selected_targets.items()
        ],
        ignore_index=True,
    )
    if heat_limit is None:
        heat_limit = float(
            selected_rows["weighted_support_change_4d_minus_1d"].abs().max()
        )
    if bar_limit is None:
        bar_limit = float(
            selected_rows["group_median_support_change"].abs().max()
        )
    if not np.isfinite(heat_limit) or heat_limit == 0:
        heat_limit = 1.0
    if not np.isfinite(bar_limit) or bar_limit == 0:
        bar_limit = 1.0

    fig, axes = plt.subplots(
        len(regulators),
        2,
        figsize=(22, 8 * len(regulators)),
        gridspec_kw={"width_ratios": [1.7, 5.2]},
        squeeze=False,
    )
    images = []
    for row_index, regulator in enumerate(regulators):
        bar_ax, heat_ax = axes[row_index]
        summary = selected_targets[regulator]
        regulon_target_order = summary["regulon_target"].tolist()
        perturbation_order = (
            activity_changes.loc[
                activity_changes["pathway_gene"].eq(regulator)
            ]
            .sort_values("viper_activity_change_4d_minus_1d")[target_col]
            .tolist()
        )
        panel = support_changes.loc[
            support_changes["regulator"].eq(regulator)
            & support_changes["regulon_target"].isin(regulon_target_order)
        ]
        matrix = panel.pivot(
            index="regulon_target",
            columns=target_col,
            values="weighted_support_change_4d_minus_1d",
        ).reindex(index=regulon_target_order, columns=perturbation_order)
        y_values = np.arange(len(regulon_target_order))

        bar_colors = np.where(
            summary["group_median_support_change"].ge(0),
            "#B2182B",
            "#2166AC",
        )
        bar_ax.barh(
            y_values,
            summary["group_median_support_change"],
            color=bar_colors,
            alpha=0.85,
        )
        bar_ax.axvline(0, color="#444444", linewidth=1)
        bar_ax.set_xlim(-bar_limit * 1.08, bar_limit * 1.08)
        bar_ax.set_yticks(y_values)
        bar_ax.set_yticklabels(
            [
                f"{item.regulon_target}  MoR {item.mor:+.2f}"
                for item in summary.itertuples(index=False)
            ],
            fontsize=8,
        )
        bar_ax.set_xlabel("Group median support-proxy change")
        bar_ax.set_title(f"{regulator} regulon targets", fontsize=13)
        bar_ax.grid(axis="x", color="#E1E1E1", linewidth=0.7)

        image = heat_ax.imshow(
            matrix.to_numpy(dtype=float),
            aspect="auto",
            cmap="coolwarm",
            vmin=-heat_limit,
            vmax=heat_limit,
            interpolation="nearest",
        )
        images.append(image)
        heat_ax.set_xticks(np.arange(len(perturbation_order)))
        heat_ax.set_xticklabels(
            perturbation_order,
            rotation=90,
            fontsize=7.5,
        )
        heat_ax.set_yticks(y_values)
        heat_ax.set_yticklabels([])
        heat_ax.set_xlabel(
            "Perturbed target, ordered by the regulator's VIPER change"
        )
        heat_ax.set_title(
            "Perturbation-specific support-proxy change (4d - 1d)",
            fontsize=12,
        )

    colorbar_ax = fig.add_axes([0.49, 0.035, 0.30, 0.012])
    colorbar = fig.colorbar(images[0], cax=colorbar_ax, orientation="horizontal")
    colorbar.set_label(
        "Likelihood x MoR x expression change (support proxy)"
    )
    fig.suptitle(
        "Regulon changes associated with late compensatory activity",
        fontsize=16,
        y=0.99,
    )
    fig.subplots_adjust(
        left=0.15,
        right=0.98,
        top=0.94,
        bottom=0.14,
        hspace=0.45,
        wspace=0.04,
    )
    return fig


def summarize_downstream_responses(
    effects,
    output_proteins,
    group_col,
    target_col,
    timepoint_col,
    member_aggregation="median",
):
    """Summarize readouts; use mean for equal-weight cancer-panel scores."""
    output_pairs = pd.DataFrame(
        [
            {"pathway": pathway, "pathway_gene": gene}
            for pathway, genes in output_proteins.items()
            for gene in genes
        ]
    )
    selected = effects.merge(
        output_pairs,
        on=["pathway", "pathway_gene"],
        how="inner",
        validate="many_to_one",
    )

    # First summarize proteins within a perturbation, then perturbations in a group.
    target_scores = (
        selected.groupby(
            [group_col, target_col, "pathway", timepoint_col],
            observed=True,
        )
        .agg(
            downstream_response=("viper_activity", member_aggregation),
            n_output_proteins=("pathway_gene", "nunique"),
        )
        .reset_index()
    )
    group_summary = (
        target_scores.groupby(
            [group_col, "pathway", timepoint_col], observed=True
        )["downstream_response"]
        .agg(
            median_response="median",
            q25=lambda values: values.quantile(0.25),
            q75=lambda values: values.quantile(0.75),
            n_targets="size",
        )
        .reset_index()
    )
    return target_scores, group_summary


def plot_downstream_response_timecourse(
    summary,
    pathway_colors,
    group_order,
    group_labels,
    timepoint_order,
    group_col,
    timepoint_col,
    collection_label="pathway",
):
    """Plot paired group-median downstream responses with interquartile ranges."""
    y_limit = float(summary[["q25", "q75"]].abs().to_numpy().max())
    if not np.isfinite(y_limit) or y_limit == 0:
        y_limit = 1.0
    y_limit *= 1.08
    time_positions = {timepoint: index for index, timepoint in enumerate(timepoint_order)}

    fig, axes = plt.subplots(2, 2, figsize=(13, 10), sharex=True, sharey=True)
    for ax, group in zip(axes.flat, group_order, strict=False):
        panel = summary.loc[summary[group_col] == group]
        for pathway, color in pathway_colors.items():
            line = (
                panel.loc[panel["pathway"] == pathway]
                .set_index(timepoint_col)
                .reindex(timepoint_order)
            )
            x_values = np.array([time_positions[item] for item in timepoint_order])
            y_values = line["median_response"].to_numpy(dtype=float)
            lower = y_values - line["q25"].to_numpy(dtype=float)
            upper = line["q75"].to_numpy(dtype=float) - y_values
            ax.errorbar(
                x_values,
                y_values,
                yerr=np.vstack([lower, upper]),
                color=color,
                marker="o",
                markersize=7,
                linewidth=2.2,
                capsize=4,
                label=pathway.replace("_", " "),
            )
        ax.axhline(0, color="#555555", linewidth=1, linestyle="--")
        ax.set_xlim(-0.15, len(timepoint_order) - 0.85)
        ax.set_ylim(-y_limit, y_limit)
        ax.set_xticks(np.arange(len(timepoint_order)))
        ax.set_xticklabels(timepoint_order)
        ax.set_title(group_labels[group], fontsize=12)
        ax.grid(axis="y", color="#E1E1E1", linewidth=0.7)

    for ax in axes[:, 0]:
        ax.set_ylabel(
            "Median panel-mean pyVIPER activity" if collection_label == "panel"
            else "Median downstream-response pyVIPER activity"
        )
    for ax in axes[-1, :]:
        ax.set_xlabel("Time after perturbation")
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=min(3, len(pathway_colors)),
        frameon=False,
    )
    fig.suptitle(
        "Descriptive panel activity across time" if collection_label == "panel"
        else "Descriptive downstream protein-activity response across time",
        fontsize=16,
        y=0.98,
    )
    fig.subplots_adjust(left=0.10, right=0.98, top=0.90, bottom=0.17, hspace=0.28)
    return fig


def _grouped_source_positions(panel_perturbations, pathway_order, target_col):
    """Position perturbations in pathway groups separated by a small gap."""
    labels_and_slots = []
    slot = 0.0

    for pathway in pathway_order:
        pathway_rows = panel_perturbations.loc[
            panel_perturbations["display_pathway"].astype(str) == pathway
        ]
        for source_gene in pathway_rows[target_col].astype(str):
            labels_and_slots.append((source_gene, slot))
            slot += 1.0
        if not pathway_rows.empty:
            slot += 0.8

    if len(labels_and_slots) == 1:
        return {labels_and_slots[0][0]: 0.5}

    last_slot = labels_and_slots[-1][1]
    return {
        gene: 0.97 - (position / last_slot) * 0.94
        for gene, position in labels_and_slots
    }


def _plot_pathway_overview_panel(
    ax,
    timepoint,
    edges,
    perturbations,
    pathway_genes,
    pathway_colors,
    target_col,
    timepoint_col,
    expression_norm,
    edge_scale,
    collection_label="pathway",
):
    """Draw one timepoint of the perturbation-to-pathway overview."""
    panel_edges = edges.loc[edges[timepoint_col] == timepoint].copy()
    pathway_order = list(pathway_genes)
    pathway_sort = {pathway: rank for rank, pathway in enumerate(pathway_order)}
    panel_perturbations = perturbations.loc[
        perturbations[timepoint_col] == timepoint
    ].copy()
    panel_perturbations["_pathway_sort"] = (
        panel_perturbations["display_pathway"].astype(str).map(pathway_sort)
    )
    panel_perturbations = panel_perturbations.sort_values(
        ["_pathway_sort", "pathway_rank", "perturbation_rank"]
    )

    target_order = [gene for genes in pathway_genes.values() for gene in genes]
    source_y = _grouped_source_positions(
        panel_perturbations,
        pathway_order,
        target_col,
    )
    target_y = _evenly_spaced_positions(target_order)

    # Draw effect edges first so nodes and labels remain readable.
    for row in panel_edges.itertuples(index=False):
        source_gene = str(getattr(row, target_col))
        target_gene = str(row.pathway_gene)
        color = "#2166AC" if row.viper_activity < 0 else "#B2182B"
        relative_activity = row.abs_viper_activity / edge_scale
        linewidth = 0.8 + 3.2 * relative_activity
        linestyle = "-" if row.interaction_supported else ":"
        ax.add_patch(
            FancyArrowPatch(
                (0.06, source_y[source_gene]),
                (0.94, target_y[target_gene]),
                arrowstyle="-|>",
                mutation_scale=9,
                linewidth=linewidth,
                linestyle=linestyle,
                color=color,
                alpha=0.62,
                zorder=1,
            )
        )

    # Perturbation-node fill reports self-expression log2FC.
    for row in panel_perturbations.itertuples(index=False):
        source_gene = str(getattr(row, target_col))
        expression_value = row.source_self_expression_log2fc
        node_color = (
            "#BDBDBD"
            if pd.isna(expression_value)
            else mpl.colormaps["coolwarm"](expression_norm(expression_value))
        )
        ax.scatter(
            0.04,
            source_y[source_gene],
            marker="s",
            s=175,
            color=node_color,
            edgecolor="black",
            linewidth=0.8,
            zorder=3,
        )
        ax.text(
            0.0,
            source_y[source_gene],
            f"{source_gene} (n={int(row.n_guides)})",
            ha="right",
            va="center",
            fontsize=8,
        )

    # Label the pathway group used to arrange each perturbed target.
    for pathway in pathway_order:
        pathway_sources = panel_perturbations.loc[
            panel_perturbations["display_pathway"].astype(str) == pathway,
            target_col,
        ].astype(str)
        if pathway_sources.empty:
            continue
        values = [source_y[source_gene] for source_gene in pathway_sources]
        ax.plot(
            [-0.28, -0.28],
            [max(values), min(values)],
            color=pathway_colors[pathway],
            linewidth=6,
            solid_capstyle="butt",
            zorder=2,
        )
        ax.text(
            -0.32,
            float(np.mean(values)),
            pathway.replace("_", "\n") if collection_label == "panel" else pathway,
            ha="right",
            va="center",
            fontsize=8,
            color=pathway_colors[pathway],
            weight="bold",
        )

    # Color pathway proteins by membership and emphasize affected proteins.
    connected_targets = set(panel_edges["pathway_gene"].astype(str))
    for pathway, genes in pathway_genes.items():
        for target_gene in genes:
            is_connected = target_gene in connected_targets
            ax.scatter(
                0.96,
                target_y[target_gene],
                marker="o",
                s=190 if is_connected else 135,
                color=pathway_colors[pathway],
                alpha=1.0 if is_connected else 0.30,
                edgecolor="black" if is_connected else pathway_colors[pathway],
                linewidth=1.8 if is_connected else 0.7,
                zorder=3,
            )
            ax.text(
                1.0,
                target_y[target_gene],
                target_gene,
                ha="left",
                va="center",
                fontsize=7.8 if is_connected else 7.3,
                color="black" if is_connected else "#777777",
                weight="bold" if is_connected else "normal",
            )

    for pathway, genes in pathway_genes.items():
        values = [target_y[gene] for gene in genes]
        ax.plot(
            [1.17, 1.17],
            [max(values), min(values)],
            color=pathway_colors[pathway],
            linewidth=7,
            solid_capstyle="butt",
            zorder=2,
        )
        ax.text(
            1.21,
            float(np.mean(values)),
            pathway.replace("_", "\n") if collection_label == "panel" else pathway,
            ha="left",
            va="center",
            fontsize=8,
            color=pathway_colors[pathway],
            weight="bold",
        )

    ax.set_title(f"{timepoint} response", pad=30, fontsize=13)
    ax.text(0.04, 1.005, "Perturbed target", ha="center", weight="bold")
    ax.text(0.96, 1.005, f"{collection_label.capitalize()} proteins", ha="center", weight="bold")
    ax.set_xlim(-0.58, 1.56)
    ax.set_ylim(0, 1)
    ax.axis("off")


def plot_pathway_activity_overview(
    edges,
    perturbations,
    pathway_genes,
    pathway_colors,
    timepoint_order,
    target_col,
    timepoint_col,
    figure_title=None,
    collection_label="pathway",
):
    """Return the complete perturbation-to-pathway activity overview figure."""
    expression_limit = float(
        np.nanmax(np.abs(perturbations["source_self_expression_log2fc"]))
    )
    if not np.isfinite(expression_limit) or expression_limit == 0:
        expression_limit = 1.0
    expression_norm = mpl.colors.Normalize(
        vmin=-expression_limit,
        vmax=expression_limit,
    )
    edge_scale = float(edges["abs_viper_activity"].max())
    if not np.isfinite(edge_scale) or edge_scale == 0:
        edge_scale = 1.0

    n_sources = perturbations[target_col].nunique()
    figure_height = max(19, 0.42 * n_sources)
    fig, axes = plt.subplots(
        1,
        len(timepoint_order),
        figsize=(25, figure_height),
    )
    for ax, timepoint in zip(axes, timepoint_order, strict=False):
        _plot_pathway_overview_panel(
            ax=ax,
            timepoint=timepoint,
            edges=edges,
            perturbations=perturbations,
            pathway_genes=pathway_genes,
            pathway_colors=pathway_colors,
            target_col=target_col,
            timepoint_col=timepoint_col,
            expression_norm=expression_norm,
            edge_scale=edge_scale,
            collection_label=collection_label,
        )

    legend_handles = [
        Line2D([0], [0], color="#2166AC", linewidth=3, label="Reduced VIPER activity"),
        Line2D([0], [0], color="#B2182B", linewidth=3, label="Increased VIPER activity"),
        Line2D([0], [0], color="#555555", linewidth=2, label="Direct ARACNe support"),
        Line2D(
            [0], [0], color="#555555", linewidth=2, linestyle=":",
            label="No direct ARACNe edge",
        ),
        Line2D(
            [0], [0], color="#555555", linewidth=4,
            label="Width: relative absolute VIPER activity",
        ),
        Line2D(
            [0], [0], marker="o", color="none", markerfacecolor="#999999",
            markeredgecolor="black", markeredgewidth=1.5, markersize=9,
            label=f"Affected {collection_label} protein",
        ),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=3,
        frameon=False,
        bbox_to_anchor=(0.5, 0.01),
    )

    colorbar_ax = fig.add_axes([0.43, 0.065, 0.14, 0.015])
    colorbar = fig.colorbar(
        mpl.cm.ScalarMappable(norm=expression_norm, cmap="coolwarm"),
        cax=colorbar_ax,
        orientation="horizontal",
    )
    colorbar.set_label("Perturbed target expression log2FC")
    if figure_title is None:
        figure_title = (
            "HT29 TReK perturbation effects on colorectal-cancer pathway activity"
        )
    fig.suptitle(figure_title, fontsize=17, y=0.995)
    fig.subplots_adjust(
        left=0.03,
        right=0.98,
        top=0.95,
        bottom=0.12,
        wspace=0.15,
    )
    return fig


def trace_panel_effects(
    network_edges, trace_graphs, panel_order, timepoint_order, target_col,
    timepoint_col, selection_timepoint, max_path_edges, max_paths,
    max_candidates, max_effects,
):
    """Trace fixed panel endpoints, retaining effects without an ARACNe path."""
    # Keep selected perturbation-to-member pairs fixed across time.
    trace_network_edges = network_edges.loc[
        network_edges["selection_timepoint"] == selection_timepoint
    ].copy()
    trace_records = []
    traced_effect_records = []

    for timepoint in timepoint_order:
        graph = trace_graphs[timepoint]

        for pathway in panel_order:
            pathway_effects_to_trace = (
                trace_network_edges.loc[
                    (trace_network_edges[timepoint_col] == timepoint)
                    & (trace_network_edges["pathway"] == pathway)
                ]
                .sort_values("abs_viper_activity", ascending=False)
            )
            n_traced_for_pathway = 0

            for effect in pathway_effects_to_trace.itertuples(index=False):
                source_gene = str(getattr(effect, target_col))
                endpoint_gene = str(effect.pathway_gene)
                paths = highest_likelihood_shortest_paths(
                    graph=graph,
                    source=source_gene,
                    target=endpoint_gene,
                    max_path_edges=max_path_edges,
                    max_paths=max_paths,
                    max_candidates=max_candidates,
                )
                paths = [result for result in paths if len(result[0]) > 1]
                path_found = bool(paths)
                if not path_found:
                    # Keep the paired regulator visible without inventing ARACNe support.
                    paths = [([source_gene, endpoint_gene], np.nan)]

                effect_id = f"{timepoint}|{pathway}|{source_gene}|{endpoint_gene}"
                traced_effect_records.append(
                    {
                        "effect_id": effect_id,
                        "selection_timepoint": selection_timepoint,
                        timepoint_col: timepoint,
                        target_col: source_gene,
                        "pathway_gene": endpoint_gene,
                        "pathway": pathway,
                        "endpoint_viper_activity": float(effect.viper_activity),
                        "abs_endpoint_viper_activity": float(
                            effect.abs_viper_activity
                        ),
                        "aracne_path_found": path_found,
                    }
                )

                for path_rank, (path, path_score) in enumerate(paths, start=1):
                    for edge_order, (left, right) in enumerate(
                        zip(path[:-1], path[1:], strict=False), start=1
                    ):
                        if path_found:
                            edge_data = graph.edges[left, right]
                            aracne_mor = float(edge_data["mor"])
                            aracne_likelihood = float(edge_data["likelihood"])
                        else:
                            aracne_mor = np.nan
                            aracne_likelihood = np.nan
                        trace_records.append(
                            {
                                "effect_id": effect_id,
                                "selection_timepoint": selection_timepoint,
                                timepoint_col: timepoint,
                                target_col: source_gene,
                                "pathway_gene": endpoint_gene,
                                "pathway": pathway,
                                "endpoint_viper_activity": float(
                                    effect.viper_activity
                                ),
                                "path_rank": path_rank,
                                "path_nodes": "|".join(path),
                                "path_length": len(path) - 1,
                                "path_likelihood_product": path_score,
                                "edge_order": edge_order,
                                "source_regulator": left,
                                "target_regulator": right,
                                "aracne_path_found": path_found,
                                "aracne_mor": aracne_mor,
                                "aracne_likelihood": aracne_likelihood,
                            }
                        )

                n_traced_for_pathway += 1
                if (
                    n_traced_for_pathway
                    >= max_effects
                ):
                    break

    trace_edge_table = pd.DataFrame(trace_records)
    if trace_edge_table.empty:
        raise ValueError(
            "No selected perturbation effects were available for panel plots."
        )
    traced_effects = pd.DataFrame(traced_effect_records).drop_duplicates("effect_id")
    return trace_edge_table, traced_effects


def highest_likelihood_shortest_paths(
    graph,
    source,
    target,
    max_path_edges,
    max_paths,
    max_candidates,
):
    """Return short directed paths ranked by ARACNe likelihood product."""
    if source == target or source not in graph or target not in graph:
        return []

    try:
        path_length = nx.shortest_path_length(graph, source, target)
    except nx.NetworkXNoPath:
        return []
    if path_length > max_path_edges:
        return []

    candidates = []
    for path_index, path in enumerate(nx.all_shortest_paths(graph, source, target)):
        if path_index >= max_candidates:
            break
        likelihoods = [
            float(graph.edges[left, right]["likelihood"])
            for left, right in zip(path[:-1], path[1:], strict=False)
        ]
        candidates.append((path, float(np.prod(likelihoods))))

    return sorted(candidates, key=lambda item: item[1], reverse=True)[:max_paths]


def _draw_canonical_pathway(ax, scaffold, core_states):
    """Draw literature-curated pathway edges with neutral pathway nodes."""
    positions = scaffold["positions"]
    context_positions = scaffold.get("context_positions", {})
    all_positions = {**positions, **context_positions}
    state_lookup = core_states.set_index("gene")

    # Canonical edges are gray so they cannot be confused with ARACNe edges.
    for source, target, relation, curvature in scaffold["edges"]:
        arrowstyle = "-|>" if relation == "activates" else "-["
        ax.add_patch(
            FancyArrowPatch(
                all_positions[source],
                all_positions[target],
                arrowstyle=arrowstyle,
                mutation_scale=13,
                connectionstyle=f"arc3,rad={curvature}",
                linewidth=1.8,
                color="#555555",
                alpha=0.82,
                shrinkA=18,
                shrinkB=18,
                zorder=1,
            )
        )

    for label, (x_value, y_value) in context_positions.items():
        ax.text(
            x_value,
            y_value,
            label,
            ha="center",
            va="center",
            fontsize=8,
            color="#444444",
            bbox={
                "boxstyle": "square,pad=0.28",
                "facecolor": "#F0F0F0",
                "edgecolor": "#777777",
            },
            zorder=4,
        )

    for gene, (x_value, y_value) in positions.items():
        if gene in state_lookup.index:
            state = state_lookup.loc[gene]

            # Keep measured literature-curated genes visually neutral.
            facecolor = "#FFFFFF"
            expression_label = f"RNA {state['expression_log2fc']:+.1f}"
        else:
            # Gray indicates that the gene was not represented in the VIPER matrix.
            facecolor = "#E5E7EB"
            expression_label = "not in VIPER matrix"

        ax.scatter(
            x_value,
            y_value,
            marker="D",
            s=310,
            color=facecolor,
            edgecolor="black",
            linewidth=1.0,
            zorder=5,
        )
        ax.annotate(
            f"{gene}\n{expression_label}",
            xy=(x_value, y_value),
            xytext=(0, -17),
            textcoords="offset points",
            ha="center",
            va="top",
            fontsize=8,
            bbox={
                "boxstyle": "square,pad=0.16",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.94,
            },
            zorder=7,
        )

    for x_value, y_value, text_value in scaffold.get("annotations", []):
        ax.text(
            x_value,
            y_value,
            text_value,
            ha="center",
            va="center",
            fontsize=8.5,
            color="#555555",
            weight="bold",
            bbox={
                "boxstyle": "square,pad=0.25",
                "facecolor": "#F7F7F7",
                "edgecolor": "#BBBBBB",
            },
            zorder=3,
        )


def _build_pathway_trace_layout(
    pathway,
    timepoint,
    edges,
    nodes,
    core_positions,
    target_col,
    timepoint_col,
):
    """Place perturbation paths in a right-hand lane attached to pathway nodes."""
    panel_edges = edges.loc[
        (edges["pathway"] == pathway)
        & (edges[timepoint_col] == timepoint)
    ].copy()
    branches = (
        panel_edges[
            [
                "effect_id",
                target_col,
                "pathway_gene",
                "path_rank",
                "path_nodes",
                "endpoint_viper_activity",
                "aracne_path_found",
            ]
        ]
        .drop_duplicates(["effect_id", "path_rank"])
        .sort_values(["pathway_gene", "effect_id", "path_rank"])
        .reset_index(drop=True)
    )
    effects = (
        branches[
            [
                "effect_id",
                target_col,
                "pathway_gene",
                "endpoint_viper_activity",
                "aracne_path_found",
            ]
        ]
        .drop_duplicates("effect_id")
        .reset_index(drop=True)
    )
    effect_layout = effects.set_index("effect_id")
    node_states = nodes.set_index(["effect_id", "gene"])

    max_core_x = max(x for x, _ in core_positions.values())
    core_y = [y for _, y in core_positions.values()]
    effect_y = np.linspace(max(core_y), min(core_y), max(len(effects), 1))
    effect_rows = dict(zip(effects["effect_id"], effect_y, strict=False))
    source_x = max_core_x + 6.0
    lane_end_x = max_core_x + 1.7
    node_positions = {}

    # Alternative paths share one source and separate only at intermediates.
    for branch in branches.itertuples(index=False):
        effect_id = str(branch.effect_id)
        path = str(branch.path_nodes).split("|")
        path_length = len(path) - 1
        n_effect_paths = int((branches["effect_id"] == effect_id).sum())
        path_offset = 0.30 * (
            int(branch.path_rank) - 1 - (n_effect_paths - 1) / 2
        )

        for depth, gene in enumerate(path[:-1]):
            fraction = depth / max(path_length - 0.25, 1)
            x_value = source_x + fraction * (lane_end_x - source_x)
            y_value = effect_rows[effect_id]
            if depth > 0:
                y_value += path_offset
            node_positions.setdefault((effect_id, gene), []).append(
                (x_value, y_value)
            )

    node_records = []
    position_lookup = {}
    for (effect_id, gene), positions in node_positions.items():
        effect = effect_layout.loc[effect_id]
        position = np.mean(np.asarray(positions), axis=0)
        state = node_states.loc[(effect_id, gene)]
        position_lookup[(effect_id, gene)] = tuple(position)
        node_records.append(
            {
                "effect_id": effect_id,
                "gene": gene,
                "endpoint_gene": str(effect["pathway_gene"]),
                "endpoint_viper_activity": float(
                    effect["endpoint_viper_activity"]
                ),
                "aracne_path_found": bool(effect["aracne_path_found"]),
                "is_source": gene == str(effect[target_col]),
                "x": float(position[0]),
                "y": float(position[1]),
                "expression_log2fc": float(state["expression_log2fc"]),
                "viper_activity": float(state["viper_activity"]),
            }
        )

    edge_records = []
    unique_edges = panel_edges.drop_duplicates(
        ["effect_id", "source_regulator", "target_regulator"]
    )
    for edge in unique_edges.itertuples(index=False):
        source_key = (str(edge.effect_id), str(edge.source_regulator))
        target_key = (str(edge.effect_id), str(edge.target_regulator))
        source_position = position_lookup[source_key]
        target_position = position_lookup.get(
            target_key,
            core_positions[str(edge.pathway_gene)],
        )
        edge_records.append(
            {
                "source_x": source_position[0],
                "source_y": source_position[1],
                "target_x": target_position[0],
                "target_y": target_position[1],
                "aracne_path_found": bool(edge.aracne_path_found),
                "aracne_mor": float(edge.aracne_mor),
                "aracne_likelihood": float(edge.aracne_likelihood),
            }
        )

    return pd.DataFrame(node_records), pd.DataFrame(edge_records)


def _draw_pathway_trace_branches(ax, branch_nodes, branch_edges, activity_norm):
    """Draw ARACNe trace arrows, nodes, and compact state labels."""
    for edge in branch_edges.itertuples(index=False):
        if edge.aracne_path_found:
            color = "#B2182B" if edge.aracne_mor >= 0 else "#2166AC"
            linewidth = 0.9 + 2.5 * edge.aracne_likelihood
            linestyle = "-"
        else:
            color = "#777777"
            linewidth = 1.2
            linestyle = ":"
        ax.add_patch(
            FancyArrowPatch(
                (edge.source_x, edge.source_y),
                (edge.target_x, edge.target_y),
                arrowstyle="-|>",
                mutation_scale=10,
                connectionstyle="arc3,rad=0.03",
                linewidth=linewidth,
                linestyle=linestyle,
                color=color,
                alpha=0.78,
                shrinkA=11,
                shrinkB=11,
                zorder=2,
            )
        )

    for node in branch_nodes.itertuples(index=False):
        facecolor = mpl.colormaps["coolwarm"](
            activity_norm(node.viper_activity)
        )
        ax.scatter(
            node.x,
            node.y,
            marker="s" if node.is_source else "o",
            s=205 if node.is_source else 150,
            color=facecolor,
            edgecolor="black",
            linewidth=0.8,
            zorder=5,
        )

        if node.is_source:
            label = (
                f"{node.gene} KD\nRNA {node.expression_log2fc:+.1f}\n"
                f"{node.endpoint_gene} PA {node.endpoint_viper_activity:+.1f}"
            )
            if not node.aracne_path_found:
                label += "\nno retained ARACNe path"
            offset = (10, 0)
            horizontal_alignment = "left"
        else:
            label = f"{node.gene}\nRNA {node.expression_log2fc:+.1f}"
            offset = (0, 11)
            horizontal_alignment = "center"

        ax.annotate(
            label,
            xy=(node.x, node.y),
            xytext=offset,
            textcoords="offset points",
            ha=horizontal_alignment,
            va="center" if node.is_source else "bottom",
            fontsize=7.2,
            bbox={
                "boxstyle": "square,pad=0.16",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.94,
            },
            zorder=7,
        )


def plot_pathway_perturbation_network(
    pathway,
    timepoint,
    scaffold,
    trace_edges,
    trace_nodes,
    pathway_node_states,
    activity_norm,
    target_col,
    timepoint_col,
    collection_label="pathway",
):
    """Return one canonical pathway with attached ARACNe perturbation traces."""
    fig, ax = plt.subplots(figsize=(18, 10.5))
    panel_states = pathway_node_states.loc[
        (pathway_node_states["pathway"] == pathway)
        & (pathway_node_states[timepoint_col] == timepoint)
    ].copy()

    _draw_canonical_pathway(
        ax=ax,
        scaffold=scaffold,
        core_states=panel_states,
    )
    branch_nodes, branch_edges = _build_pathway_trace_layout(
        pathway=pathway,
        timepoint=timepoint,
        edges=trace_edges,
        nodes=trace_nodes,
        core_positions=scaffold["positions"],
        target_col=target_col,
        timepoint_col=timepoint_col,
    )
    _draw_pathway_trace_branches(
        ax=ax,
        branch_nodes=branch_nodes,
        branch_edges=branch_edges,
        activity_norm=activity_norm,
    )

    positions = scaffold["positions"]
    layout_positions = {
        **positions,
        **scaffold.get("context_positions", {}),
    }
    x_values = [x for x, _ in layout_positions.values()]
    y_values = [y for _, y in layout_positions.values()]
    ax.axvline(
        max(x_values) + 0.9,
        color="#D0D0D0",
        linewidth=1.0,
        zorder=0,
    )
    ax.text(
        max(x_values) + 3.8,
        max(y_values) + 0.55,
        "Perturbed genes",
        ha="center",
        va="bottom",
        fontsize=10,
        weight="bold",
    )
    ax.text(
        (min(x_values) + max(x_values)) / 2,
        max(y_values) + 0.55,
        collection_label.capitalize(),
        ha="center",
        va="bottom",
        fontsize=10,
        weight="bold",
    )

    ax.set_xlim(min(x_values) - 1.1, max(x_values) + 8.1)
    ax.set_ylim(min(y_values) - 1.1, max(y_values) + 1.25)
    ax.set_title(
        f"{pathway.replace('_', ' ')} at {timepoint}: gene-silencing effects on {collection_label} activity",
        fontsize=15,
        pad=18,
    )
    ax.axis("off")

    legend_handles = [
        Line2D(
            [0], [0], marker="D", color="none", markeredgecolor="black",
            markerfacecolor="white", markersize=9, label=f"{collection_label.capitalize()} protein",
        ),
        Line2D(
            [0], [0], marker="s", color="none", markeredgecolor="black",
            markerfacecolor="white", markersize=9, label="Silenced regulator",
        ),
        Line2D(
            [0], [0], marker="o", color="none", markeredgecolor="black",
            markerfacecolor="white", markersize=9, label="ARACNe intermediate",
        ),
        Line2D([0], [0], color="#555555", linewidth=2, label="Canonical activation"),
        Line2D(
            [0], [0], color="#555555", linewidth=2, marker=2,
            markevery=[1], label="Canonical inhibition",
        ),
        Line2D([0], [0], color="#B2182B", linewidth=2, label="Positive ARACNe mor"),
        Line2D([0], [0], color="#2166AC", linewidth=2, label="Negative ARACNe mor"),
        Line2D(
            [0], [0], color="#777777", linewidth=1.5, linestyle=":",
            label="No retained ARACNe path",
        ),
    ]
    if collection_label == "panel":
        legend_handles = [handle for handle in legend_handles
                          if not handle.get_label().startswith("Canonical")]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=3 if collection_label == "panel" else 4,
        frameon=False,
        bbox_to_anchor=(0.5, 0.015),
    )
    colorbar_y = 0.14 if collection_label == "panel" else 0.095
    colorbar_ax = fig.add_axes([0.41, colorbar_y, 0.18, 0.018])
    colorbar = fig.colorbar(
        mpl.cm.ScalarMappable(norm=activity_norm, cmap="coolwarm"),
        cax=colorbar_ax,
        orientation="horizontal",
    )
    colorbar.set_label("Perturbation-specific VIPER protein activity")
    fig.subplots_adjust(left=0.03, right=0.98, top=0.90,
                        bottom=0.23 if collection_label == "panel" else 0.17)
    return fig


def summarize_perturbation_activity_edges(
    activity, expression, metadata, response_genes,
    target_col="legacy_silenced_gene", guide_col="legacy_assigned_feature_name",
):
    """Summarize one timepoint's distinct-guide responses; return edges and self-QC.

    Matrices share guide-signature indices and paired expression/activity columns.
    Scores remain control-referenced; guide concordance is descriptive, not a test.
    """
    if metadata.empty:
        raise ValueError("No eligible guide signatures at this timepoint.")
    if not activity.index.equals(metadata.index) or not expression.index.equals(metadata.index):
        raise ValueError("Matrices and metadata must have identical row order.")
    if not activity.columns.equals(expression.columns):
        raise ValueError("Expression and activity must use identical features.")
    if metadata[guide_col].isna().any() or metadata[guide_col].duplicated().any():
        raise ValueError("Expected one non-missing row per distinct guide at one timepoint.")

    parts, qc_rows = [], []
    # Summarize one source at a time to avoid a full guide-by-regulator long table.
    for source, group in metadata.groupby(target_col, observed=True, sort=True):
        scores = activity.loc[group.index, response_genes]
        rna = expression.loc[group.index, response_genes]
        median = scores.median()
        negative, positive = scores.lt(0).sum(), scores.gt(0).sum()
        n_measured = scores.notna().sum()
        agreement = negative.where(median.lt(0), positive).div(n_measured.replace(0, np.nan))
        agreement = agreement.where(median.notna() & median.ne(0))
        source_rna = expression.loc[group.index, source].median() if source in expression else np.nan
        source_activity = activity.loc[group.index, source].median() if source in activity else np.nan
        qc_rows.append({
            "source_target": source, "n_guides": len(group),
            "source_expression_log2fc": source_rna, "source_self_activity": source_activity,
        })
        # Retain missing scores and discordant signs rather than discarding weak pairs.
        edges = pd.DataFrame({
            "responding_regulator": scores.columns,
            "activity_change_after_knockdown": median.to_numpy(),
            "response_expression_log2fc": rna.median().to_numpy(),
            "n_guides": len(group), "n_measured_guides": n_measured.to_numpy(),
            "n_negative": negative.to_numpy(), "n_positive": positive.to_numpy(),
            "n_zero": scores.eq(0).sum().to_numpy(),
            "n_missing": scores.isna().sum().to_numpy(),
            "guide_sign_agreement": agreement.to_numpy(),
        })
        edges.insert(0, "source_target", source)
        edges["source_expression_log2fc"] = source_rna
        edges["source_self_activity"] = source_activity
        # A median sign alone is insufficient to assign a supported regulatory influence.
        edges["inferred_influence"] = "unresolved"
        edges["evidence_status"] = "descriptive_uncalibrated"
        for column in ("effect_ci_low", "effect_ci_high", "empirical_p", "q_value"):
            edges[column] = np.nan
        parts.append(edges.loc[edges["responding_regulator"].ne(source)])

    edges = pd.concat(parts, ignore_index=True)
    # Rank for inspection only; absolute magnitude is not a significance threshold.
    edges["abs_activity_change"] = edges["activity_change_after_knockdown"].abs()
    edges = edges.sort_values(
        ["abs_activity_change", "source_target", "responding_regulator"],
        ascending=[False, True, True], na_position="last",
    ).reset_index(drop=True)
    return edges, pd.DataFrame(qc_rows)


def select_activity_network_view(effect_tables, n_edges=20, source=None):
    """Select display pairs by maximum absolute effect across available endpoints."""
    keys = ["source_target", "responding_regulator"]
    candidates = []
    # Select a union of strongest pairs, then retrieve both timepoints unchanged.
    for timepoint, table in effect_tables.items():
        subset = table if source is None else table.loc[table.source_target.eq(source)]
        subset = subset.loc[np.isfinite(subset.activity_change_after_knockdown)]
        ranked = subset.nlargest(n_edges, "abs_activity_change")
        candidates.append(ranked[keys + ["abs_activity_change"]])
    ranks = pd.concat(candidates).groupby(keys, as_index=False)["abs_activity_change"].max()
    pairs = ranks.sort_values(
        ["abs_activity_change", *keys], ascending=[False, True, True]
    ).head(n_edges)[keys]
    if pairs.empty:
        raise ValueError(f"No measured responses for display (source={source!r}).")
    parts = []
    for timepoint, table in effect_tables.items():
        selected = pairs.merge(table.drop(columns="timepoint", errors="ignore"), on=keys, how="left")
        selected.insert(0, "timepoint", timepoint)
        parts.append(selected)
    return pd.concat(parts, ignore_index=True)


def plot_activity_network_view(view, title, source=None, label_edges=False,
                               metric="activity_change_after_knockdown",
                               metric_label="VIPER activity", selection_note=None,
                               positions=None, node_layers=None, effect_limit=None,
                               min_abs_effect=0):
    """Plot matched response graphs for one measurement layer and its own scale."""
    timepoints = list(view.timepoint.unique())
    nodes = sorted(set(view.source_target) | set(view.responding_regulator))
    if positions is None:
        outer = [node for node in nodes if node != source]
        angles = np.linspace(0, 2 * np.pi, len(outer), endpoint=False) + np.pi / 2
        positions = {node: np.array([np.cos(a), np.sin(a)]) for node, a in zip(outer, angles)}
        if source is not None:
            positions[source] = np.array([0., 0.])
    extent = max(1., max(float(np.max(np.abs(point))) for point in positions.values())) * 1.45
    layer_colors = {layer: plt.get_cmap("tab10")(layer % 10) for layer in set((node_layers or {}).values())}
    measured = view.loc[np.isfinite(view[metric])]
    if measured.empty:
        raise ValueError(f"No finite values for {metric}.")
    limit = max(float(measured[metric].abs().max()), float(effect_limit or 0), 1e-9)
    norm = mpl.colors.Normalize(-limit, limit)
    cmap = plt.get_cmap("coolwarm")
    panel_size = 10 if node_layers else 8
    fig, axes = plt.subplots(1, len(timepoints), figsize=(panel_size * len(timepoints), panel_size), squeeze=False)
    # Use one node layout, color scale, edge-width scale, and axis extent for all panels.
    for ax, timepoint in zip(axes[0], timepoints):
        panel = view.loc[view.timepoint.eq(timepoint)]
        finite = np.isfinite(panel[metric])
        # Threshold each directed measurement at its own endpoint, including reverses.
        drawable = panel.loc[finite & panel[metric].abs().ge(min_abs_effect)]
        pairs = set(zip(drawable.source_target, drawable.responding_regulator))
        for row in drawable.itertuples():
            value = getattr(row, metric)
            start, end = positions[row.source_target], positions[row.responding_regulator]
            reciprocal = (row.responding_regulator, row.source_target) in pairs
            arc = 0.15 if reciprocal else 0.0
            # Solid/dashed describes an ARACNe annotation, never statistical significance.
            supported = getattr(row, "aracne_edge_present", False) == True
            arrow = FancyArrowPatch(
                start, end, arrowstyle="-|>", mutation_scale=15,
                connectionstyle=f"arc3,rad={arc}", shrinkA=18, shrinkB=18,
                linewidth=0.8 + 3 * abs(value) / limit, color=cmap(norm(value)),
                linestyle="solid" if supported else "dashed", alpha=0.85, zorder=1,
            )
            ax.add_patch(arrow)
            if label_edges:
                edge_label = f"{value:+.2f}"
                if metric == "activity_change_after_knockdown":
                    count = row.n_negative if value < 0 else row.n_positive if value > 0 else row.n_zero
                    edge_label += f"\n{int(count)}/{int(row.n_measured_guides)} guides"
                midpoint = start * 0.42 + end * 0.58
                ax.text(*midpoint, edge_label,
                        fontsize=8, ha="center", va="center", zorder=4,
                        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1))
        for node, position in positions.items():
            ax.scatter(*position, s=650 if node == source else 380,
                       color=layer_colors[node_layers[node]] if node_layers else ("#ddd3ed" if node in set(view.source_target) else "#e2e8ed"),
                       edgecolor="#334155", zorder=3)
            label_position = position * 1.16 if node != source else position + [0, -0.18]
            alignment = "center" if abs(position[0]) < 0.1 else "left" if position[0] > 0 else "right"
            ax.text(*label_position, node, ha=alignment, va="center", fontsize=9, fontweight="bold")
        missing = int((~finite).sum())
        hidden = int(finite.sum()) - len(drawable)
        panel_title = f"{timepoint} | {len(drawable)} measured pairs; {missing} unavailable"
        if min_abs_effect > 0:
            panel_title += f"; {hidden} below cutoff"
        ax.set(title=panel_title,
               xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal")
        ax.set_axis_off()
    fig.suptitle(title, fontsize=15, y=0.98)
    legend = [Line2D([0], [0], color="#555", lw=2, label="ARACNe connection present"),
              Line2D([0], [0], color="#555", lw=2, ls="--", label="No ARACNe annotation")]
    if node_layers:
        legend += [Line2D([0], [0], marker="o", linestyle="none", color=layer_colors[layer],
                          label=f"Display layer {layer}") for layer in sorted(layer_colors)]
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.5, 0.16), ncol=3 if node_layers else 2, frameon=False)
    cax = fig.add_axes([0.34, 0.125, 0.32, 0.018])
    fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal").set_label(
        f"{metric_label} after knockdown: decrease (blue) / increase (red)"
    )
    note = selection_note or "Top pairs by maximum |effect| across 1d/4d; exploratory, not significance or direct regulation."
    fig.text(0.5, 0.015, "Arrow: source knockdown → responding regulator. Width: |effect| within this measurement scale.\n"
             + note,
             ha="center", fontsize=9)
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.25, top=0.85, wspace=0.08)
    return fig


def plot_perturbation_guide_heatmap(activity, metadata, source, response_genes,
                                    target_col="legacy_silenced_gene",
                                    guide_col="legacy_assigned_feature_name"):
    """Show raw guide-level activity for the same responses used in a focus graph."""
    rows = metadata.loc[metadata[target_col].eq(source)].sort_values(["timepoint", guide_col])
    values = activity.loc[rows.index, response_genes]
    if values.empty:
        raise ValueError(f"No guide-level activity found for {source}.")
    limit = max(float(np.nanmax(np.abs(values.to_numpy()))), 1e-9)
    fig, ax = plt.subplots(figsize=(max(8, len(response_genes) * 0.8), max(4, len(rows) * 0.5)))
    cmap = plt.get_cmap("coolwarm").copy()
    cmap.set_bad("#d1d5db")
    im = ax.imshow(values, cmap=cmap, vmin=-limit, vmax=limit, aspect="auto")
    ax.set_xticks(range(len(response_genes)), response_genes, rotation=45, ha="right")
    ax.set_yticks(range(len(rows)), rows["timepoint"].astype(str) + " | " + rows[guide_col].astype(str))
    ax.set(xlabel="Responding regulator", ylabel="Timepoint | individual guide",
           title=f"{source} knockdown: guide-level responses for displayed network targets")
    fig.colorbar(im, ax=ax, label="Control-referenced VIPER activity")
    fig.tight_layout()
    return fig


def select_expression_activity_view(effect_tables, n_per_layer=10, source=None):
    """Union of top expression and activity pairs, ranked separately for display."""
    keys = ["source_target", "responding_regulator"]
    selected_pairs = []
    for metric in ("response_expression_log2fc", "activity_change_after_knockdown"):
        candidates = []
        for table in effect_tables.values():
            subset = table if source is None else table.loc[table.source_target.eq(source)]
            # Only copy the ranking columns, not the millions of full edge records.
            ranked = subset[keys + [metric]].copy()
            ranked = ranked.loc[np.isfinite(ranked[metric])]
            ranked["magnitude"] = ranked[metric].abs()
            candidates.append(ranked.nlargest(n_per_layer, "magnitude"))
        ranks = pd.concat(candidates).groupby(keys, as_index=False)["magnitude"].max()
        selected_pairs.append(ranks.sort_values(
            ["magnitude", *keys], ascending=[False, True, True]
        ).head(n_per_layer)[keys])
    pairs = pd.concat(selected_pairs).drop_duplicates()
    if pairs.empty:
        raise ValueError("No finite expression or activity effects for this display.")
    parts = []
    for timepoint, table in effect_tables.items():
        part = pairs.merge(table.drop(columns="timepoint", errors="ignore"), on=keys, how="left")
        part.insert(0, "timepoint", timepoint)
        parts.append(part)
    return pd.concat(parts, ignore_index=True)


def plot_expression_activity_comparison(effect_tables, source=None):
    """Compare paired effects and exact sign agreement without a significance cutoff."""
    timepoints = list(effect_tables)
    panels, summaries = {}, []
    xcol, ycol = "response_expression_log2fc", "activity_change_after_knockdown"
    for timepoint, table in effect_tables.items():
        subset = table if source is None else table.loc[table.source_target.eq(source)]
        paired = subset[[xcol, ycol]].copy()
        finite = np.isfinite(paired).all(axis=1)
        paired = paired.loc[finite]
        nonzero = paired[xcol].ne(0) & paired[ycol].ne(0)
        same = np.sign(paired[xcol]) == np.sign(paired[ycol])
        summaries.append({
            "timepoint": timepoint, "candidate_pairs": len(subset),
            "paired_finite": len(paired), "missing_or_nonfinite": int((~finite).sum()),
            "same_sign": int((same & nonzero).sum()),
            "opposite_sign": int((~same & nonzero).sum()),
            "zero_in_either": int((~nonzero).sum()),
            "same_sign_fraction_nonzero": float(same.loc[nonzero].mean()),
        })
        panels[timepoint] = paired
    if not any(len(panel) for panel in panels.values()):
        raise ValueError("No paired finite expression/activity values.")
    # Each variable has its own units; its axis limits are shared across timepoints.
    xlim = max([float(p[xcol].abs().max()) for p in panels.values() if len(p)] + [1e-9]) * 1.05
    ylim = max([float(p[ycol].abs().max()) for p in panels.values() if len(p)] + [1e-9]) * 1.05
    fig, axes = plt.subplots(1, len(timepoints), figsize=(7 * len(timepoints), 6), squeeze=False)
    collections = []
    for ax, timepoint, summary in zip(axes[0], timepoints, summaries):
        panel = panels[timepoint]
        if len(panel):
            # Plot every finite pair as density, with no sampling or new edge filter.
            collection = ax.hexbin(panel[xcol], panel[ycol], gridsize=45, mincnt=1,
                                   extent=(-xlim, xlim, -ylim, ylim), cmap="viridis")
            collections.append(collection)
        ax.axhline(0, color="#64748b", lw=0.8)
        ax.axvline(0, color="#64748b", lw=0.8)
        ax.set(xlim=(-xlim, xlim), ylim=(-ylim, ylim),
               xticks=np.linspace(-xlim, xlim, 5), yticks=np.linspace(-ylim, ylim, 5),
               xlabel="Responding-gene expression (log2FC vs control)",
               ylabel="Responding-protein VIPER activity vs control",
               title=f"{timepoint}: {len(panel):,} pairs | same sign {summary['same_sign_fraction_nonzero']:.1%}")
    maximum = max(float(c.get_array().max()) for c in collections)
    for collection in collections:
        collection.set_norm(mpl.colors.LogNorm(vmin=1, vmax=max(maximum, 2)))
    colorbar_ax = fig.add_axes([0.92, 0.20, 0.015, 0.64])
    fig.colorbar(collections[0], cax=colorbar_ax, label="Pairs per hexagon (log scale)")
    fig.suptitle(f"Expression–activity response comparison | {source or 'all perturbations'}")
    fig.text(0.5, 0.015, "Sign agreement is descriptive; exact zeros excluded from percentage. Small effects may have unstable signs.\n"
             "No significance calls or direct-regulation claims; expression and VIPER are derived from the same transcriptome.",
             ha="center", fontsize=9)
    fig.subplots_adjust(left=0.08, right=0.87, bottom=0.19, top=0.86, wspace=0.30)
    return fig, pd.DataFrame(summaries)


def load_bonsai_input_matrices(data_root, source_dataset, timepoint):
    """Read 07b inputs with the alignment, provenance and exclusions used in 08b."""
    from pathlib import Path

    data_root = Path(data_root)
    signature_path = (data_root / "analysis/02b_pyviper_metacell_signature_generation/matrices"
                      / "HT29_TReK_legacy_assigned_feature_name_pyviper_metacell_log2fc_signature.h5ad")
    activity_path = data_root / "VIPER_activity/HT29_TReK_metacell_matched_interactome_pyviper_activity.h5ad"
    for path in (signature_path, activity_path):
        if not path.is_file():
            raise FileNotFoundError(f"Required existing 07b input missing: {path}")
    print("Preparing Bonsai inputs from selected dataset:", source_dataset, data_root, flush=True)
    signature = ad.read_h5ad(signature_path)
    inferred = ad.read_h5ad(activity_path)
    # Preserve the existing uncentered aREA activity interpretation and dataset provenance.
    provenance = inferred.uns["ht29_trek_pyviper"]
    if (provenance["source_dataset"] != source_dataset
            or Path(provenance["signature_input_h5ad"]) != signature_path
            or provenance["signature_centering"] != "none" or provenance["enrichment"] != "area"):
        raise ValueError("Activity provenance does not match the selected uncentered aREA workflow.")
    if data_root not in Path(provenance["interactome_path"]).parents:
        raise ValueError("Activity interactome belongs to another dataset.")
    for obj in (signature, inferred):
        if not obj.obs_names.is_unique or not obj.var_names.is_unique:
            raise ValueError("Duplicate matrix identifiers; resolve before alignment.")
    shared = signature.obs_names.intersection(inferred.obs_names)
    features = inferred.var_names.intersection(signature.var_names)
    for label, obj in (("expression", signature), ("activity", inferred)):
        print(f"{label}: signatures retained={len(shared)}, dropped={obj.n_obs - len(shared)}; "
              f"features retained={len(features)}, dropped={obj.n_vars - len(features)}", flush=True)
    if shared.empty or features.empty:
        raise ValueError("No shared guide signatures or regulator features.")
    # Keep signature row order and activity feature order, exactly as in notebook 08b.
    metadata = signature.obs.loc[shared].copy()
    keys = ("timepoint", "legacy_assigned_feature_name", "legacy_silenced_gene")
    for key in keys:
        if not metadata[key].astype(str).equals(inferred.obs.loc[shared, key].astype(str)):
            raise ValueError(f"Mismatched metadata: {key}")
    excluded = {"CONTROL", "NA", "UNASSIGNED", "LEGACY_MISSING", "MULTIPLE_GUIDES",
                "MULTI_GUIDE_MULTI_GENE", "nan", "None"}
    valid = ~metadata.legacy_silenced_gene.astype(str).isin(excluded)
    print("Target-label exclusions:", int((~valid).sum()), flush=True)
    metadata = metadata.loc[valid & metadata.timepoint.astype(str).eq(timepoint)].copy()
    expression = pd.DataFrame(to_dense(signature[metadata.index, features].X),
                              index=metadata.index, columns=features)
    activity = pd.DataFrame(to_dense(inferred[metadata.index, features].X),
                            index=metadata.index, columns=features)
    # The shared export helper checks missing labels, duplicate guides and invalid features.
    return expression, activity, metadata, signature_path, activity_path


def audit_bonsai_inputs(expression, activity, metadata, timepoints=("1d", "4d"),
                        layers=("expression", "activity")):
    """Audit paired guide matrices without dropping, imputing, or scaling features."""
    if not expression.index.equals(activity.index) or not expression.index.equals(metadata.index):
        raise ValueError("Expression, activity, and metadata rows must match exactly.")
    if not expression.columns.equals(activity.columns):
        raise ValueError("Expression and activity feature order must match exactly.")
    if not metadata.index.is_unique or not expression.columns.is_unique:
        raise ValueError("Guide-signature and feature identifiers must be unique.")
    keys = ["timepoint", "legacy_assigned_feature_name", "legacy_silenced_gene"]
    if metadata[keys].isna().any().any() or metadata.duplicated(keys[:2]).any():
        raise ValueError("Expected one complete record per guide and timepoint.")
    records = []
    for timepoint in timepoints:
        rows = metadata.timepoint.astype(str).eq(timepoint)
        for layer in layers:
            frame = {"expression": expression, "activity": activity}[layer]
            values = frame.loc[rows].to_numpy(dtype=float)
            finite = np.isfinite(values).all(axis=0)
            constant = np.ptp(values, axis=0) == 0 if len(values) else np.ones(values.shape[1], dtype=bool)
            records.append({"timepoint": timepoint, "layer": layer, "n_guides": len(values),
                            "n_features": values.shape[1], "nonfinite_features": int((~finite).sum()),
                            "constant_features": int(constant.sum()),
                            "constant_examples": frame.columns[constant].to_list()[:10],
                            "nonfinite_examples": frame.columns[~finite].to_list()[:10],
                            "ready": len(values) >= 3 and finite.all() and not constant.any()})
    return pd.DataFrame(records)


def export_bonsai_inputs(expression, activity, metadata, output_dir, source_dataset,
                         signature_path, activity_path, timepoints=("1d", "4d"),
                         layers=("expression", "activity")):
    """Write selected feature-by-guide inputs and reversible leaf annotations."""
    import json
    from pathlib import Path

    audit = audit_bonsai_inputs(expression, activity, metadata, timepoints, layers)
    if not audit.ready.all():
        raise ValueError("Bonsai input audit failed; resolve missing/constant features explicitly.\n" + audit.to_string(index=False))
    output_dir = Path(output_dir)
    # Allow adding new timepoints/layers, but never overwrite an existing run.
    folders = [output_dir / f"{t}_{layer}" for t in timepoints for layer in layers]
    if any(folder.exists() for folder in folders):
        raise FileExistsError("Requested Bonsai input directory already exists; reuse or inspect it.")
    output_dir.mkdir(parents=True, exist_ok=True)
    records = []
    for timepoint in timepoints:
        rows = metadata.timepoint.astype(str).eq(timepoint)
        annotations = metadata.loc[rows].copy()
        # Opaque Newick-safe IDs preserve the original signature and guide IDs in annotations.
        annotations.insert(0, "original_signature_id", annotations.index.astype(str))
        leaf_ids = [f"leaf_{i:06d}" for i in range(len(annotations))]
        annotations.insert(0, "cellID", leaf_ids)
        for layer in layers:
            frame = {"expression": expression, "activity": activity}[layer]
            folder = output_dir / f"{timepoint}_{layer}"
            folder.mkdir()
            values = frame.loc[rows]
            values.T.to_csv(folder / "features.txt", sep="\t", index=False, header=False, float_format="%.17g")
            (folder / "cellID.txt").write_text("\n".join(leaf_ids) + "\n")
            (folder / "geneID.txt").write_text("\n".join(values.columns.astype(str)) + "\n")
            annotation_dir = folder / "annotations"
            annotation_dir.mkdir()
            annotations.to_csv(annotation_dir / "guides.tsv", sep="\t", index=False)
            manifest = {"dataset_label": f"{source_dataset}_{timepoint}_{layer}",
                        "source_dataset": source_dataset, "timepoint": timepoint, "layer": layer,
                        "signature_path": str(signature_path), "activity_path": str(activity_path),
                        "n_guides": len(values), "n_features": values.shape[1],
                        "uncertainty_mode": "exploratory_small_error", "standard_deviations_supplied": False,
                        "feature_scaling": "none; Bonsai applies only a common scalar with rescale_by_var=False",
                        "zscore_cutoff": -1, "rescale_by_var": False}
            (folder / "input_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
            records.append({"timepoint": timepoint, "layer": layer, "input_dir": folder})
    return pd.DataFrame(records)


def bonsai_run_status(input_dir):
    """Report on-disk readiness without treating an unfinished run as a failure."""
    from pathlib import Path

    folder = Path(input_dir)
    inputs = ("features.txt", "cellID.txt", "geneID.txt",
              "annotations/guides.tsv", "input_manifest.json")
    if not folder.exists():
        return "Inputs missing: the SLURM job prepares them from the existing 07b matrices."
    missing = [name for name in inputs if not (folder / name).is_file()]
    if missing:
        return "Incomplete inputs: " + ", ".join(missing)
    # The reader needs all three final files, not just the edge list.
    finals = list((folder / "results").glob("final_bonsai*/edgeInfo.txt"))
    if len(finals) > 1:
        return "Ambiguous results: multiple final trees; inspect the run directory."
    if finals and all((finals[0].parent / name).is_file()
                      for name in ("vertInfo.txt", "metadata.json")):
        return "Ready to load"
    if (folder / "bonsai_config.yaml").exists() or (folder / "results").exists():
        return "Started but no complete tree: check job status and Bonsai logs."
    return "Inputs ready: submit the section 9.2 SLURM job."


def read_bonsai_tree(input_dir):
    """Read and validate one completed Bonsai tree against its exported guide/feature IDs."""
    import json
    from pathlib import Path

    folder = Path(input_dir)
    finals = list((folder / "results").glob("final_bonsai*/edgeInfo.txt"))
    if len(finals) != 1:
        raise ValueError(f"Expected one completed Bonsai tree in {folder}; found {len(finals)}.")
    result_dir = finals[0].parent
    edges = pd.read_csv(finals[0], sep="\t", header=None, names=["left", "right", "length"])
    vertices = pd.read_csv(result_dir / "vertInfo.txt", sep="\t", dtype={"vertName": str})
    annotations = pd.read_csv(folder / "annotations/guides.tsv", sep="\t", dtype={"cellID": str})
    exported_genes = (folder / "geneID.txt").read_text().splitlines()
    result_metadata = json.loads((result_dir / "metadata.json").read_text())
    if result_metadata["geneIds"] != exported_genes:
        raise ValueError("Bonsai changed the feature universe; resolve before comparing trees.")
    if not np.isfinite(edges.length).all() or edges.length.lt(0).any():
        raise ValueError("Tree contains invalid branch lengths.")
    graph = nx.from_pandas_edgelist(edges, "left", "right", edge_attr="length")
    if not nx.is_tree(graph):
        raise ValueError("Bonsai result is not a connected tree.")
    leaves = vertices.loc[vertices.vertName.isin(annotations.cellID)]
    if set(leaves.vertName) != set(annotations.cellID) or leaves.vertName.duplicated().any():
        raise ValueError("Tree leaves do not match exported guide IDs.")
    if any(graph.degree[node] != 1 for node in leaves.vertInd):
        raise ValueError("A guide was mapped to an internal node.")
    annotations = annotations.merge(leaves[["vertInd", "vertName"]], left_on="cellID", right_on="vertName", validate="one_to_one")
    return graph, annotations, result_dir


def bonsai_guide_diagnostics(graph, annotations, frame, k=10):
    """Compare in-sample guide neighborhoods with Euclidean and linkage baselines."""
    from scipy.cluster.hierarchy import linkage, cophenet
    from scipy.spatial.distance import pdist, squareform

    values = frame.loc[annotations.original_signature_id].to_numpy(dtype=float)
    condensed = pdist(values)
    distances = squareform(condensed)
    # Average linkage is a transparent baseline on the same unchanged coordinates.
    baseline = squareform(cophenet(linkage(condensed, method="average")))
    nodes = annotations.vertInd.to_list()
    tree_distances = np.empty_like(distances)
    for i, node in enumerate(nodes):
        lengths = nx.single_source_dijkstra_path_length(graph, node, weight="length")
        tree_distances[i] = [lengths[other] for other in nodes]
    targets = annotations.legacy_silenced_gene.to_numpy()
    k = min(k, len(targets) - 1)
    records = []
    # Use target sizes to report the random-neighbor expectation; exclude singleton targets from summaries.
    available = np.array([(targets == target).sum() - 1 for target in targets])
    for label, matrix in (("Bonsai", tree_distances), ("Euclidean", distances), ("Average linkage", baseline)):
        np.fill_diagonal(matrix, np.inf)
        neighbors = np.argsort(matrix, axis=1, kind="stable")[:, :k]
        fractions = (targets[neighbors] == targets[:, None]).mean(axis=1)
        eligible = available > 0
        records.append({"method": label, "k": k, "n_multi_guide_queries": int(eligible.sum()),
                        "same_target_neighbor_fraction": float(fractions[eligible].mean()),
                        "random_neighbor_expectation": float((available[eligible] / (len(targets) - 1)).mean())})
        np.fill_diagonal(matrix, 0)
    return pd.DataFrame(records), tree_distances


def summarize_bonsai_branch(graph, annotations, frame, edge, n_features=15):
    """Describe both sides of a user-selected undirected branch using observed scores."""
    left, right = edge
    if not graph.has_edge(left, right):
        raise ValueError("Select a real (left, right) edge from edgeInfo.txt.")
    split = graph.copy()
    split.remove_edge(left, right)
    left_nodes = nx.node_connected_component(split, left)
    membership = annotations.vertInd.isin(left_nodes)
    if membership.all() or not membership.any():
        raise ValueError("Both sides must contain measured guide leaves.")
    values = frame.loc[annotations.original_signature_id]
    # These are descriptive program differences, not independent marker tests or driver calls.
    a, b = values.iloc[np.flatnonzero(membership)], values.iloc[np.flatnonzero(~membership)]
    table = pd.DataFrame({"side_A_median": a.median(), "side_B_median": b.median()})
    table["A_minus_B"] = table.side_A_median - table.side_B_median
    table = table.loc[table.A_minus_B.abs().sort_values(ascending=False).index].head(n_features)
    counts = pd.crosstab(annotations.legacy_silenced_gene, np.where(membership, "A", "B"))
    return table, counts


def plot_bonsai_neighborhood(trees, selected_leaf_ids, title, focus_target):
    """Compare unrooted subtree topology on matched guide leaves in both layers."""
    leaf_ids = sorted(selected_leaf_ids)
    angles = np.linspace(0, 2 * np.pi, len(leaf_ids), endpoint=False)
    leaf_positions = {leaf: np.array([np.cos(a), np.sin(a)]) for leaf, a in zip(leaf_ids, angles)}
    fig, axes = plt.subplots(1, len(trees), figsize=(8 * len(trees), 8), squeeze=False)
    for ax, (layer, (graph, annotations)) in zip(axes[0], trees.items()):
        selected = annotations.set_index("cellID").loc[leaf_ids]
        nodes = selected.vertInd.to_list()
        # Retain real internal vertices along connecting paths; no artificial regulatory edges.
        retained = set(nodes)
        for node in nodes[1:]:
            retained.update(nx.shortest_path(graph, nodes[0], node))
        subgraph = graph.subgraph(retained).copy()
        fixed = {int(row.vertInd): leaf_positions[leaf] for leaf, row in selected.iterrows()}
        positions = nx.spring_layout(subgraph, pos=fixed, fixed=nodes, seed=42, weight=None)
        nx.draw_networkx_edges(subgraph, positions, ax=ax, edge_color="#94a3b8", width=1)
        internal = list(retained.difference(nodes))
        nx.draw_networkx_nodes(subgraph, positions, nodelist=internal, node_size=12, node_color="#64748b", ax=ax)
        colors = ["#8b5cf6" if target == focus_target else "#cbd5e1" for target in selected.legacy_silenced_gene]
        nx.draw_networkx_nodes(subgraph, positions, nodelist=nodes, node_size=90, node_color=colors, ax=ax)
        for leaf, row in selected.iterrows():
            point = leaf_positions[leaf] * 1.13
            alignment = "left" if point[0] > 0.1 else "right" if point[0] < -0.1 else "center"
            ax.text(*point, f"{row.legacy_silenced_gene}\n{row.legacy_assigned_feature_name}",
                    ha=alignment, va="center", fontsize=7)
        ax.set(title=f"{layer}: {len(nodes)} matched guides", xlim=(-1.65, 1.65), ylim=(-1.65, 1.65), aspect="equal")
        ax.set_axis_off()
    fig.suptitle(title)
    fig.text(0.5, 0.04, f"Purple: {focus_target} guides. Gray: neighboring guides. Small dots: inferred internal nodes.\n"
             "Unrooted response-tree topology; drawn edge lengths are not fitted distances or causal directions.", ha="center", fontsize=10)
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.13, top=0.91)
    return fig


def plot_full_activity_network(effect_tables, source, label_count=20):
    """Draw every finite off-diagonal response for one perturbation, without an edge cap."""
    from matplotlib.collections import LineCollection

    parts = []
    for timepoint, table in effect_tables.items():
        part = table.loc[table.source_target.eq(source) & table.responding_regulator.ne(source)].copy()
        part["timepoint"] = timepoint
        parts.append(part)
    view = pd.concat(parts, ignore_index=True)
    measured = view.loc[np.isfinite(view.activity_change_after_knockdown)]
    if measured.empty:
        raise ValueError(f"No measured responses for {source}.")
    # Keep all responders, including those unavailable at one endpoint, in identical positions.
    responders = sorted(view.responding_regulator.unique())
    angles = np.linspace(0, 2 * np.pi, len(responders), endpoint=False)
    positions = dict(zip(responders, np.column_stack((np.cos(angles), np.sin(angles)))))
    limit = max(measured.activity_change_after_knockdown.abs().max(), 1e-9)
    norm = mpl.colors.Normalize(-limit, limit)
    cmap = plt.get_cmap("coolwarm")
    ranks = measured.assign(magnitude=measured.activity_change_after_knockdown.abs())
    labels = set(ranks.groupby("responding_regulator").magnitude.max().nlargest(label_count).index)
    fig, axes = plt.subplots(1, len(effect_tables), figsize=(12 * len(effect_tables), 12), squeeze=False)
    for ax, timepoint in zip(axes[0], effect_tables):
        panel = measured.loc[measured.timepoint.eq(timepoint)].sort_values(
            "activity_change_after_knockdown", key=lambda x: x.abs())
        ends = np.array([positions[g] for g in panel.responding_regulator]).reshape(-1, 2)
        values = panel.activity_change_after_knockdown.to_numpy()
        # Batched spokes avoid thousands of expensive arrow patches. Direction is center → rim.
        segments = np.stack((np.zeros_like(ends), ends), axis=1)
        ax.add_collection(LineCollection(segments, colors=cmap(norm(values)), linewidths=0.2 + 1.2 * abs(values) / limit, alpha=0.45))
        ax.scatter(ends[:, 0], ends[:, 1], c=values, cmap=cmap, norm=norm, s=8, zorder=3)
        ax.scatter(0, 0, s=500, color="#ddd3ed", edgecolor="#334155", zorder=4)
        ax.text(0, -0.08, source, ha="center", va="top", fontweight="bold", zorder=5)
        for gene in labels:
            x, y = positions[gene] * 1.08
            ax.text(x, y, gene, fontsize=8, ha="left" if x > 0 else "right")
        unavailable = len(responders) - len(panel)
        ax.set(title=f"{timepoint}: {len(panel):,} measured responses; {unavailable:,} unavailable", xlim=(-1.4, 1.4), ylim=(-1.4, 1.4), aspect="equal")
        ax.set_axis_off()
    fig.suptitle(f"{source} knockdown → all measured protein-activity responses", fontsize=17)
    fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes.ravel().tolist(), shrink=0.55, label="VIPER activity change: decrease (blue) / increase (red)")
    fig.text(0.5, 0.03, f"Direction: center → rim. All finite responses, including zeros; no significance filter. Labels: top {label_count} by |effect| across endpoints.\nSpoke width: |effect|. These are perturbation responses, not confirmed direct regulatory interactions.", ha="center")
    return fig, view


def summarize_incoming_reciprocal_effects(effect_tables, focus):
    """Pair partner-KD → focus activity with focus-KD → partner activity at each endpoint."""
    partners = sorted(set().union(*(set(t.source_target) for t in effect_tables.values())) - {focus})
    if not partners:
        raise ValueError("No other perturbations are available for reciprocal analysis.")
    fields = ["activity_change_after_knockdown", "n_guides", "n_measured_guides",
              "n_negative", "n_positive", "n_zero", "guide_sign_agreement",
              "source_expression_log2fc", "source_self_activity", "response_expression_log2fc",
              "aracne_edge_present", "aracne_mor", "aracne_likelihood"]
    parts = []
    for timepoint, table in effect_tables.items():
        sources, responses = set(table.source_target), set(table.responding_regulator)
        paired = pd.DataFrame({"partner": partners})
        # Reindex to all perturbed targets; missing interventions/readouts stay explicitly missing.
        for direction, subset, key in (
            ("incoming", table.loc[table.responding_regulator.eq(focus) & table.source_target.ne(focus)], "source_target"),
            ("outgoing", table.loc[table.source_target.eq(focus) & table.responding_regulator.ne(focus)], "responding_regulator"),
        ):
            columns = [c for c in fields if c in subset]
            selected = subset[[key, *columns]].rename(columns={key: "partner"})
            selected = selected.rename(columns={c: f"{direction}_{c}" for c in columns})
            selected[f"{direction}_record_present"] = True
            paired = paired.merge(selected, on="partner", how="left", validate="one_to_one")
            present = paired[f"{direction}_record_present"].eq(True)
            measured = np.isfinite(paired[f"{direction}_activity_change_after_knockdown"])
            if direction == "incoming":
                intervention = paired.partner.isin(sources)
                readout = pd.Series(focus in responses, index=paired.index)
                unavailable = ("partner perturbation unavailable", "focus activity unavailable")
            else:
                intervention = pd.Series(focus in sources, index=paired.index)
                readout = paired.partner.isin(responses)
                unavailable = ("focus perturbation unavailable", "partner activity unavailable")
            paired[f"{direction}_status"] = np.select(
                [~intervention, ~readout, ~present, ~measured],
                [*unavailable, "edge record unavailable", "nonfinite activity"], default="measured",
            )
            paired[f"{direction}_record_present"] = present
        incoming = paired.incoming_activity_change_after_knockdown
        outgoing = paired.outgoing_activity_change_after_knockdown
        # Response-sign patterns are descriptive; they are not feedback or epistasis calls.
        finite = np.isfinite(incoming) & np.isfinite(outgoing)
        paired["reciprocal_pattern"] = np.select(
            [~finite, incoming.eq(0) | outgoing.eq(0), np.sign(incoming).eq(np.sign(outgoing))],
            ["reciprocal unavailable", "zero in one or both", "same-sign responses"],
            default="opposite-sign responses",
        )
        paired.insert(0, "timepoint", timepoint)
        parts.append(paired)
    result = pd.concat(parts, ignore_index=True)
    # Rank only incoming responses, once across endpoints; no biological cutoff is imposed.
    ranks = result.assign(magnitude=result.incoming_activity_change_after_knockdown.abs())
    ranks = ranks.loc[np.isfinite(ranks.magnitude)].groupby("partner").magnitude.max()
    ranks = ranks.rename("max_abs_incoming_effect").reset_index().sort_values(
        ["max_abs_incoming_effect", "partner"], ascending=[False, True], kind="stable")
    ranks["incoming_display_rank"] = np.arange(1, len(ranks) + 1)
    result = result.merge(ranks, on="partner", how="left", validate="many_to_one")
    return result.sort_values(["incoming_display_rank", "partner", "timepoint"], na_position="last")


def select_incoming_reciprocal_view(reciprocal_table, focus, n_partners=8, partners=None):
    """Select a fixed partner set for display and restore both directed edge records."""
    if partners is None:
        ranked = reciprocal_table.loc[reciprocal_table.incoming_display_rank.notna()]
        partners = ranked.drop_duplicates("partner").sort_values("incoming_display_rank").head(n_partners).partner.tolist()
    else:
        partners = list(dict.fromkeys(partners))
        unknown = set(partners) - set(reciprocal_table.partner)
        if unknown:
            raise ValueError(f"Partners are not experimental perturbation targets: {sorted(unknown)}")
    if not partners:
        raise ValueError(f"No finite incoming effects on {focus}; inspect measurement status before plotting.")
    selected = reciprocal_table.loc[reciprocal_table.partner.isin(partners)].copy()
    # Build the existing plotting schema, preserving missing and zero reverse effects.
    parts = []
    for direction in ("incoming", "outgoing"):
        prefix = direction + "_"
        columns = [c for c in selected if c.startswith(prefix) and c != "incoming_display_rank"]
        edges = selected[["timepoint", "partner", *columns]].rename(
            columns={c: c[len(prefix):] for c in columns})
        edges["source_target"] = edges.partner if direction == "incoming" else focus
        edges["responding_regulator"] = focus if direction == "incoming" else edges.partner
        edges["direction"] = direction
        parts.append(edges)
    return partners, pd.concat(parts, ignore_index=True)


def plot_reciprocal_activity_heatmap(reciprocal_table, partners, focus):
    """Show signed scores and agreeing/measured guide counts with one scale across endpoints."""
    timepoints = reciprocal_table.timepoint.unique()
    subset = reciprocal_table.loc[reciprocal_table.partner.isin(partners)]
    values = subset[["incoming_activity_change_after_knockdown", "outgoing_activity_change_after_knockdown"]].to_numpy()
    finite = values[np.isfinite(values)]
    if not len(finite):
        raise ValueError("No finite reciprocal measurements for this display.")
    limit = max(float(np.abs(finite).max()), 1e-9)
    cmap = plt.get_cmap("coolwarm").copy()
    cmap.set_bad("#d1d5db")
    height = max(5, 0.7 * len(partners) + 2.8)
    fig, axes = plt.subplots(1, len(timepoints), figsize=(7 * len(timepoints), height), squeeze=False)
    short_status = {"partner perturbation unavailable": "No partner KD",
                    "focus perturbation unavailable": f"No {focus} KD",
                    "focus activity unavailable": f"No {focus} readout",
                    "partner activity unavailable": "No partner readout",
                    "edge record unavailable": "No edge record", "nonfinite activity": "NA score"}
    for ax, timepoint in zip(axes[0], timepoints):
        panel = subset.loc[subset.timepoint.eq(timepoint)].set_index("partner").loc[partners]
        matrix = panel[["incoming_activity_change_after_knockdown", "outgoing_activity_change_after_knockdown"]].to_numpy()
        matrix = np.ma.masked_invalid(matrix)
        image = ax.imshow(matrix, cmap=cmap, vmin=-limit, vmax=limit, aspect="auto")
        for row, partner in enumerate(partners):
            for col, direction in enumerate(("incoming", "outgoing")):
                record = panel.loc[partner]
                score = record[f"{direction}_activity_change_after_knockdown"]
                status = record[f"{direction}_status"]
                if status == "measured":
                    sign = "negative" if score < 0 else "positive" if score > 0 else "zero"
                    agreeing = int(record[f"{direction}_n_{sign}"])
                    measured = int(record[f"{direction}_n_measured_guides"])
                    text = f"{score:+.2f}\n{agreeing}/{measured} guides"
                else:
                    text = short_status[status]
                color = "white" if np.isfinite(score) and abs(score) > 0.65 * limit else "black"
                ax.text(col, row, text, ha="center", va="center", fontsize=9, color=color)
        ax.set_xticks([0, 1], [f"Partner KD →\n{focus} activity", f"{focus} KD →\npartner activity"])
        ax.set_yticks(range(len(partners)), partners)
        ax.set(title=str(timepoint), xlabel="Measured perturbation → activity direction", ylabel="Partner target")
    fig.suptitle(f"{focus}: incoming and reverse activity responses")
    fig.subplots_adjust(left=0.12, right=0.86, bottom=0.31, top=0.88, wspace=0.55)
    cax = fig.add_axes([0.90, 0.33, 0.018, 0.46])
    fig.colorbar(image, cax=cax).set_label("VIPER activity change: decrease (blue) / increase (red)")
    fig.text(0.5, 0.035, "Gray: unavailable measurements; white near zero: measured small responses.\n"
             "Counts: guides matching the median sign / measured guides (zero counts for a zero median).\n"
             "Partner selection uses incoming effects across endpoints. Descriptive responses; no significance or feedback call.",
             ha="center", fontsize=9)
    return fig


def expand_reciprocal_activity_neighborhood(effect_tables, focus, first_partners,
                                          depth=2, partners_per_node=2, min_abs_effect=0):
    """Expand on above-cutoff incoming effects; retrieve full measurements among selected targets."""
    targets = set().union(*(set(table.source_target) for table in effect_tables.values()))
    first_partners = list(dict.fromkeys(first_partners))
    if depth < 1 or partners_per_node < 1:
        raise ValueError("Expansion depth and partners per node must be positive display settings.")
    if not np.isfinite(min_abs_effect) or min_abs_effect < 0:
        raise ValueError("The activity display cutoff must be finite and nonnegative.")
    if focus in first_partners or set(first_partners) - targets:
        raise ValueError("First-layer partners must be other experimentally perturbed targets.")
    # Apply the same incoming-effect criterion to seeds and every subsequent layer.
    # A zero cutoff preserves the previous display, including manual missing seeds.
    if min_abs_effect > 0:
        qualifying = set()
        for table in effect_tables.values():
            incoming = table.responding_regulator.eq(focus) & table.source_target.isin(first_partners)
            incoming &= np.isfinite(table.activity_change_after_knockdown)
            incoming &= table.activity_change_after_knockdown.abs().ge(min_abs_effect)
            qualifying.update(table.loc[incoming, "source_target"])
        first_partners = [gene for gene in first_partners if gene in qualifying]
    layers = {focus: 0, **{gene: 1 for gene in first_partners}}
    selections = [{"parent": focus, "partner": gene, "layer": 1} for gene in first_partners]
    frontier = first_partners
    for layer in range(2, depth + 1):
        if not frontier:
            break
        candidates = []
        # Scan each full table once per layer, rather than once per frontier gene.
        for table in effect_tables.values():
            rows = table.responding_regulator.isin(frontier) & ~table.source_target.isin(layers)
            rows &= np.isfinite(table.activity_change_after_knockdown)
            rows &= table.activity_change_after_knockdown.abs().ge(min_abs_effect)
            candidate = table.loc[rows, ["source_target", "responding_regulator", "activity_change_after_knockdown"]].copy()
            candidate["magnitude"] = candidate.activity_change_after_knockdown.abs()
            candidates.append(candidate)
        ranks = pd.concat(candidates).groupby(["responding_regulator", "source_target"], as_index=False).magnitude.max()
        next_frontier = []
        for parent in frontier:
            ranked = ranks.loc[ranks.responding_regulator.eq(parent)].sort_values(
                ["magnitude", "source_target"], ascending=[False, True], kind="stable").head(partners_per_node)
            for row in ranked.itertuples():
                selections.append({"parent": parent, "partner": row.source_target, "layer": layer})
                next_frontier.append(row.source_target)
        frontier = list(dict.fromkeys(next_frontier))
        if not frontier:
            break
        layers.update({gene: layer for gene in frontier})
    nodes = pd.DataFrame({"gene": list(layers), "layer": list(layers.values())})
    selection_table = pd.DataFrame(selections, columns=["parent", "partner", "layer"])
    # Include every ordered off-diagonal pair, with missing records retained explicitly.
    pairs = pd.MultiIndex.from_product([nodes.gene, nodes.gene], names=["source_target", "responding_regulator"]).to_frame(index=False)
    pairs = pairs.loc[pairs.source_target.ne(pairs.responding_regulator)]
    parts = []
    for timepoint, table in effect_tables.items():
        selected = table.loc[table.source_target.isin(layers) & table.responding_regulator.isin(layers)].copy()
        selected = selected.drop(columns="timepoint", errors="ignore")
        selected["record_present"] = True
        edges = pairs.merge(selected, on=["source_target", "responding_regulator"], how="left", validate="one_to_one")
        present = edges.record_present.eq(True)
        intervention = edges.source_target.isin(set(table.source_target))
        readout = edges.responding_regulator.isin(set(table.responding_regulator))
        finite = np.isfinite(edges.activity_change_after_knockdown)
        edges["status"] = np.select(
            [~intervention, ~readout, ~present, ~finite],
            ["source perturbation unavailable", "response activity unavailable", "edge record unavailable", "nonfinite activity"],
            default="measured",
        )
        edges["record_present"] = present
        edges["source_layer"] = edges.source_target.map(layers)
        edges["response_layer"] = edges.responding_regulator.map(layers)
        edges.insert(0, "timepoint", timepoint)
        parts.append(edges)
    return nodes, selection_table, pd.concat(parts, ignore_index=True)


def select_expanded_reciprocal_edges(edges, selection_table, n_cross_pairs=10, min_abs_effect=0):
    """Keep expansion pairs and qualifying cross-pairs, including their weak/missing counterparts."""
    if n_cross_pairs < 0:
        raise ValueError("The cross-pair display limit cannot be negative.")
    if not np.isfinite(min_abs_effect) or min_abs_effect < 0:
        raise ValueError("The activity display cutoff must be finite and nonnegative.")
    expansion = set(zip(selection_table.partner, selection_table.parent))
    required = expansion | {(right, left) for left, right in expansion}
    pairs = pd.Series(list(zip(edges.source_target, edges.responding_regulator)), index=edges.index, dtype=object)
    # Rank undirected cross-pairs jointly over both directions and timepoints.
    cross = edges.loc[~pairs.isin(required) & np.isfinite(edges.activity_change_after_knockdown)].copy()
    # Rank only qualifying cross-pairs; retain their full counterpart records below.
    cross = cross.loc[cross.activity_change_after_knockdown.abs().ge(min_abs_effect)]
    endpoints = [sorted(pair) for pair in zip(cross.source_target, cross.responding_regulator)]
    cross["left"] = [pair[0] for pair in endpoints]
    cross["right"] = [pair[1] for pair in endpoints]
    cross["magnitude"] = cross.activity_change_after_knockdown.abs()
    ranks = cross.groupby(["left", "right"], as_index=False).magnitude.max().sort_values(
        ["magnitude", "left", "right"], ascending=[False, True, True], kind="stable").head(n_cross_pairs)
    extra = set(zip(ranks.left, ranks.right))
    kept = required | extra | {(right, left) for left, right in extra}
    view = edges.loc[pairs.isin(kept)].copy()
    selected_pairs = pd.Series(list(zip(view.source_target, view.responding_regulator)), index=view.index, dtype=object)
    view["display_role"] = np.select(
        [selected_pairs.isin(expansion), selected_pairs.isin(required)],
        ["incoming expansion", "reverse expansion"], default="cross-link",
    )
    return view


def reciprocal_layer_positions(nodes):
    """Place display layers on fixed concentric rings shared by all timepoint panels."""
    positions = {}
    for layer, group in nodes.groupby("layer", sort=True):
        if layer == 0:
            positions.update({gene: np.array([0., 0.]) for gene in group.gene})
            continue
        angles = np.linspace(0, 2 * np.pi, len(group), endpoint=False) + np.pi / 2
        positions.update({gene: layer * np.array([np.cos(angle), np.sin(angle)])
                          for gene, angle in zip(group.gene, angles)})
    return positions


def plot_expanded_activity_matrix(edges, nodes, focus):
    """Display all directed activity responses among selected nodes with a shared signed scale."""
    timepoints = edges.timepoint.unique()
    genes = nodes.gene.tolist()
    finite = edges.loc[np.isfinite(edges.activity_change_after_knockdown), "activity_change_after_knockdown"]
    if finite.empty:
        raise ValueError("No finite responses among the displayed nodes.")
    limit = max(float(finite.abs().max()), 1e-9)
    cmap = plt.get_cmap("coolwarm").copy()
    cmap.set_bad("#cbd5e1")
    size = max(8, 0.35 * len(genes) + 3)
    fig, axes = plt.subplots(1, len(timepoints), figsize=(size * len(timepoints), size), squeeze=False)
    for ax, timepoint in zip(axes[0], timepoints):
        panel = edges.loc[edges.timepoint.eq(timepoint)]
        matrix = panel.pivot(index="source_target", columns="responding_regulator",
                             values="activity_change_after_knockdown").reindex(index=genes, columns=genes)
        image = ax.imshow(np.ma.masked_invalid(matrix.to_numpy()), cmap=cmap, vmin=-limit, vmax=limit)
        for i in range(len(genes)):
            ax.text(i, i, "×", ha="center", va="center", fontsize=8, color="#475569")
        boundaries = nodes.groupby("layer", sort=True).size().cumsum().iloc[:-1] - 0.5
        for boundary in boundaries:
            ax.axhline(boundary, color="white", linewidth=1)
            ax.axvline(boundary, color="white", linewidth=1)
        ax.set_xticks(range(len(genes)), genes, rotation=90, fontsize=8)
        ax.set_yticks(range(len(genes)), genes, fontsize=8)
        ax.set(title=str(timepoint), xlabel="Responding regulator activity", ylabel="Knocked-down target")
    fig.suptitle(f"{focus} expanded neighborhood | all directed measurements")
    fig.subplots_adjust(left=0.12, right=0.89, bottom=0.24, top=0.90, wspace=0.48)
    cax = fig.add_axes([0.93, 0.29, 0.014, 0.51])
    fig.colorbar(image, cax=cax).set_label("VIPER activity change: decrease (blue) / increase (red)")
    fig.text(0.5, 0.035, "Rows: interventions; columns: activity readouts. Gray: unavailable; ×: self-responses excluded.\n"
             "White near zero: measured small responses. White separators mark display layers, not biological modules.\n"
             "All selected-node pairs retained; graph cross-link limits do not apply to this matrix.", ha="center", fontsize=9)
    return fig


def build_unified_activity_matrices(effect_tables):
    """Retain all perturbation targets/readouts and their original off-diagonal scores."""
    sources = sorted(set().union(*(set(t.source_target) for t in effect_tables.values())))
    responses = sorted(set().union(*(set(t.responding_regulator) for t in effect_tables.values())))
    genes = sorted(set(sources) | set(responses))
    nodes = pd.DataFrame({"gene": genes})
    nodes["is_perturbed"] = nodes.gene.isin(sources)
    matrices = {}
    for timepoint, table in effect_tables.items():
        # Missing interventions/readouts remain NaN; self-responses stay in the QC table.
        off_diagonal = table.loc[table.source_target.ne(table.responding_regulator)]
        matrices[timepoint] = off_diagonal.pivot(
            index="source_target", columns="responding_regulator",
            values="activity_change_after_knockdown",
        ).reindex(index=sources, columns=responses)
    return nodes, matrices


def unified_activity_layout(nodes, matrices, seed=42):
    """Use the full magnitude-weighted graph for a reproducible, unrooted spectral layout."""
    from scipy.sparse.linalg import eigsh

    genes = pd.Index(nodes.gene)
    weights = np.zeros((len(genes), len(genes)))
    for matrix in matrices.values():
        rows, cols = genes.get_indexer(matrix.index), genes.get_indexer(matrix.columns)
        values = matrix.to_numpy()
        # Zero denotes no geometric attraction only; original missing/zero scores are intact.
        magnitudes = np.where(np.isfinite(values), np.abs(values), 0.)
        weights[np.ix_(rows, cols)] = np.maximum(weights[np.ix_(rows, cols)], magnitudes)
    # Layout alone ignores direction/sign and takes max |effect| over both directions/endpoints.
    weights = np.maximum(weights, weights.T)
    np.fill_diagonal(weights, 0.)
    strength = weights.sum(axis=1)
    active = np.flatnonzero(strength > 0)
    isolated = np.flatnonzero(strength == 0)
    coordinates = np.zeros((len(genes), 2))
    rng = np.random.default_rng(seed)
    if len(active) > 3:
        adjacency = weights[np.ix_(active, active)]
        degree = strength[active] ** -0.5
        adjacency *= degree[:, None] * degree[None, :]
        # The top nontrivial normalized-adjacency eigenvectors give the display coordinates.
        values, vectors = eigsh(adjacency, k=3, which="LA", v0=rng.normal(size=len(active)), tol=1e-5)
        coordinates[active] = vectors[:, np.argsort(values)[::-1][1:3]]
        coordinates[active] -= coordinates[active].mean(axis=0)
        scale = np.max(np.abs(coordinates[active]))
        coordinates[active] /= max(scale, 1e-12)
        # Tiny reproducible jitter separates coincident vertices without defining new links.
        coordinates[active] += rng.normal(scale=0.004, size=(len(active), 2))
    elif len(active):
        angles = np.linspace(0, 2 * np.pi, len(active), endpoint=False)
        coordinates[active] = np.column_stack((np.cos(angles), np.sin(angles)))
    if len(isolated):
        # Nodes with only zero/missing responses are retained, placed outside the weighted layout.
        angles = np.linspace(0, 2 * np.pi, len(isolated), endpoint=False)
        coordinates[isolated] = 1.2 * np.column_stack((np.cos(angles), np.sin(angles)))
    positions = pd.DataFrame(coordinates, index=genes, columns=["x", "y"])
    positions["layout_strength"] = strength
    return positions


def _rasterize_unified_activity_edges(matrix, positions, limit, cutoff, extent,
                                    pixels=1000, batch_size=50000):
    """Render every qualifying directed edge in bounded batches, avoiding millions of artists."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.collections import LineCollection
    from matplotlib.figure import Figure

    values = matrix.to_numpy()
    finite = np.isfinite(values)
    eligible = finite & (np.abs(values) >= cutoff)
    eligible &= matrix.index.to_numpy()[:, None] != matrix.columns.to_numpy()[None, :]
    row, col = np.nonzero(eligible)
    scores = values[row, col]
    # Draw stronger arrows last, without discarding weaker measurements.
    order = np.argsort(np.abs(scores), kind="stable")
    source_xy = positions.loc[matrix.index, ["x", "y"]].to_numpy()
    response_xy = positions.loc[matrix.columns, ["x", "y"]].to_numpy()
    fig = Figure(figsize=(pixels / 100, pixels / 100), dpi=100, facecolor=(1, 1, 1, 0))
    canvas = FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-extent, extent), ylim=(-extent, extent))
    ax.set_axis_off()
    ax.patch.set_alpha(0)
    image = np.ones((pixels, pixels, 3), dtype=np.float32)
    cmap, norm = plt.get_cmap("coolwarm"), mpl.colors.Normalize(-limit, limit)
    for offset in range(0, len(order), batch_size):
        selected = order[offset:offset + batch_size]
        start, end = source_xy[row[selected]], response_xy[col[selected]]
        delta = end - start
        length = np.linalg.norm(delta, axis=1)
        unit = delta / np.maximum(length[:, None], 1e-12)
        perpendicular = np.column_stack((-unit[:, 1], unit[:, 0]))
        # Separate reverse directions slightly; place arrowheads before the destination node.
        shift = 0.003 * extent * perpendicular
        start, end = start + shift, end + shift
        tip = start + 0.82 * delta
        head = np.minimum(0.018 * extent, 0.12 * length)[:, None]
        left = tip - head * unit + 0.45 * head * perpendicular
        right = tip - head * unit - 0.45 * head * perpendicular
        segments = np.stack((np.stack((start, end), axis=1),
                             np.stack((left, tip), axis=1), np.stack((right, tip), axis=1)), axis=1)
        magnitude = np.abs(scores[selected]) / limit
        colors = cmap(norm(scores[selected]))
        colors[:, 3] = 0.04 + 0.50 * magnitude
        collection = LineCollection(segments.reshape(-1, 2, 2), colors=np.repeat(colors, 3, axis=0),
                                    linewidths=np.repeat(0.15 + magnitude, 3))
        ax.add_collection(collection)
        canvas.draw()
        overlay = np.asarray(canvas.buffer_rgba(), dtype=np.float32) / 255.
        alpha = overlay[:, :, 3:4]
        image = overlay[:, :, :3] * alpha + image * (1 - alpha)
        collection.remove()
        if (offset + batch_size) % 500000 == 0:
            print(f"  {min(offset + batch_size, len(order)):,}/{len(order):,} directed arrows rendered", flush=True)
    # Summary counts are for directed records, not the rendering's three arrow segments.
    off_diagonal = matrix.index.to_numpy()[:, None] != matrix.columns.to_numpy()[None, :]
    measured = finite & off_diagonal
    summary = {"measured": int(measured.sum()), "drawn": len(scores),
               "below_cutoff": int(measured.sum()) - len(scores),
               "unavailable": int((~finite & off_diagonal).sum()),
               "drawn_negative": int((scores < 0).sum()), "drawn_positive": int((scores > 0).sum()),
               "drawn_zero": int((scores == 0).sum())}
    return image, summary


def plot_unified_activity_network(nodes, matrices, positions, min_abs_activity=0.,
                                  label_count=25, label_genes=(), pixels=1000):
    """Draw the full dataset graph with optional edge trimming and a fixed, unrooted layout."""
    if not np.isfinite(min_abs_activity) or min_abs_activity < 0:
        raise ValueError("The activity display cutoff must be finite and nonnegative.")
    # A shared scale is computed before trimming, so full/trimmed views remain comparable.
    limit = max([1e-9] + [float(np.max(np.abs(m.to_numpy()[np.isfinite(m.to_numpy())])))
                         for m in matrices.values() if np.isfinite(m.to_numpy()).any()])
    extent = max(1., float(np.max(np.abs(positions[["x", "y"]].to_numpy())))) * 1.2
    labels = set(positions.layout_strength.nlargest(label_count).index) | (set(label_genes) & set(nodes.gene))
    fig, axes = plt.subplots(1, len(matrices), figsize=(12 * len(matrices), 12), squeeze=False)
    node_size = np.clip(1000 / np.sqrt(len(nodes)), 18, 180)
    summaries = []
    for ax, (timepoint, matrix) in zip(axes[0], matrices.items()):
        print(f"Rendering {timepoint}: all nodes, activity cutoff {min_abs_activity:g}", flush=True)
        image, summary = _rasterize_unified_activity_edges(matrix, positions, limit, min_abs_activity, extent, pixels)
        summaries.append({"timepoint": timepoint, **summary})
        ax.imshow(image, extent=(-extent, extent, -extent, extent), origin="upper")
        # All genes remain visible, including isolated vertices after optional trimming.
        available_sources = set(matrix.index[np.isfinite(matrix.to_numpy()).any(axis=1)])
        for perturbed, color, size in ((False, "#94a3b8", node_size / 2), (True, "#7c3aed", node_size)):
            genes = nodes.loc[nodes.is_perturbed.eq(perturbed), "gene"]
            xy = positions.loc[genes]
            face = [color if not perturbed or gene in available_sources else "white" for gene in genes]
            ax.scatter(xy.x, xy.y, s=size, c=face, edgecolors=color, linewidths=0.4, zorder=3)
        for gene in sorted(labels):
            x, y = positions.loc[gene, ["x", "y"]]
            ax.annotate(gene, (x, y), xytext=(4, 4), textcoords="offset points", fontsize=7,
                        bbox=dict(facecolor="white", edgecolor="none", alpha=0.65, pad=0.3), zorder=4)
        ax.set(title=f"{timepoint} | {summary['drawn']:,} drawn; {summary['below_cutoff']:,} below cutoff\n"
                     f"{summary['unavailable']:,} unavailable; {len(nodes):,} nodes retained",
               xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal")
        ax.set_axis_off()
    fig.suptitle(f"All perturbations → all measured regulator activities | cutoff {min_abs_activity:g}", fontsize=16)
    legend = [Line2D([0], [0], marker="o", color="#7c3aed", ls="none", label="Experimental perturbation target"),
              Line2D([0], [0], marker="o", color="#94a3b8", ls="none", label="Activity readout only"),
              Line2D([0], [0], marker="o", color="#7c3aed", markerfacecolor="white", ls="none",
                     label="Target without finite outgoing measurements at this endpoint")]
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.5, 0.16), ncol=3, frameon=False)
    cax = fig.add_axes([0.34, 0.12, 0.32, 0.018])
    fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-limit, limit), cmap="coolwarm"),
                 cax=cax, orientation="horizontal").set_label("Guide-median VIPER activity: decrease (blue) / increase (red)")
    fig.text(0.5, 0.025, f"Arrow: source knockdown → activity response. |score| >= {min_abs_activity:g}; no top-N edge cap.\n"
             f"Labels: top {label_count} weighted-degree nodes plus requested names; labels do not filter edges. "
             "Dense arrows overlap: use the matrix for direction.\n"
             "Unrooted display geometry; all responses are descriptive, not confirmed direct regulation.", ha="center", fontsize=9)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.23, top=0.88, wspace=0.07)
    return fig, pd.DataFrame(summaries)


def plot_unified_activity_matrix(matrices, positions):
    """Show all directed scores, ordering both axes by the common graph layout."""
    reference = next(iter(matrices.values()))
    ordered = positions.sort_values(["x", "y"], kind="stable").index
    sources, responses = ordered.intersection(reference.index, sort=False), ordered.intersection(reference.columns, sort=False)
    limit = max([1e-9] + [float(np.max(np.abs(m.to_numpy()[np.isfinite(m.to_numpy())])))
                         for m in matrices.values() if np.isfinite(m.to_numpy()).any()])
    cmap = plt.get_cmap("coolwarm").copy()
    cmap.set_bad("#cbd5e1")
    fig, axes = plt.subplots(1, len(matrices), figsize=(12 * len(matrices), 9), squeeze=False)
    for ax, (timepoint, matrix) in zip(axes[0], matrices.items()):
        values = matrix.loc[sources, responses].to_numpy()
        image = ax.imshow(np.ma.masked_invalid(values), aspect="auto", interpolation="nearest", cmap=cmap, vmin=-limit, vmax=limit)
        # Tick thinning limits text only: every source row and response column is included.
        for genes, set_ticks in ((responses, ax.set_xticks), (sources, ax.set_yticks)):
            ticks = np.unique(np.linspace(0, len(genes) - 1, min(30, len(genes)), dtype=int))
            set_ticks(ticks, genes[ticks], fontsize=7, rotation=90 if set_ticks == ax.set_xticks else 0)
        ax.set(title=f"{timepoint} | {len(sources):,} perturbations × {len(responses):,} activity readouts",
               xlabel="Responding regulator (common layout order)", ylabel="Knocked-down target (common layout order)")
    fig.suptitle("Dataset-wide directed activity responses | complete matrix, no magnitude filter")
    fig.subplots_adjust(left=0.08, right=0.89, bottom=0.24, top=0.87, wspace=0.30)
    cax = fig.add_axes([0.94, 0.28, 0.015, 0.52])
    fig.colorbar(image, cax=cax).set_label("Guide-median VIPER activity: decrease (blue) / increase (red)")
    fig.text(0.5, 0.025, "All target/readout pairs retained. Gray: unavailable or self-response excluded; neutral: measured near zero.\n"
             "Same row/column order and scale across endpoints. Spatial order does not establish a pathway or biological module.",
             ha="center", fontsize=9)
    return fig
