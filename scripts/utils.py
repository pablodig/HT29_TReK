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
            pathway,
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
            pathway,
            ha="left",
            va="center",
            fontsize=8,
            color=pathway_colors[pathway],
            weight="bold",
        )

    ax.set_title(f"{timepoint} response", pad=30, fontsize=13)
    ax.text(0.04, 1.005, "Perturbed target", ha="center", weight="bold")
    ax.text(0.96, 1.005, "Pathway proteins", ha="center", weight="bold")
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
            label="Affected pathway protein",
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
        "Pathway",
        ha="center",
        va="bottom",
        fontsize=10,
        weight="bold",
    )

    ax.set_xlim(min(x_values) - 1.1, max(x_values) + 8.1)
    ax.set_ylim(min(y_values) - 1.1, max(y_values) + 1.25)
    ax.set_title(
        f"{pathway} at {timepoint}: gene-silencing effects on pathway activity",
        fontsize=15,
        pad=18,
    )
    ax.axis("off")

    legend_handles = [
        Line2D(
            [0], [0], marker="D", color="none", markeredgecolor="black",
            markerfacecolor="white", markersize=9, label="Pathway protein",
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
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=4,
        frameon=False,
        bbox_to_anchor=(0.5, 0.015),
    )
    colorbar_ax = fig.add_axes([0.41, 0.095, 0.18, 0.018])
    colorbar = fig.colorbar(
        mpl.cm.ScalarMappable(norm=activity_norm, cmap="coolwarm"),
        cax=colorbar_ax,
        orientation="horizontal",
    )
    colorbar.set_label("Perturbation-specific VIPER protein activity")
    fig.subplots_adjust(left=0.03, right=0.98, top=0.90, bottom=0.17)
    return fig
