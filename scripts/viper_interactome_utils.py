from __future__ import annotations

from pathlib import Path
import re
import tempfile
from typing import Iterable, Sequence

import pandas as pd


ARACNE_REQUIRED_COLUMNS = {
    "regulator.values",
    "target.values",
    "mi.values",
    "scc.values",
}


def sanitize_label(label: object) -> str:
    """Convert a label into a safe file/path component."""
    label = str(label).strip()
    label = re.sub(r"[^A-Za-z0-9_.-]+", "_", label)
    label = re.sub(r"_+", "_", label)
    return label.strip("_") or "label"


def infer_network_group_from_run_label(
    run_label: str,
    project_prefix: str = "HT29_TReK",
) -> tuple[str, str]:
    """Infer a human-readable network group from an HT29 ARACNe run label."""
    run_label = str(run_label)
    prefix = f"{project_prefix}_"

    if run_label.startswith(prefix):
        group_safe = run_label[len(prefix):]
    else:
        group_safe = run_label

    group_label = group_safe.replace("_", " ")
    return group_label, group_safe


def discover_consolidated_networks(
    network_base_dir: str | Path,
    network_classes: Sequence[str],
    aracne_suffix: str | None = None,
    project_prefix: str = "HT29_TReK",
) -> pd.DataFrame:
    """
    Discover ARACNe3 consolidated network files.

    Expected layout:
        networks/<run_label>/<network_class>/consolidated-net_<run_id>.tsv
    """
    network_base_dir = Path(network_base_dir)
    network_classes = list(network_classes)
    records = []

    for path in sorted(network_base_dir.glob("*/*/consolidated-net_*.tsv")):
        network_class = path.parent.name
        run_label = path.parent.parent.name

        if network_class not in network_classes:
            continue

        run_id = path.stem.replace("consolidated-net_", "", 1)
        if aracne_suffix is not None and not run_id.endswith(aracne_suffix):
            continue

        group_label, group_safe = infer_network_group_from_run_label(
            run_label=run_label,
            project_prefix=project_prefix,
        )

        records.append(
            {
                "run_label": run_label,
                "network_group": group_label,
                "network_group_safe": group_safe,
                "network_class": network_class,
                "run_id": run_id,
                "network_path": path,
            }
        )

    if len(records) == 0:
        return pd.DataFrame(
            columns=[
                "run_label",
                "network_group",
                "network_group_safe",
                "network_class",
                "run_id",
                "network_path",
            ]
        )

    return pd.DataFrame(records).sort_values(
        ["run_label", "network_class", "network_path"]
    ).reset_index(drop=True)


def summarize_missing_network_classes(
    network_file_df: pd.DataFrame,
    required_network_classes: Iterable[str],
) -> pd.DataFrame:
    """Report missing regulator-class networks for each run label."""
    required_network_classes = set(required_network_classes)
    records = []

    for run_label, group_df in network_file_df.groupby("run_label", dropna=False):
        present = set(group_df["network_class"].astype(str))
        missing = sorted(required_network_classes.difference(present))
        records.append(
            {
                "run_label": run_label,
                "network_group": group_df["network_group"].iloc[0],
                "n_network_classes_present": len(present),
                "network_classes_present": ",".join(sorted(present)),
                "n_network_classes_missing": len(missing),
                "network_classes_missing": ",".join(missing),
                "complete": len(missing) == 0,
            }
        )

    return pd.DataFrame(records).sort_values("run_label").reset_index(drop=True)


def load_aracne_network(path: str | Path, network_class: str | None = None) -> pd.DataFrame:
    """Load one consolidated ARACNe3 network and normalize core columns."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"ARACNe3 network not found: {path}")

    network = pd.read_csv(path, sep="\t")
    missing = ARACNE_REQUIRED_COLUMNS.difference(network.columns)
    if missing:
        raise ValueError(f"{path} is missing required ARACNe3 columns: {sorted(missing)}")

    network = network.copy()
    network["mi.values"] = pd.to_numeric(network["mi.values"], errors="coerce")
    network["scc.values"] = pd.to_numeric(network["scc.values"], errors="coerce")
    network = network.dropna(
        subset=[
            "regulator.values",
            "target.values",
            "mi.values",
            "scc.values",
        ]
    )

    network["regulator.values"] = network["regulator.values"].astype(str)
    network["target.values"] = network["target.values"].astype(str)

    if network_class is not None:
        network["network_class"] = str(network_class)

    return network


def concatenate_aracne_networks(group_df: pd.DataFrame) -> pd.DataFrame:
    """
    Concatenate regulator-class-specific ARACNe3 networks for one run label.

    Duplicate regulator-target edges are removed by keeping the edge with the
    highest mutual information value.
    """
    dfs = []

    for row in group_df.sort_values("network_class").itertuples(index=False):
        print(f"  Loading {row.network_class}: {row.network_path}")
        df = load_aracne_network(
            path=row.network_path,
            network_class=row.network_class,
        )
        dfs.append(df)

    if len(dfs) == 0:
        raise ValueError("No ARACNe3 network files were provided for concatenation.")

    network = pd.concat(dfs, axis=0, ignore_index=True)
    n_edges_before_deduplication = network.shape[0]

    network = (
        network.sort_values("mi.values", ascending=False)
        .drop_duplicates(
            subset=[
                "regulator.values",
                "target.values",
            ],
            keep="first",
        )
        .reset_index(drop=True)
    )

    n_edges_after_deduplication = network.shape[0]

    print(f"  Edges before deduplication: {n_edges_before_deduplication:,}")
    print(f"  Edges after deduplication:  {n_edges_after_deduplication:,}")
    print(
        "  Duplicate edges removed:    "
        f"{n_edges_before_deduplication - n_edges_after_deduplication:,}"
    )

    return network


def summarize_aracne_network(network: pd.DataFrame) -> dict:
    """Summarize a concatenated ARACNe3 network."""
    return {
        "n_edges": int(network.shape[0]),
        "n_regulators": int(network["regulator.values"].nunique()),
        "n_targets": int(network["target.values"].nunique()),
        "min_mi": float(network["mi.values"].min()),
        "median_mi": float(network["mi.values"].median()),
        "max_mi": float(network["mi.values"].max()),
        "min_scc": float(network["scc.values"].min()),
        "median_scc": float(network["scc.values"].median()),
        "max_scc": float(network["scc.values"].max()),
    }


def plot_reduced_network(
    network: pd.DataFrame,
    network_group: str,
    run_label: str,
    n_regulators_to_plot: int = 50,
    top_edges_per_regulator: int = 10,
    random_seed: int = 42,
    output_path: str | Path | None = None,
    dpi: int = 300,
) -> None:
    """
    Save and display a reduced directed graph for visual inspection.

    Regulator nodes are colored by regulator class. Target-only nodes are gray.
    """
    try:
        import matplotlib.patches as mpatches
        import matplotlib.pyplot as plt
        import networkx as nx
    except ModuleNotFoundError as exc:
        print(
            "  Skipping network plot because an optional plotting dependency "
            f"is missing: {exc.name}"
        )
        return

    if network.empty:
        print("  Skipping plot because the network is empty.")
        return

    regulator_class_colors = {
        "tfs": "#1f77b4",
        "cotfs": "#ff7f0e",
        "sig": "#2ca02c",
        "surf": "#d62728",
        "mixed": "#9467bd",
        "unknown": "#7f7f7f",
        "target": "#d9d9d9",
    }

    regulator_degree = (
        network.groupby("regulator.values")
        .size()
        .sort_values(ascending=False)
    )

    top_regulators = regulator_degree.head(n_regulators_to_plot).index.tolist()
    sub_edges = []

    for regulator in top_regulators:
        regulator_edges = (
            network.loc[network["regulator.values"] == regulator]
            .sort_values("mi.values", ascending=False)
            .head(top_edges_per_regulator)
        )
        sub_edges.append(regulator_edges)

    if len(sub_edges) == 0:
        print("  Skipping plot because no regulator edges were selected.")
        return

    sub = (
        pd.concat(sub_edges, axis=0)
        .drop_duplicates(subset=["regulator.values", "target.values"])
        .reset_index(drop=True)
    )

    regulator_to_classes = (
        sub.groupby("regulator.values")["network_class"]
        .apply(lambda values: sorted(set(values.dropna().astype(str))))
        .to_dict()
    )

    regulator_to_class = {}
    for regulator, classes in regulator_to_classes.items():
        if len(classes) == 0:
            regulator_to_class[regulator] = "unknown"
        elif len(classes) == 1:
            regulator_to_class[regulator] = classes[0]
        else:
            regulator_to_class[regulator] = "mixed"

    graph = nx.from_pandas_edgelist(
        sub,
        source="regulator.values",
        target="target.values",
        edge_attr=[
            "mi.values",
            "scc.values",
            "network_class",
        ],
        create_using=nx.DiGraph(),
    )

    node_colors = []
    for node in graph.nodes():
        if node in top_regulators:
            node_class = regulator_to_class.get(node, "unknown")
        else:
            node_class = "target"
        node_colors.append(
            regulator_class_colors.get(node_class, regulator_class_colors["unknown"])
        )

    fig, ax = plt.subplots(figsize=(18, 14))

    pos = nx.spring_layout(
        graph,
        seed=random_seed,
        k=0.35,
        iterations=100,
    )

    nx.draw_networkx_edges(
        graph,
        pos,
        ax=ax,
        alpha=0.25,
        arrows=True,
        arrowsize=8,
        width=0.6,
    )
    nx.draw_networkx_nodes(
        graph,
        pos,
        ax=ax,
        node_color=node_colors,
        node_size=120,
        alpha=0.90,
        linewidths=0.4,
        edgecolors="black",
    )
    nx.draw_networkx_labels(
        graph,
        pos,
        labels={node: node for node in graph.nodes() if node in top_regulators},
        ax=ax,
        font_size=9,
        font_weight="bold",
    )

    legend_handles = [
        mpatches.Patch(
            color=regulator_class_colors[class_name],
            label=class_name,
        )
        for class_name in ["tfs", "cotfs", "sig", "surf", "mixed", "target"]
    ]

    ax.legend(
        handles=legend_handles,
        title="Node class",
        loc="upper right",
        frameon=True,
    )
    ax.set_title(
        f"{network_group} ({run_label})\n"
        f"Top {len(top_regulators)} regulators, "
        f"top {top_edges_per_regulator} edges per regulator"
    )
    ax.axis("off")
    fig.tight_layout()

    if output_path is not None:
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
        print("  Saved network plot:")
        print(f"  {output_path}")

    plt.show()
    plt.close(fig)

    print(f"  Plotted edges: {sub.shape[0]:,}")
    print(f"  Plotted nodes: {len(graph.nodes):,}")
    print("  Regulator classes plotted:")
    print(pd.Series(regulator_to_class).value_counts().sort_index().to_string())


def convert_to_pyviper_interactome(
    network: pd.DataFrame,
    output_path: str | Path,
    mi_threshold: float = 0,
    regulon_size: int = 50,
    normalize_mi_per_regulon: bool = True,
) -> pd.DataFrame:
    """
    Convert a concatenated ARACNe3 network to a pyVIPER interactome table.

    pyviper.pp.aracne3_to_regulon expects a file path, so the concatenated
    network is written to a temporary TSV internally.
    """
    import pyviper

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_network_path = Path(tmpdir) / "concatenated_aracne_network.tsv"
        network.to_csv(tmp_network_path, sep="\t", index=False)

        interactome = pyviper.pp.aracne3_to_regulon(
            net_file=str(tmp_network_path),
            MI_thres=mi_threshold,
            regul_size=regulon_size,
            normalize_MI_per_regulon=normalize_mi_per_regulon,
        )

    interactome.to_csv(output_path, sep="\t", header=True, index=False)
    return interactome


def summarize_pyviper_interactome(interactome: pd.DataFrame) -> dict:
    """Summarize a pyVIPER interactome table without assuming extra columns."""
    summary = {
        "n_edges": int(interactome.shape[0]),
        "n_columns": int(interactome.shape[1]),
        "columns": ",".join(interactome.columns.astype(str).tolist()),
    }

    if "regulator" in interactome.columns:
        summary["n_regulators"] = int(interactome["regulator"].nunique())
    if "target" in interactome.columns:
        summary["n_targets"] = int(interactome["target"].nunique())

    for column in ["mor", "likelihood"]:
        if column in interactome.columns:
            values = pd.to_numeric(interactome[column], errors="coerce")
            summary[f"min_{column}"] = float(values.min())
            summary[f"median_{column}"] = float(values.median())
            summary[f"max_{column}"] = float(values.max())

    return summary
