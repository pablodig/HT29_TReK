#!/usr/bin/env python3
"""Create the HT29 TReK pyVIPER interactome generation notebook."""

from __future__ import annotations

import json
from pathlib import Path


NOTEBOOK_PATH = Path("analysis/notebooks/04_ht29_trek_viper_interactome_generation.ipynb")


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
        """# HT29 TReK pyVIPER interactome generation

This notebook follows `03_ht29_trek_aracne3_network_inputs.ipynb` and converts completed ARACNe3 networks into pyVIPER-compatible interactome tables.

Workflow:

1. Discover consolidated ARACNe3 networks produced by `analysis/scripts/run_aracne3.sh`.
2. Check that every network group has all expected regulator classes: TFs, co-TFs, signaling, and surface proteins.
3. Concatenate regulator-class networks per group and remove duplicate regulator-target edges by highest MI.
4. Optionally save reduced network plots for visual inspection.
5. Convert each concatenated ARACNe3 network into a pyVIPER interactome table.
6. Save summary tables for downstream VIPER activity inference.
"""
    ),
    markdown(
        """## 1. Imports and paths
"""
    ),
    code(
        r"""from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("default")
pd.set_option("display.max_columns", 120)

RANDOM_SEED = 42
np.random.seed(RANDOM_SEED)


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

from viper_interactome_utils import (
    discover_consolidated_networks,
    summarize_missing_network_classes,
    concatenate_aracne_networks,
    summarize_aracne_network,
    plot_reduced_network,
    convert_to_pyviper_interactome,
    summarize_pyviper_interactome,
)

print("Repo root:", REPO_ROOT)
print("Scripts directory:", SCRIPTS_DIR)"""
    ),
    markdown(
        """## 2. Configure ARACNe and pyVIPER output locations
"""
    ),
    code(
        r"""PROJECT_ROOT = Path("/groups/ac2248_gp/pd2853/projects/HT29_TReK")
DATA_ROOT = Path("/groups/ac2248_gp/pd2853/data/HT29_TReK")

ARACNE_RUN_DIR = DATA_ROOT / "analysis" / "03_aracne3_network_generation"
ARACNE_NETWORK_DIR = ARACNE_RUN_DIR / "networks"

OUT_DIR = DATA_ROOT / "analysis" / "04_viper_interactome_generation"
INTERACTOME_DIR = OUT_DIR / "interactomes"
SUMMARY_DIR = OUT_DIR / "summary"
CONCATENATED_NETWORK_DIR = OUT_DIR / "concatenated_networks"

NETWORK_PLOT_DIR = (
    PROJECT_ROOT
    / "analysis"
    / "results"
    / "04_viper_interactome_generation"
)

for directory in [
    OUT_DIR,
    INTERACTOME_DIR,
    SUMMARY_DIR,
    NETWORK_PLOT_DIR,
    CONCATENATED_NETWORK_DIR,
]:
    directory.mkdir(parents=True, exist_ok=True)

PROJECT_PREFIX = "HT29_TReK"
NETWORK_CLASSES = ["tfs", "cotfs", "sig", "surf"]
ARACNE_SUFFIX = "x100_alpha0p25_seed42"

INCLUDE_RUN_LABELS = None
EXCLUDE_RUN_LABELS = set()
REQUIRE_COMPLETE_NETWORK_CLASSES = True

MI_THRESHOLD = 0
REGULON_SIZE = 50
NORMALIZE_MI_PER_REGULON = True

PLOT_NETWORKS = True
N_REGULATORS_TO_PLOT = 50
TOP_EDGES_PER_REGULATOR = 10

SAVE_CONCATENATED_NETWORKS = False

print("ARACNe network directory:", ARACNE_NETWORK_DIR)
print("ARACNe network directory exists:", ARACNE_NETWORK_DIR.exists())
print("Interactome output directory:", INTERACTOME_DIR)
print("Summary output directory:", SUMMARY_DIR)
print("Network plot directory:", NETWORK_PLOT_DIR)"""
    ),
    markdown(
        """## 3. Discover consolidated ARACNe3 networks

The expected layout is:

```text
03_aracne3_network_generation/networks/<run_label>/<network_class>/consolidated-net_<run_id>.tsv
```

If the ARACNe SLURM array is still running, this section may show incomplete groups. Wait for all tasks to finish before generating final interactomes.
"""
    ),
    code(
        r"""if not ARACNE_NETWORK_DIR.exists():
    raise FileNotFoundError(
        f"ARACNe network directory not found: {ARACNE_NETWORK_DIR}\n"
        "Run notebook 03 and the ARACNe3 SLURM array first."
    )

network_file_df = discover_consolidated_networks(
    network_base_dir=ARACNE_NETWORK_DIR,
    network_classes=NETWORK_CLASSES,
    aracne_suffix=ARACNE_SUFFIX,
    project_prefix=PROJECT_PREFIX,
)

if network_file_df.empty:
    print("No consolidated ARACNe3 networks were discovered.")
    print("Directory searched:", ARACNE_NETWORK_DIR)
    print("\nTop-level network directory contents:")
    for path in sorted(ARACNE_NETWORK_DIR.glob("*")):
        print("-", path)
    raise FileNotFoundError(
        f"No consolidated ARACNe3 networks matching suffix {ARACNE_SUFFIX!r} were found."
    )

include_run_labels = None if INCLUDE_RUN_LABELS is None else set(INCLUDE_RUN_LABELS)
exclude_run_labels = set(EXCLUDE_RUN_LABELS)

if include_run_labels is not None:
    network_file_df = network_file_df.loc[
        network_file_df["run_label"].isin(include_run_labels)
    ].copy()

if exclude_run_labels:
    network_file_df = network_file_df.loc[
        ~network_file_df["run_label"].isin(exclude_run_labels)
    ].copy()

duplicate_counts = (
    network_file_df
    .groupby(["run_label", "network_class"], observed=True)
    .size()
    .rename("n_files")
    .reset_index()
)

duplicates = duplicate_counts.loc[duplicate_counts["n_files"] > 1]
if not duplicates.empty:
    display(duplicates)
    raise ValueError(
        "Multiple consolidated networks were found for at least one run_label/network_class. "
        "Inspect ARACNe output directories before continuing."
    )

network_discovery_path = SUMMARY_DIR / "HT29_TReK_aracne3_network_discovery.tsv"
network_file_df.to_csv(network_discovery_path, sep="\t", index=False)

print(f"Discovered {network_file_df.shape[0]} consolidated network files.")
print("Saved:", network_discovery_path)

display(network_file_df.sort_values(["run_label", "network_class"]))"""
    ),
    markdown(
        """## 4. Check network completeness
"""
    ),
    code(
        r"""network_completeness = summarize_missing_network_classes(
    network_file_df,
    required_network_classes=NETWORK_CLASSES,
)

network_completeness_path = SUMMARY_DIR / "HT29_TReK_aracne3_network_completeness.tsv"
network_completeness.to_csv(network_completeness_path, sep="\t", index=False)

print("Saved:", network_completeness_path)
display(network_completeness)

incomplete = network_completeness.loc[~network_completeness["complete"]]

if not incomplete.empty:
    if REQUIRE_COMPLETE_NETWORK_CLASSES:
        display(incomplete)
        raise ValueError(
            "At least one network group is missing a required regulator-class network. "
            "Wait for the ARACNe SLURM array to finish, then rerun this notebook."
        )
    else:
        complete_run_labels = network_completeness.loc[
            network_completeness["complete"],
            "run_label",
        ]
        network_file_df = network_file_df.loc[
            network_file_df["run_label"].isin(complete_run_labels)
        ].copy()
        print("Proceeding with complete groups only.")"""
    ),
    markdown(
        """## 5. Generate pyVIPER interactomes

For each network group, this section concatenates the class-specific ARACNe networks, de-duplicates regulator-target pairs, optionally plots a reduced network, and writes the pyVIPER interactome table.
"""
    ),
    code(
        r"""interactome_summary_records = []
network_summary_records = []

for run_label, group_df in network_file_df.groupby("run_label", sort=True):
    network_group = group_df["network_group"].iloc[0]
    network_group_safe = group_df["network_group_safe"].iloc[0]

    print("=" * 80)
    print("Processing network group:", network_group)
    print("Run label:", run_label)
    print("Network classes:", ", ".join(sorted(group_df["network_class"].tolist())))

    concatenated_network = concatenate_aracne_networks(group_df)
    network_summary = summarize_aracne_network(concatenated_network)
    network_summary_records.append(
        {
            "run_label": run_label,
            "network_group": network_group,
            "network_group_safe": network_group_safe,
            **network_summary,
        }
    )

    print(f"Concatenated edges after deduplication: {network_summary['n_edges']:,}")
    print(f"Concatenated regulators: {network_summary['n_regulators']:,}")
    print(f"Concatenated targets: {network_summary['n_targets']:,}")

    if SAVE_CONCATENATED_NETWORKS:
        concatenated_path = (
            CONCATENATED_NETWORK_DIR
            / f"{run_label}_{ARACNE_SUFFIX}_concatenated_aracne3_network.tsv"
        )
        concatenated_network.to_csv(concatenated_path, sep="\t", index=False)
        print("Saved concatenated ARACNe3 network:", concatenated_path)
    else:
        concatenated_path = None

    if PLOT_NETWORKS:
        network_plot_path = (
            NETWORK_PLOT_DIR
            / (
                f"network_plot_{run_label}_"
                f"top{N_REGULATORS_TO_PLOT}regulators_"
                f"top{TOP_EDGES_PER_REGULATOR}edges_per_regulator.png"
            )
        )

        plot_reduced_network(
            network=concatenated_network,
            network_group=network_group,
            run_label=run_label,
            n_regulators_to_plot=N_REGULATORS_TO_PLOT,
            top_edges_per_regulator=TOP_EDGES_PER_REGULATOR,
            random_seed=RANDOM_SEED,
            output_path=network_plot_path,
        )
    else:
        network_plot_path = None

    interactome_path = (
        INTERACTOME_DIR
        / f"pyviper_interactome_{run_label}_{ARACNE_SUFFIX}_top{REGULON_SIZE}.tsv"
    )

    pyviper_interactome = convert_to_pyviper_interactome(
        network=concatenated_network,
        output_path=interactome_path,
        mi_threshold=MI_THRESHOLD,
        regulon_size=REGULON_SIZE,
        normalize_mi_per_regulon=NORMALIZE_MI_PER_REGULON,
    )

    interactome_summary = summarize_pyviper_interactome(pyviper_interactome)
    interactome_summary_records.append(
        {
            "run_label": run_label,
            "network_group": network_group,
            "network_group_safe": network_group_safe,
            "interactome_path": str(interactome_path),
            "network_plot_path": None if network_plot_path is None else str(network_plot_path),
            "concatenated_network_path": None if concatenated_path is None else str(concatenated_path),
            "mi_threshold": MI_THRESHOLD,
            "regulon_size": REGULON_SIZE,
            "normalize_mi_per_regulon": NORMALIZE_MI_PER_REGULON,
            **interactome_summary,
        }
    )

    print("Saved final pyVIPER interactome:")
    print(interactome_path)
    print(f"pyVIPER interactome edges: {interactome_summary['n_edges']:,}")
    if "n_regulators" in interactome_summary:
        print(f"pyVIPER interactome regulators: {interactome_summary['n_regulators']:,}")
    if "n_targets" in interactome_summary:
        print(f"pyVIPER interactome targets: {interactome_summary['n_targets']:,}")

network_summary_df = pd.DataFrame(network_summary_records)
interactome_summary_df = pd.DataFrame(interactome_summary_records)

network_summary_path = SUMMARY_DIR / "HT29_TReK_concatenated_aracne3_network_summary.tsv"
interactome_summary_path = SUMMARY_DIR / "HT29_TReK_pyviper_interactome_summary.tsv"

network_summary_df.to_csv(network_summary_path, sep="\t", index=False)
interactome_summary_df.to_csv(interactome_summary_path, sep="\t", index=False)

print("Saved network summary:", network_summary_path)
print("Saved interactome summary:", interactome_summary_path)

display(network_summary_df)
display(interactome_summary_df)"""
    ),
    markdown(
        """## 6. Validate saved interactome files
"""
    ),
    code(
        r"""validation_records = []

for row in interactome_summary_df.itertuples(index=False):
    interactome_path = Path(row.interactome_path)
    if not interactome_path.is_file():
        raise FileNotFoundError(f"Expected interactome file is missing: {interactome_path}")

    saved = pd.read_csv(interactome_path, sep="\t")

    validation_records.append(
        {
            "run_label": row.run_label,
            "interactome_path": str(interactome_path),
            "file_exists": interactome_path.is_file(),
            "n_rows": saved.shape[0],
            "n_columns": saved.shape[1],
            "columns": ",".join(saved.columns.astype(str).tolist()),
            "has_regulator_column": "regulator" in saved.columns,
            "has_target_column": "target" in saved.columns,
            "has_mor_column": "mor" in saved.columns,
            "has_likelihood_column": "likelihood" in saved.columns,
            "n_missing_values": int(saved.isna().sum().sum()),
            "n_duplicate_rows": int(saved.duplicated().sum()),
        }
    )

interactome_validation = pd.DataFrame(validation_records)
validation_path = SUMMARY_DIR / "HT29_TReK_pyviper_interactome_validation.tsv"
interactome_validation.to_csv(validation_path, sep="\t", index=False)

print("Saved:", validation_path)
display(interactome_validation)"""
    ),
    markdown(
        """## 7. Session info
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
            "display_name": "ht29_trek",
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
