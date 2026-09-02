#!/usr/bin/env python3
"""Infer HT29 TReK metacell protein activity with matched interactomes."""

from __future__ import annotations

import argparse
import gc
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pyviper
from scipy import sparse

from viper_activity_utils import (
    load_interactome_manifest,
    match_interactomes_to_obs_groups,
    require_columns,
)


PROJECT_PREFIX = "HT29_TReK"
GROUPING_COL = "timepoint"

# Match the aREA settings used by the reference SLURM workflow.
ENRICHMENT = "area"
METHOD = None
ESET_FILTER = False
MIN_TARGETS = 30

DEFAULT_SIGNATURE_FILENAME = (
    "HT29_TReK_legacy_assigned_feature_name_"
    "pyviper_metacell_log2fc_signature.h5ad"
)
DEFAULT_OUTPUT_FILENAME = (
    "HT29_TReK_metacell_matched_interactome_pyviper_activity.h5ad"
)
PROTECTED_OUTPUT_FILENAME = "HT29_TReK_metacell_viper_activity.h5ad"


def parse_args() -> argparse.Namespace:
    """Parse server paths and memory-control settings."""
    default_project_root = os.environ.get(
        "HT29_TREK_PROJECT_ROOT",
        "/groups/ac2248_gp/pd2853/projects/HT29_TReK",
    )
    default_source_dataset = os.environ.get(
        "HT29_TREK_SOURCE_DATASET",
        "HT29_TReK_AJ065G_salvaged",
    )
    default_data_root = os.environ.get(
        "HT29_TREK_DATA_ROOT",
        f"/groups/ac2248_gp/pd2853/data/{default_source_dataset}",
    )

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path(default_project_root),
    )
    parser.add_argument(
        "--source-dataset",
        default=default_source_dataset,
        help="Dataset label used for provenance.",
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=Path(default_data_root),
        help="One dataset root containing both notebook-02b and notebook-04 outputs.",
    )
    parser.add_argument(
        "--signature-path",
        type=Path,
        default=None,
        help="Optional explicit notebook-02b signature H5AD.",
    )
    parser.add_argument(
        "--interactome-summary-path",
        type=Path,
        default=None,
        help="Optional explicit notebook-04 interactome summary TSV.",
    )
    parser.add_argument(
        "--output-filename",
        default=DEFAULT_OUTPUT_FILENAME,
        help="H5AD basename written under DATA_ROOT/VIPER_activity.",
    )
    parser.add_argument(
        "--run-name",
        default=None,
        help="Filesystem-safe result-summary label; defaults to the dataset name.",
    )
    parser.add_argument(
        "--njobs",
        type=int,
        default=1,
        help="Number of pyVIPER workers. Use 1 to minimize memory.",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=2_000,
        help="Maximum signatures processed in each pyVIPER batch.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Replace only this script's completed activity output.",
    )
    args = parser.parse_args()

    if args.njobs < 1:
        parser.error("--njobs must be at least 1.")
    if args.batch_size < 1:
        parser.error("--batch-size must be at least 1.")
    if args.run_name is None:
        args.run_name = f"{args.source_dataset}_matched_timepoint_interactomes"
    if not args.run_name.replace("_", "").replace("-", "").isalnum():
        parser.error("--run-name may contain only letters, numbers, _ and -.")
    output_path = Path(args.output_filename)
    if output_path.name != args.output_filename or output_path.suffix != ".h5ad":
        parser.error("--output-filename must be an H5AD basename.")
    if args.output_filename == PROTECTED_OUTPUT_FILENAME:
        parser.error(
            f"--output-filename cannot replace {PROTECTED_OUTPUT_FILENAME}."
        )

    args.project_root = args.project_root.expanduser().resolve()
    args.data_root = args.data_root.expanduser().resolve()
    if args.data_root.name != args.source_dataset:
        parser.error(
            "--data-root basename must match --source-dataset so metacells and "
            "interactomes cannot be mixed across datasets."
        )

    signature_root = (
        args.data_root
        / "analysis"
        / "02b_pyviper_metacell_signature_generation"
    )
    if args.signature_path is None:
        args.signature_path = (
            signature_root / "matrices" / DEFAULT_SIGNATURE_FILENAME
        )
    args.signature_path = args.signature_path.expanduser().resolve()

    interactome_root = (
        args.data_root
        / "analysis"
        / "04_viper_interactome_generation"
    )
    if args.interactome_summary_path is None:
        args.interactome_summary_path = (
            interactome_root
            / "summary"
            / "HT29_TReK_pyviper_interactome_summary.tsv"
        )
    args.interactome_summary_path = (
        args.interactome_summary_path.expanduser().resolve()
    )
    args.interactome_search_root = interactome_root / "interactomes"

    # One selected dataset must provide every upstream artifact for this run.
    for label, path in {
        "signature path": args.signature_path,
        "interactome summary path": args.interactome_summary_path,
        "interactome search root": args.interactome_search_root,
    }.items():
        try:
            path.relative_to(args.data_root)
        except ValueError:
            parser.error(f"{label} must be under --data-root: {path}")
    return args


def load_signature(signature_path: Path) -> ad.AnnData:
    """Load and validate the signed notebook-02b metacell signature."""
    if not signature_path.is_file() or signature_path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing metacell signature: {signature_path}")

    adata_signature = ad.read_h5ad(signature_path)
    require_columns(adata_signature.obs, {GROUPING_COL}, "signature obs")
    if adata_signature.n_obs == 0 or adata_signature.n_vars == 0:
        raise ValueError("The metacell signature matrix is empty.")
    if not adata_signature.obs_names.is_unique:
        raise ValueError("Metacell signature identifiers must be unique.")
    if not adata_signature.var_names.is_unique:
        raise ValueError("Metacell signature gene identifiers must be unique.")

    signature_values = (
        adata_signature.X.data
        if sparse.issparse(adata_signature.X)
        else np.asarray(adata_signature.X)
    )
    if not np.isfinite(signature_values).all():
        raise ValueError("The metacell signature matrix contains non-finite values.")
    if not np.any(signature_values < 0) or not np.any(signature_values > 0):
        raise ValueError(
            "Expected a signed signature with both negative and positive values."
        )

    adata_signature.obs[GROUPING_COL] = (
        adata_signature.obs[GROUPING_COL].astype(str)
    )
    return adata_signature


def select_matched_interactomes(
    summary_path: Path,
    search_root: Path,
    timepoints: pd.Series,
    data_root: Path,
) -> pd.DataFrame:
    """Select exactly one notebook-04 interactome for each timepoint."""
    manifest = load_interactome_manifest(
        summary_path=summary_path,
        search_root=search_root,
        glob_patterns=("pyviper_interactome_*.tsv",),
        required_columns=("regulator", "target", "mor", "likelihood"),
        project_prefix=PROJECT_PREFIX,
    )
    if manifest.empty:
        raise FileNotFoundError(
            "No notebook-04 pyVIPER interactomes were found in the summary "
            f"or under {search_root}."
        )

    matched = match_interactomes_to_obs_groups(
        interactome_manifest=manifest,
        group_values=timepoints,
        project_prefix=PROJECT_PREFIX,
        deduplicate_per_group=False,
    )
    expected_groups = sorted(pd.unique(timepoints.astype(str)))
    matched_groups = sorted(pd.unique(matched["obs_group"].astype(str)))
    missing_groups = sorted(set(expected_groups) - set(matched_groups))
    if missing_groups:
        raise ValueError(
            f"No matching notebook-04 interactome for timepoints: {missing_groups}."
        )

    match_counts = matched.groupby("obs_group", observed=True).size()
    duplicate_groups = match_counts.loc[match_counts.ne(1)]
    if not duplicate_groups.empty:
        raise ValueError(
            "Expected exactly one interactome per timepoint; found "
            f"{duplicate_groups.to_dict()}."
        )

    missing_files = [
        str(path)
        for path in matched["interactome_path"].map(Path)
        if not path.is_file() or path.stat().st_size == 0
    ]
    if missing_files:
        raise FileNotFoundError(
            f"Matched interactome files are missing or empty: {missing_files}"
        )

    outside_dataset = []
    for path in matched["interactome_path"].map(Path):
        try:
            path.resolve().relative_to(data_root)
        except ValueError:
            outside_dataset.append(str(path))
    if outside_dataset:
        raise ValueError(
            "Matched interactomes must belong to the selected dataset root; "
            f"found paths outside it: {outside_dataset}"
        )
    return matched.sort_values("obs_group").reset_index(drop=True)


def load_interactome(
    interactome_path: Path,
    expression_genes: pd.Index,
    interactome_name: str,
) -> tuple[pyviper.Interactome, dict[str, int | str]]:
    """Load one interactome and align its targets to the signature genes."""
    interactome = pyviper.Interactome(
        name=interactome_name,
        net_table=str(interactome_path),
    )
    required_columns = {"regulator", "target", "mor", "likelihood"}
    require_columns(interactome.net_table, required_columns, interactome_name)
    if interactome.net_table.empty:
        raise ValueError(f"Interactome is empty: {interactome_path}")

    duplicate_edges = int(
        interactome.net_table.duplicated(["regulator", "target"]).sum()
    )
    if duplicate_edges:
        raise ValueError(
            f"{interactome_name} contains {duplicate_edges:,} duplicate edges."
        )
    numeric_values = (
        interactome.net_table[["mor", "likelihood"]]
        .apply(pd.to_numeric, errors="coerce")
        .to_numpy(dtype=float)
    )
    if not np.isfinite(numeric_values).all():
        raise ValueError(f"{interactome_name} has non-finite edge values.")
    if np.any(numeric_values[:, 1] < 0):
        raise ValueError(f"{interactome_name} has negative likelihood values.")
    interactome.net_table[["mor", "likelihood"]] = numeric_values

    edges_before = interactome.net_table.shape[0]
    regulators_before = interactome.net_table["regulator"].nunique()
    targets_before = interactome.net_table["target"].nunique()
    interactome.filter_targets(expression_genes)
    edges_after = interactome.net_table.shape[0]
    if edges_after == 0:
        raise ValueError(
            f"No {interactome_name} edges overlap the metacell signature."
        )

    summary = {
        "run_label": interactome_name,
        "interactome_path": str(interactome_path),
        "edges_before_signature_filter": int(edges_before),
        "edges_after_signature_filter": int(edges_after),
        "regulators_before_signature_filter": int(regulators_before),
        "regulators_after_signature_filter": int(
            interactome.net_table["regulator"].nunique()
        ),
        "targets_before_signature_filter": int(targets_before),
        "targets_after_signature_filter": int(
            interactome.net_table["target"].nunique()
        ),
    }
    return interactome, summary


def align_activity_obs(
    adata_activity: ad.AnnData,
    adata_signature: ad.AnnData,
) -> ad.AnnData:
    """Restore signature order and metadata after pyVIPER inference."""
    signature_obs = pd.Index(adata_signature.obs_names.astype(str))
    activity_obs = pd.Index(adata_activity.obs_names.astype(str))
    if not activity_obs.is_unique:
        raise ValueError("pyVIPER returned duplicate signature identifiers.")
    if set(signature_obs) != set(activity_obs):
        raise ValueError("pyVIPER output and input contain different signatures.")

    adata_activity.obs_names = activity_obs
    if not signature_obs.equals(activity_obs):
        adata_activity = adata_activity[signature_obs, :].copy()
    adata_activity.obs = adata_signature.obs.copy()
    return adata_activity


def infer_group_activity(
    adata_signature: ad.AnnData,
    interactome: pyviper.Interactome,
    njobs: int,
    batch_size: int,
) -> ad.AnnData:
    """Run aREA on one timepoint using its matched interactome."""
    # Mirror the reference runner: precomputed signature, aREA, and no
    # expression-set filtering inside pyVIPER.
    adata_activity = pyviper.viper(
        gex_data=adata_signature,
        interactome=interactome,
        method=METHOD,
        enrichment=ENRICHMENT,
        eset_filter=ESET_FILTER,
        min_targets=MIN_TARGETS,
        njobs=njobs,
        batch_size=batch_size,
        verbose=True,
        store_input_data=False,
    )
    adata_activity = align_activity_obs(adata_activity, adata_signature)
    if adata_activity.n_obs == 0 or adata_activity.n_vars == 0:
        raise ValueError("pyVIPER returned an empty protein-activity matrix.")
    if not adata_activity.var_names.is_unique:
        raise ValueError("pyVIPER returned duplicate regulator identifiers.")

    activity_values = (
        adata_activity.X.data
        if sparse.issparse(adata_activity.X)
        else np.asarray(adata_activity.X)
    )
    if not np.isfinite(activity_values).all():
        raise ValueError("The pyVIPER activity matrix contains non-finite values.")
    return adata_activity


def combine_group_activities(
    group_activities: list[ad.AnnData],
    adata_signature: ad.AnnData,
) -> tuple[ad.AnnData, pd.DataFrame]:
    """Combine timepoint runs using their shared regulator universe."""
    regulator_sets = [
        set(activity.var_names.astype(str)) for activity in group_activities
    ]
    common_regulators = pd.Index(sorted(set.intersection(*regulator_sets)))
    union_regulators = pd.Index(sorted(set.union(*regulator_sets)))
    if common_regulators.empty:
        raise ValueError("No regulators are shared across timepoint activities.")

    activity_frames = []
    obs_frames = []
    regulator_records = []
    for activity_index, activity in enumerate(group_activities):
        run_label = str(activity.uns["viper_run_label"])
        activity = activity[:, common_regulators].copy()
        values = activity.X.toarray() if sparse.issparse(activity.X) else activity.X
        activity_frames.append(
            pd.DataFrame(
                np.asarray(values),
                index=activity.obs_names.astype(str),
                columns=common_regulators,
            )
        )
        obs_frames.append(activity.obs.copy())
        regulator_records.append(
            {
                "run_label": run_label,
                "regulators_returned": len(regulator_sets[activity_index]),
                "regulators_in_union": len(union_regulators),
                "regulators_retained_in_combined_matrix": len(common_regulators),
                "regulators_dropped_from_union": (
                    len(union_regulators) - len(common_regulators)
                ),
            }
        )

    activity_df = pd.concat(activity_frames, axis=0)
    obs_df = pd.concat(obs_frames, axis=0).loc[activity_df.index]
    adata_combined = ad.AnnData(
        X=activity_df.to_numpy(dtype=np.float32),
        obs=obs_df,
        var=pd.DataFrame(index=common_regulators),
    )
    if set(adata_combined.obs_names) != set(adata_signature.obs_names):
        raise ValueError("Combined activity and input contain different signatures.")
    adata_combined = adata_combined[adata_signature.obs_names, :].copy()
    return adata_combined, pd.DataFrame(regulator_records)


def main() -> None:
    args = parse_args()
    matrix_dir = args.data_root / "VIPER_activity"
    notebook_matrix_dir = (
        args.data_root
        / "analysis"
        / "05b_metacell_viper_activity_inference"
        / "matrices"
    )
    activity_path = matrix_dir / args.output_filename
    temporary_path = matrix_dir / args.output_filename.replace(
        ".h5ad", ".tmp.h5ad"
    )
    protected_activity_path = notebook_matrix_dir / PROTECTED_OUTPUT_FILENAME
    results_dir = (
        args.project_root
        / "results"
        / "05b_metacell_viper_activity_inference"
        / args.run_name
    )
    overlap_path = results_dir / "interactome_overlap_summary.tsv"
    regulator_path = results_dir / "regulator_universe_summary.tsv"
    run_summary_path = results_dir / "pyviper_run_summary.tsv"

    if activity_path.is_file() and activity_path.stat().st_size > 0:
        if not args.force:
            print(f"Completed protein activity already exists: {activity_path}")
            return

    adata_signature = load_signature(args.signature_path)
    matched = select_matched_interactomes(
        summary_path=args.interactome_summary_path,
        search_root=args.interactome_search_root,
        timepoints=adata_signature.obs[GROUPING_COL],
        data_root=args.data_root,
    )

    print(f"Source dataset: {args.source_dataset}")
    print(f"Data root: {args.data_root}")
    print(f"Metacell signature: {args.signature_path}")
    print(f"Interactome summary: {args.interactome_summary_path}")
    print(f"Activity output: {activity_path}")
    print(f"Protected notebook output remains unchanged: {protected_activity_path}")
    print(f"Enrichment: {ENRICHMENT}")
    print(f"Method: {METHOD}")
    print(f"Expression-set filter: {ESET_FILTER}")
    print(f"Minimum targets per regulator: {MIN_TARGETS}")
    print(f"Workers: {args.njobs}")
    print(f"Batch size: {args.batch_size:,}")

    group_activities = []
    overlap_records = []
    for row in matched.itertuples(index=False):
        timepoint = str(row.obs_group)
        group_mask = adata_signature.obs[GROUPING_COL].eq(timepoint).to_numpy()
        adata_group = adata_signature[group_mask, :].copy()
        interactome_path = Path(row.interactome_path)

        print("=" * 80)
        print(f"Timepoint: {timepoint}")
        print(f"Signatures: {adata_group.n_obs:,}")
        print(f"Interactome: {interactome_path}")

        interactome, overlap = load_interactome(
            interactome_path=interactome_path,
            expression_genes=adata_group.var_names,
            interactome_name=str(row.run_label),
        )
        overlap[GROUPING_COL] = timepoint
        overlap["input_signatures"] = adata_group.n_obs
        overlap["input_genes"] = adata_group.n_vars
        overlap_records.append(overlap)

        # The notebook-02b signature already contains signed log2 fold changes.
        # Retain only this interactome's targets, as in the reference runner.
        target_set = set(interactome.net_table["target"].astype(str))
        retained_genes = [
            gene for gene in adata_group.var_names.astype(str) if gene in target_set
        ]
        adata_group = adata_group[:, retained_genes].copy()
        overlap["pyviper_input_genes"] = adata_group.n_vars
        overlap["signature_genes_dropped"] = (
            overlap["input_genes"] - adata_group.n_vars
        )
        print(
            "Interactome edges retained after signature filtering: "
            f"{overlap['edges_after_signature_filter']:,} / "
            f"{overlap['edges_before_signature_filter']:,}"
        )
        print(
            f"Signature genes retained: {adata_group.n_vars:,} / "
            f"{overlap['input_genes']:,} "
            f"(dropped {overlap['signature_genes_dropped']:,})"
        )

        adata_activity = infer_group_activity(
            adata_signature=adata_group,
            interactome=interactome,
            njobs=args.njobs,
            batch_size=args.batch_size,
        )
        adata_activity.obs["viper_run_label"] = str(row.run_label)
        adata_activity.uns["viper_run_label"] = str(row.run_label)
        adata_activity.uns["viper_interactome_path"] = str(interactome_path)
        group_activities.append(adata_activity)

        del adata_group, interactome, adata_activity
        gc.collect()

    adata_activity, regulator_summary = combine_group_activities(
        group_activities,
        adata_signature,
    )
    adata_activity.uns["ht29_trek_pyviper"] = {
        "signature_input_h5ad": str(args.signature_path),
        "source_dataset": args.source_dataset,
        "data_root": str(args.data_root),
        "interactome_summary_path": str(args.interactome_summary_path),
        "interactome_mode": "matched timepoints run separately",
        "timepoints": sorted(pd.unique(adata_signature.obs[GROUPING_COL])),
        "interactome_run_labels": matched["run_label"].astype(str).tolist(),
        "enrichment": ENRICHMENT,
        "method": "precomputed (method=None)",
        "eset_filter": ESET_FILTER,
        "min_targets": MIN_TARGETS,
        "njobs": args.njobs,
        "batch_size": args.batch_size,
        "store_input_data": False,
        "signature_matrix": "notebook-02b signed log2FC from X",
        "activity_orientation": (
            "negative values indicate reduced inferred activity after "
            "perturbation; positive values indicate increased inferred activity"
        ),
    }

    matrix_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    temporary_path.unlink(missing_ok=True)
    adata_activity.write_h5ad(temporary_path, compression="gzip")
    temporary_path.replace(activity_path)

    overlap_summary = pd.DataFrame(overlap_records)
    overlap_summary.to_csv(overlap_path, sep="\t", index=False)
    regulator_summary.to_csv(regulator_path, sep="\t", index=False)
    run_summary = pd.DataFrame(
        [
            {
                "signature_input_h5ad": str(args.signature_path),
                "source_dataset": args.source_dataset,
                "data_root": str(args.data_root),
                "activity_output_h5ad": str(activity_path),
                "n_signatures": adata_activity.n_obs,
                "n_regulators": adata_activity.n_vars,
                "n_interactomes": len(group_activities),
                "timepoints": ";".join(
                    sorted(pd.unique(adata_signature.obs[GROUPING_COL]))
                ),
                "enrichment": ENRICHMENT,
                "method": METHOD,
                "eset_filter": ESET_FILTER,
                "min_targets": MIN_TARGETS,
                "njobs": args.njobs,
                "batch_size": args.batch_size,
                "sign_convention": (
                    "negative=reduced inferred activity after perturbation; "
                    "positive=increased inferred activity after perturbation"
                ),
            }
        ]
    )
    run_summary.to_csv(run_summary_path, sep="\t", index=False)

    print(
        f"Saved activity matrix: {adata_activity.n_obs:,} signatures x "
        f"{adata_activity.n_vars:,} regulators"
    )
    print(f"Protein activity: {activity_path}")
    print(f"Interactome overlap: {overlap_path}")
    print(f"Regulator universe: {regulator_path}")
    print(f"Run summary: {run_summary_path}")


if __name__ == "__main__":
    main()
