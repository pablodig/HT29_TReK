#!/usr/bin/env python3
"""Infer HT29 TReK metacell activity with one integrated interactome."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pyviper
from scipy import sparse

from viper_activity_utils import require_columns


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
DEFAULT_INTERACTOME_FILENAME = (
    "pyviper_interactome_HT29_TReK_1d_4d_integrated_top100.tsv"
)
DEFAULT_OUTPUT_FILENAME = (
    "HT29_TReK_metacell_matched_interactome_pyviper_activity.h5ad"
)
DEFAULT_CENTERED_OUTPUT_FILENAME = (
    "HT29_TReK_metacell_timepoint_centered_"
    "integrated_interactome_pyviper_activity.h5ad"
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
        help="Dataset root containing the signature and integrated interactome.",
    )
    parser.add_argument(
        "--signature-path",
        type=Path,
        default=None,
        help="Optional explicit notebook-02b signature H5AD.",
    )
    parser.add_argument(
        "--interactome-path",
        type=Path,
        default=None,
        help="Optional explicit integrated pyVIPER interactome TSV.",
    )
    parser.add_argument(
        "--allow-external-interactome",
        action="store_true",
        help="Allow an interactome outside the HT29 dataset for a separately named run.",
    )
    parser.add_argument(
        "--output-filename",
        default=None,
        help="H5AD basename written under DATA_ROOT/VIPER_activity.",
    )
    parser.add_argument(
        "--timepoint-center",
        action="store_true",
        help=(
            "Subtract each gene's mean log2FC across guide signatures "
            "independently within each timepoint."
        ),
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
        analysis_label = (
            "timepoint_centered_1d_4d_integrated_top100"
            if args.timepoint_center
            else "1d_4d_integrated_top100"
        )
        args.run_name = f"{args.source_dataset}_{analysis_label}"
    if args.output_filename is None:
        args.output_filename = (
            DEFAULT_CENTERED_OUTPUT_FILENAME
            if args.timepoint_center
            else DEFAULT_OUTPUT_FILENAME
        )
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
            "--data-root basename must match --source-dataset so inputs cannot "
            "be mixed across datasets."
        )

    if args.signature_path is None:
        args.signature_path = (
            args.data_root
            / "analysis"
            / "02b_pyviper_metacell_signature_generation"
            / "matrices"
            / DEFAULT_SIGNATURE_FILENAME
        )
    args.signature_path = args.signature_path.expanduser().resolve()

    if args.interactome_path is None:
        args.interactome_path = (
            args.data_root
            / "analysis"
            / "04_viper_interactome_generation"
            / "interactomes"
            / DEFAULT_INTERACTOME_FILENAME
        )
    args.interactome_path = args.interactome_path.expanduser().resolve()

    # HT29 supplies the perturbation signatures even when the network is external.
    if not args.signature_path.is_relative_to(args.data_root):
        parser.error(f"signature path must be under --data-root: {args.signature_path}")
    args.external_interactome = not args.interactome_path.is_relative_to(args.data_root)
    if args.external_interactome:
        if not args.allow_external_interactome:
            parser.error("Use --allow-external-interactome for a network outside --data-root.")
        if args.output_filename in {
            DEFAULT_OUTPUT_FILENAME, DEFAULT_CENTERED_OUTPUT_FILENAME
        }:
            parser.error("Choose a distinct --output-filename for the external network.")
        if args.run_name in {
            f"{args.source_dataset}_1d_4d_integrated_top100",
            f"{args.source_dataset}_timepoint_centered_1d_4d_integrated_top100",
        }:
            parser.error("Choose a distinct --run-name for external-network summaries.")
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

    signature_type = adata_signature.uns.get("signature_type")
    if signature_type not in {None, "guide_timepoint_pseudobulk_log2fc"}:
        raise ValueError(
            "Expected notebook-02b guide-timepoint log2FC signatures; "
            f"found signature_type={signature_type!r}."
        )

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


def interactome_name_from_path(interactome_path: Path) -> str:
    """Return a concise pyVIPER name from the interactome filename."""
    prefix = "pyviper_interactome_"
    name = interactome_path.stem
    return name[len(prefix) :] if name.startswith(prefix) else name


def prepare_signature(
    adata_signature: ad.AnnData,
    timepoint_center: bool,
) -> tuple[ad.AnnData, pd.DataFrame | None, pd.DataFrame | None]:
    """Prepare the log2FC matrix and optionally center it by timepoint."""
    values = (
        adata_signature.X.toarray()
        if sparse.issparse(adata_signature.X)
        else np.asarray(adata_signature.X)
    )
    values = np.asarray(values, dtype=np.float32).copy()

    if not timepoint_center:
        prepared = ad.AnnData(
            X=values,
            obs=adata_signature.obs.copy(),
            var=adata_signature.var.copy(),
        )
        return prepared, None, None

    timepoints = sorted(pd.unique(adata_signature.obs[GROUPING_COL]))
    if set(timepoints) != {"1d", "4d"}:
        raise ValueError(
            "Timepoint centering requires exactly the 1d and 4d groups; "
            f"found {timepoints}."
        )

    centroid_table = pd.DataFrame(index=adata_signature.var_names.astype(str))
    centroid_table.index.name = "gene"
    summary_records = []

    # Give every guide-level perturbation signature equal weight. For each
    # gene, subtract only the mean from signatures at the same timepoint.
    for timepoint in timepoints:
        group_positions = np.flatnonzero(
            adata_signature.obs[GROUPING_COL].eq(timepoint).to_numpy()
        )
        if group_positions.size == 0:
            raise ValueError(f"No signatures were found for timepoint {timepoint}.")

        centroid = values[group_positions, :].mean(axis=0, dtype=np.float64)
        values[group_positions, :] -= centroid.astype(np.float32)
        residual_gene_mean = values[group_positions, :].mean(
            axis=0,
            dtype=np.float64,
        )

        centroid_table[
            f"{timepoint}_mean_control_referenced_log2fc"
        ] = centroid
        max_absolute_residual_mean = float(
            np.max(np.abs(residual_gene_mean))
        )
        if max_absolute_residual_mean > 1e-5:
            raise ValueError(
                f"Timepoint {timepoint} was not centered within tolerance."
            )

        summary_records.append(
            {
                GROUPING_COL: str(timepoint),
                "n_guide_signatures": int(group_positions.size),
                "centroid_min": float(centroid.min()),
                "centroid_max": float(centroid.max()),
                "centroid_mean_absolute": float(np.mean(np.abs(centroid))),
                "max_absolute_residual_gene_mean": max_absolute_residual_mean,
            }
        )

    if not np.isfinite(values).all():
        raise ValueError("The timepoint-centered signature is not finite.")

    prepared = ad.AnnData(
        X=values,
        obs=adata_signature.obs.copy(),
        var=adata_signature.var.copy(),
    )
    return prepared, centroid_table, pd.DataFrame(summary_records)


def load_interactome(
    interactome_path: Path,
    expression_genes: pd.Index,
) -> tuple[pyviper.Interactome, dict[str, int | str]]:
    """Load the integrated interactome and align it to signature genes."""
    if not interactome_path.is_file() or interactome_path.stat().st_size == 0:
        raise FileNotFoundError(
            f"Missing integrated pyVIPER interactome: {interactome_path}"
        )

    interactome_name = interactome_name_from_path(interactome_path)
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
            "No integrated-interactome edges overlap the metacell signature."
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


def infer_activity(
    adata_signature: ad.AnnData,
    interactome: pyviper.Interactome,
    njobs: int,
    batch_size: int,
) -> ad.AnnData:
    """Run aREA on every signature with the shared integrated interactome."""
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


def main() -> None:
    args = parse_args()
    matrix_dir = args.data_root / "VIPER_activity"
    notebook_activity_path = (
        args.data_root
        / "analysis"
        / "05b_metacell_viper_activity_inference"
        / "matrices"
        / PROTECTED_OUTPUT_FILENAME
    )
    activity_path = matrix_dir / args.output_filename
    temporary_path = matrix_dir / args.output_filename.replace(
        ".h5ad", ".tmp.h5ad"
    )
    results_dir = (
        args.project_root
        / "results"
        / "05b_metacell_viper_activity_inference"
        / args.run_name
    )
    overlap_path = results_dir / "interactome_overlap_summary.tsv"
    run_summary_path = results_dir / "pyviper_run_summary.tsv"
    centroid_path = results_dir / "timepoint_log2fc_centroids.tsv.gz"
    centroid_summary_path = results_dir / "timepoint_centroid_summary.tsv"

    if activity_path.is_file() and activity_path.stat().st_size > 0:
        if not args.force:
            print(f"Completed protein activity already exists: {activity_path}")
            return

    adata_signature = load_signature(args.signature_path)
    adata_prepared, centroid_table, centroid_summary = prepare_signature(
        adata_signature,
        timepoint_center=args.timepoint_center,
    )
    interactome, overlap = load_interactome(
        interactome_path=args.interactome_path,
        expression_genes=adata_prepared.var_names,
    )

    input_genes = adata_prepared.n_vars
    target_set = set(interactome.net_table["target"].astype(str))
    retained_genes = [
        gene for gene in adata_prepared.var_names.astype(str) if gene in target_set
    ]
    adata_viper = adata_prepared[:, retained_genes].copy()

    overlap["input_signatures"] = adata_prepared.n_obs
    overlap["input_genes"] = input_genes
    overlap["pyviper_input_genes"] = adata_viper.n_vars
    overlap["signature_genes_dropped"] = input_genes - adata_viper.n_vars
    overlap["timepoints"] = ";".join(
        sorted(pd.unique(adata_signature.obs[GROUPING_COL]))
    )

    print(f"Source dataset: {args.source_dataset}")
    print(f"Data root: {args.data_root}")
    print(f"Metacell signature: {args.signature_path}")
    print(f"Integrated interactome: {args.interactome_path}")
    interactome_mode = (
        f"external {interactome.name} shared across 1d and 4d"
        if args.external_interactome
        else "one shared 1d/4d integrated top-100 interactome"
    )
    print(f"Interactome mode: {interactome_mode}")
    print(
        "Signature centering: "
        + (
            "gene-wise mean log2FC within each timepoint"
            if args.timepoint_center
            else "none"
        )
    )
    print(f"Signatures: {adata_viper.n_obs:,}")
    print(f"Timepoints: {overlap['timepoints']}")
    print(
        "Interactome edges retained after signature filtering: "
        f"{overlap['edges_after_signature_filter']:,} / "
        f"{overlap['edges_before_signature_filter']:,}"
    )
    print(
        f"Signature genes retained: {adata_viper.n_vars:,} / "
        f"{input_genes:,} (dropped {overlap['signature_genes_dropped']:,})"
    )
    print(f"Activity output: {activity_path}")
    print(f"Protected notebook output remains unchanged: {notebook_activity_path}")
    print(f"Overwrite requested: {args.force}")
    print(f"Enrichment: {ENRICHMENT}")
    print(f"Method: {METHOD}")
    print(f"Expression-set filter: {ESET_FILTER}")
    print(f"Minimum targets per regulator: {MIN_TARGETS}")
    print(f"Workers: {args.njobs}")
    print(f"Batch size: {args.batch_size:,}")

    signature_description = (
        "notebook-02b control-referenced log2FC centered by gene within timepoint"
        if args.timepoint_center
        else "notebook-02b control-referenced log2FC"
    )
    activity_orientation = (
        "negative values indicate lower inferred activity than the average "
        "perturbation at the same timepoint; positive values indicate higher "
        "inferred activity than that timepoint-specific average"
        if args.timepoint_center
        else (
            "negative values indicate reduced inferred activity after "
            "perturbation; positive values indicate increased inferred activity"
        )
    )
    print(f"Activity interpretation: {activity_orientation}")

    adata_activity = infer_activity(
        adata_signature=adata_viper,
        interactome=interactome,
        njobs=args.njobs,
        batch_size=args.batch_size,
    )
    interactome_name = str(interactome.name)
    adata_activity.obs["viper_run_label"] = interactome_name
    adata_activity.uns["ht29_trek_pyviper"] = {
        "signature_input_h5ad": str(args.signature_path),
        "source_dataset": args.source_dataset,
        "data_root": str(args.data_root),
        "interactome_path": str(args.interactome_path),
        "interactome_mode": interactome_mode,
        "interactome_run_label": interactome_name,
        "timepoints": sorted(pd.unique(adata_signature.obs[GROUPING_COL])),
        "signature_centering": (
            "gene-wise mean control-referenced log2FC within each timepoint"
            if args.timepoint_center
            else "none"
        ),
        "centroid_weighting": (
            "equal weight per guide-level signature"
            if args.timepoint_center
            else "not applicable"
        ),
        "enrichment": ENRICHMENT,
        "method": "precomputed (method=None)",
        "eset_filter": ESET_FILTER,
        "min_targets": MIN_TARGETS,
        "njobs": args.njobs,
        "batch_size": args.batch_size,
        "store_input_data": False,
        "signature_matrix": signature_description,
        "activity_orientation": activity_orientation,
    }

    # Write atomically so --force never leaves a partially replaced H5AD.
    matrix_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    temporary_path.unlink(missing_ok=True)
    adata_activity.write_h5ad(temporary_path, compression="gzip")
    temporary_path.replace(activity_path)

    output_size_mib = activity_path.stat().st_size / (1024**2)
    pd.DataFrame([overlap]).to_csv(overlap_path, sep="\t", index=False)
    if centroid_table is not None and centroid_summary is not None:
        centroid_table.to_csv(centroid_path, sep="\t", compression="gzip")
        centroid_summary.to_csv(centroid_summary_path, sep="\t", index=False)
    run_summary = pd.DataFrame(
        [
            {
                "signature_input_h5ad": str(args.signature_path),
                "source_dataset": args.source_dataset,
                "data_root": str(args.data_root),
                "interactome_path": str(args.interactome_path),
                "interactome_mode": (
                    interactome_mode
                    if args.external_interactome
                    else "shared_1d_4d_integrated_top100"
                ),
                "signature_centering": (
                    "gene_mean_log2fc_within_timepoint"
                    if args.timepoint_center
                    else "none"
                ),
                "centroid_weighting": (
                    "equal_per_guide_signature"
                    if args.timepoint_center
                    else "not_applicable"
                ),
                "activity_output_h5ad": str(activity_path),
                "activity_output_size_mib": output_size_mib,
                "n_signatures": adata_activity.n_obs,
                "n_regulators": adata_activity.n_vars,
                "n_interactomes": 1,
                "timepoints": overlap["timepoints"],
                "enrichment": ENRICHMENT,
                "method": METHOD,
                "eset_filter": ESET_FILTER,
                "min_targets": MIN_TARGETS,
                "njobs": args.njobs,
                "batch_size": args.batch_size,
                "sign_convention": activity_orientation,
            }
        ]
    )
    run_summary.to_csv(run_summary_path, sep="\t", index=False)

    print(
        f"Saved activity matrix: {adata_activity.n_obs:,} signatures x "
        f"{adata_activity.n_vars:,} regulators"
    )
    print(f"Protein activity: {activity_path}")
    print(f"Compressed H5AD size: {output_size_mib:.2f} MiB")
    print(f"Interactome overlap: {overlap_path}")
    if centroid_table is not None:
        print(f"Timepoint centroids: {centroid_path}")
        print(f"Centroid QC: {centroid_summary_path}")
    print(f"Run summary: {run_summary_path}")


if __name__ == "__main__":
    main()
