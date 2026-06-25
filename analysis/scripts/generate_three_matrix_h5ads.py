#!/usr/bin/env python3
"""Generate joined HT29 TReK H5AD matrices from Cell Ranger aggregate outputs."""

from __future__ import annotations

import argparse
import gc
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc


TIMEPOINTS = ("1d", "4d")


@dataclass(frozen=True)
class DatasetConfig:
    name: str
    output_root: Path
    aggregates: dict[str, Path]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compression",
        default="gzip",
        choices=["gzip", "lzf", "none"],
        help="H5AD compression. Use 'none' for no compression. Default: gzip.",
    )
    parser.add_argument(
        "--output-subdir",
        default="analysis/h5ad",
        help="Subdirectory inside each output root for generated H5AD files.",
    )
    parser.add_argument(
        "--keep-intermediate",
        action="store_true",
        help="Keep per-timepoint intermediate H5AD files used for on-disk concatenation.",
    )
    parser.add_argument(
        "--datasets",
        default="HT29_TReK,HT29_TReK_AJ065G_salvaged,HT29_TReK_xt2171",
        help="Comma-separated dataset names to generate.",
    )

    parser.add_argument("--ht29-1d", default="/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d")
    parser.add_argument("--ht29-4d", default="/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d")
    parser.add_argument(
        "--salvaged-1d",
        default="/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/HT29_1d",
    )
    parser.add_argument(
        "--salvaged-4d",
        default="/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/HT29_4d",
    )
    parser.add_argument(
        "--xt2171-1d",
        default="/groups/ac2248_gp/pd2853/data/HT29_TReK_xt2171/HT29_1d",
    )
    parser.add_argument(
        "--xt2171-4d",
        default="/groups/ac2248_gp/pd2853/data/HT29_TReK_xt2171/HT29_4d",
    )

    parser.add_argument("--ht29-output-root", default="/groups/ac2248_gp/pd2853/data/HT29_TReK")
    parser.add_argument(
        "--salvaged-output-root",
        default="/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged",
    )
    parser.add_argument(
        "--xt2171-output-root",
        default="/groups/ac2248_gp/pd2853/data/HT29_TReK_xt2171",
    )
    return parser.parse_args()


def dataset_configs(args: argparse.Namespace) -> dict[str, DatasetConfig]:
    return {
        "HT29_TReK": DatasetConfig(
            name="HT29_TReK",
            output_root=Path(args.ht29_output_root),
            aggregates={
                "1d": Path(args.ht29_1d),
                "4d": Path(args.ht29_4d),
            },
        ),
        "HT29_TReK_AJ065G_salvaged": DatasetConfig(
            name="HT29_TReK_AJ065G_salvaged",
            output_root=Path(args.salvaged_output_root),
            aggregates={
                "1d": Path(args.salvaged_1d),
                "4d": Path(args.salvaged_4d),
            },
        ),
        "HT29_TReK_xt2171": DatasetConfig(
            name="HT29_TReK_xt2171",
            output_root=Path(args.xt2171_output_root),
            aggregates={
                "1d": Path(args.xt2171_1d),
                "4d": Path(args.xt2171_4d),
            },
        ),
    }


def resolve_matrix_dir(aggregate_dir: Path) -> Path:
    candidates = [
        aggregate_dir / "outs" / "count" / "filtered_feature_bc_matrix",
        aggregate_dir / "outs" / "filtered_feature_bc_matrix",
        aggregate_dir / "count" / "filtered_feature_bc_matrix",
        aggregate_dir / "filtered_feature_bc_matrix",
    ]
    for candidate in candidates:
        if (
            (candidate / "matrix.mtx.gz").is_file()
            and (candidate / "barcodes.tsv.gz").is_file()
            and (candidate / "features.tsv.gz").is_file()
        ):
            return candidate
    tried = "\n  - ".join(str(candidate) for candidate in candidates)
    raise FileNotFoundError(f"Could not find a 10x MEX matrix under {aggregate_dir}. Tried:\n  - {tried}")


def assignment_path(aggregate_dir: Path) -> Path:
    output_id = aggregate_dir.name
    path = aggregate_dir / f"{output_id}_legacy_guide_assignments.tsv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing legacy assignment file: {path}")
    return path


def load_assignment_table(path: Path) -> pd.DataFrame:
    assignments = pd.read_csv(path, sep="\t")
    required = {"barcode", "legacy_assignment_status", "legacy_silenced_gene"}
    missing = required.difference(assignments.columns)
    if missing:
        raise ValueError(f"{path} is missing required columns: {sorted(missing)}")
    if assignments["barcode"].duplicated().any():
        dupes = assignments.loc[assignments["barcode"].duplicated(), "barcode"].head().tolist()
        raise ValueError(f"Duplicate assignment barcodes in {path}: {dupes}")
    return assignments.set_index("barcode", drop=False)


def sanitize_for_h5ad(adata: ad.AnnData) -> ad.AnnData:
    for frame in (adata.obs, adata.var):
        object_columns = frame.select_dtypes(include=["object"]).columns
        for column in object_columns:
            frame[column] = frame[column].fillna("NA").astype(str)
    return adata


def load_timepoint(dataset: str, timepoint: str, aggregate_dir: Path) -> ad.AnnData:
    output_id = aggregate_dir.name
    matrix_dir = resolve_matrix_dir(aggregate_dir)
    assignments = load_assignment_table(assignment_path(aggregate_dir))

    print(f"[{dataset} {timepoint}] Reading matrix: {matrix_dir}", flush=True)
    adata_tp = sc.read_10x_mtx(
        matrix_dir,
        var_names="gene_symbols",
        make_unique=True,
        cache=False,
    )

    adata_tp.obs["barcode"] = adata_tp.obs_names.astype(str)
    adata_tp.obs["dataset"] = dataset
    adata_tp.obs["timepoint"] = timepoint
    adata_tp.obs["output_id"] = output_id
    adata_tp.obs["aggregate_dir"] = str(aggregate_dir)
    adata_tp.obs["matrix_dir"] = str(matrix_dir)

    assignment_obs = assignments.drop(columns=["barcode"], errors="ignore")
    overlapping_cols = assignment_obs.columns.intersection(adata_tp.obs.columns)
    if len(overlapping_cols) > 0:
        assignment_obs = assignment_obs.drop(columns=overlapping_cols)

    adata_tp.obs = adata_tp.obs.join(assignment_obs, on="barcode", how="left")
    adata_tp.obs["legacy_assignment_status"] = adata_tp.obs["legacy_assignment_status"].fillna(
        "NOT_IN_ASSIGNMENT_TSV"
    )

    adata_tp.obs_names = [f"{dataset}:{output_id}:{barcode}" for barcode in adata_tp.obs["barcode"]]
    adata_tp.obs_names_make_unique()
    adata_tp.var["gene_symbol"] = adata_tp.var_names.astype(str)
    adata_tp.var_names.name = None

    adata_tp.var["mt"] = adata_tp.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata_tp,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )
    return adata_tp


def concat_intermediates_on_disk(
    intermediate_paths: dict[str, Path],
    out_path: Path,
) -> None:
    try:
        from anndata.experimental import concat_on_disk
    except ImportError as exc:
        raise RuntimeError(
            "This low-memory generator requires anndata.experimental.concat_on_disk. "
            "Please use the ht29_trek environment with a recent anndata version."
        ) from exc

    try:
        concat_on_disk(
            {key: str(path) for key, path in intermediate_paths.items()},
            str(out_path),
            join="outer",
            label="timepoint_from_concat",
            index_unique=None,
        )
    except TypeError:
        concat_on_disk(
            [str(intermediate_paths[timepoint]) for timepoint in TIMEPOINTS],
            str(out_path),
            join="outer",
            label="timepoint_from_concat",
            keys=list(TIMEPOINTS),
            index_unique=None,
        )


def generate_dataset_h5ad(
    config: DatasetConfig,
    output_subdir: str,
    compression: str,
    keep_intermediate: bool,
) -> Path:
    for timepoint in TIMEPOINTS:
        aggregate_dir = config.aggregates[timepoint]
        if not aggregate_dir.is_dir():
            raise FileNotFoundError(f"Missing aggregate directory for {config.name} {timepoint}: {aggregate_dir}")

    out_dir = config.output_root / output_subdir
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{config.name}_joined_matrix_with_legacy_assignments.h5ad"
    intermediate_dir = out_dir / "_intermediate_timepoints"
    intermediate_dir.mkdir(parents=True, exist_ok=True)

    write_kwargs = {}
    if compression != "none":
        write_kwargs["compression"] = compression

    intermediate_paths: dict[str, Path] = {}
    for timepoint in TIMEPOINTS:
        adata_tp = load_timepoint(config.name, timepoint, config.aggregates[timepoint])
        adata_tp = sanitize_for_h5ad(adata_tp)
        intermediate_path = intermediate_dir / f"{config.name}_{timepoint}.h5ad"
        print(f"[{config.name} {timepoint}] Writing intermediate {intermediate_path}", flush=True)
        adata_tp.write_h5ad(intermediate_path, **write_kwargs)
        print(
            f"[{config.name} {timepoint}] Done: {adata_tp.n_obs:,} cells x {adata_tp.n_vars:,} genes",
            flush=True,
        )
        intermediate_paths[timepoint] = intermediate_path
        del adata_tp
        gc.collect()

    if out_path.exists():
        out_path.unlink()

    print(f"[{config.name}] Concatenating 1d and 4d on disk into {out_path}", flush=True)
    concat_intermediates_on_disk(intermediate_paths, out_path)
    print(f"[{config.name}] Done writing joined H5AD: {out_path}", flush=True)

    if not keep_intermediate:
        for path in intermediate_paths.values():
            path.unlink(missing_ok=True)
        try:
            intermediate_dir.rmdir()
        except OSError:
            pass

    return out_path


def main() -> None:
    args = parse_args()
    configs = dataset_configs(args)
    requested = [dataset.strip() for dataset in args.datasets.split(",") if dataset.strip()]
    unknown = sorted(set(requested).difference(configs))
    if unknown:
        raise ValueError(f"Unknown dataset name(s): {unknown}. Valid names: {sorted(configs)}")

    records = []
    for dataset in requested:
        config = configs[dataset]
        out_path = generate_dataset_h5ad(
            config,
            args.output_subdir,
            args.compression,
            args.keep_intermediate,
        )
        records.append(
            {
                "dataset": dataset,
                "output_root": config.output_root,
                "h5ad_path": out_path,
                "aggregate_1d": config.aggregates["1d"],
                "aggregate_4d": config.aggregates["4d"],
            }
        )

    manifest = pd.DataFrame(records)
    for config in configs.values():
        out_dir = config.output_root / args.output_subdir
        if out_dir.is_dir():
            manifest.to_csv(out_dir / "three_matrix_h5ad_manifest.tsv", sep="\t", index=False)

    print("\nGenerated H5AD files:")
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
