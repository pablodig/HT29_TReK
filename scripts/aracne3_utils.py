from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import re
import shlex
import subprocess
import time
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd


INVALID_GENE_LABELS = {"", "na", "nan", "none", "null"}
ENSEMBL_GENE_RE = re.compile(r"^ENS[A-Z]*G[0-9]+(?:\.[0-9]+)?$")
ENSEMBL_VERSION_RE = re.compile(r"^(ENS[A-Z]*G[0-9]+)\.[0-9]+$")


def sanitize_label(label: str) -> str:
    """Convert a free-text label into a safe path/run-id component."""
    label = str(label).strip()
    label = re.sub(r"[^A-Za-z0-9_.-]+", "_", label)
    label = re.sub(r"_+", "_", label)
    return label.strip("_") or "label"


def clean_gene_label(value: object) -> str | None:
    """Normalize one gene label and drop common missing-value sentinels."""
    if pd.isna(value):
        return None
    label = str(value).strip()
    if label.lower() in INVALID_GENE_LABELS:
        return None
    return label


def strip_ensembl_version(value: object) -> str:
    """Remove Ensembl version suffixes such as ENSG000001.12."""
    label = str(value).strip()
    return ENSEMBL_VERSION_RE.sub(r"\1", label)


def is_probable_ensembl_gene(value: object) -> bool:
    label = clean_gene_label(value)
    return bool(label and ENSEMBL_GENE_RE.match(label))


def summarize_gene_identifier_style(genes: Iterable[object]) -> dict:
    """Summarize whether a gene index looks symbol-like or Ensembl-like."""
    gene_series = pd.Series(list(genes), dtype="object").map(clean_gene_label).dropna()
    n_genes = int(gene_series.shape[0])
    if n_genes == 0:
        return {
            "n_genes": 0,
            "n_ensembl_like": 0,
            "ensembl_like_fraction": 0.0,
            "example_genes": "",
        }

    ensembl_like = gene_series.map(is_probable_ensembl_gene)
    return {
        "n_genes": n_genes,
        "n_ensembl_like": int(ensembl_like.sum()),
        "ensembl_like_fraction": float(ensembl_like.mean()),
        "example_genes": ", ".join(gene_series.head(5).astype(str).tolist()),
    }


def read_count_matrix(
    path: str | Path,
    orientation: str = "genes_by_samples",
) -> pd.DataFrame:
    """
    Read a metacell count matrix and return genes x samples/metacells.

    Parameters
    ----------
    path
        TSV matrix path.
    orientation
        "genes_by_samples" if rows are genes and columns are metacells.
        "samples_by_genes" if rows are metacells and columns are genes.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Input matrix not found: {path}")

    matrix = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    matrix = matrix.loc[:, ~matrix.columns.astype(str).str.match(r"^Unnamed")]

    if orientation == "genes_by_samples":
        genes_by_samples = matrix.copy()
    elif orientation == "samples_by_genes":
        genes_by_samples = matrix.T.copy()
    else:
        raise ValueError(
            "orientation must be either 'genes_by_samples' or 'samples_by_genes'"
        )

    genes_by_samples = genes_by_samples.apply(pd.to_numeric, errors="coerce").fillna(0)
    genes_by_samples.index = genes_by_samples.index.astype(str)
    genes_by_samples.columns = genes_by_samples.columns.astype(str)
    return genes_by_samples


def load_gene_symbol_map_from_h5ad(
    path: str | Path,
    gene_symbol_columns: Sequence[str] = (
        "gene_symbol",
        "gene_symbols",
        "gene_name",
        "feature_name",
        "feature_names",
        "name",
        "external_gene_name",
    ),
    gene_id_columns: Sequence[str] = (
        "gene_ids",
        "gene_id",
        "feature_id",
        "ensembl_id",
        "ensembl_gene_id",
    ),
) -> dict[str, str]:
    """
    Build a lookup from AnnData var identifiers to gene symbols.

    The lookup includes var_names, Ensembl-id-like var columns, stripped Ensembl
    versions, and symbol identity mappings. This lets notebook 03 recover when
    notebook 02 exported Ensembl IDs but pyVIPER regulator lists use symbols.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"AnnData file not found: {path}")

    import anndata as ad

    adata = ad.read_h5ad(path, backed="r")
    try:
        var = adata.var.copy()
        var_index = pd.Index(adata.var_names.astype(str), name="var_name")
    finally:
        if getattr(adata, "file", None) is not None:
            adata.file.close()

    symbol_series = None
    for column in gene_symbol_columns:
        if column in var.columns:
            candidate = var[column].map(clean_gene_label)
            if candidate.notna().sum() > 0:
                symbol_series = candidate
                break

    if symbol_series is None:
        symbol_series = pd.Series(var_index, index=var.index).map(clean_gene_label)

    lookup: dict[str, str] = {}

    def add_mapping(source: object, symbol: object) -> None:
        source_label = clean_gene_label(source)
        symbol_label = clean_gene_label(symbol)
        if source_label is None or symbol_label is None:
            return
        lookup.setdefault(source_label, symbol_label)
        lookup.setdefault(strip_ensembl_version(source_label), symbol_label)

    for source, symbol in zip(var_index, symbol_series, strict=False):
        add_mapping(source, symbol)
        add_mapping(symbol, symbol)

    for column in gene_id_columns:
        if column not in var.columns:
            continue
        for source, symbol in zip(var[column], symbol_series, strict=False):
            add_mapping(source, symbol)

    return lookup


def load_gene_symbol_map_from_tsv(
    path: str | Path,
    source_column: str | None = None,
    symbol_column: str | None = None,
) -> dict[str, str]:
    """
    Load an optional two-column gene-id to gene-symbol map from TSV.

    If columns are not supplied, the first column is treated as the source
    identifier and the second as the symbol.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Gene symbol map not found: {path}")

    mapping_table = pd.read_csv(path, sep="\t")
    if mapping_table.shape[1] < 2:
        raise ValueError(f"Gene symbol map must have at least two columns: {path}")

    source_column = mapping_table.columns[0] if source_column is None else source_column
    symbol_column = mapping_table.columns[1] if symbol_column is None else symbol_column

    missing = {source_column, symbol_column}.difference(mapping_table.columns)
    if missing:
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")

    lookup: dict[str, str] = {}
    for source, symbol in zip(
        mapping_table[source_column],
        mapping_table[symbol_column],
        strict=False,
    ):
        source_label = clean_gene_label(source)
        symbol_label = clean_gene_label(symbol)
        if source_label is None or symbol_label is None:
            continue
        lookup.setdefault(source_label, symbol_label)
        lookup.setdefault(strip_ensembl_version(source_label), symbol_label)
        lookup.setdefault(symbol_label, symbol_label)

    return lookup


def map_gene_index_to_symbols(
    matrix: pd.DataFrame,
    gene_symbol_map: Mapping[str, str] | None = None,
    keep_unmapped: bool = True,
    collapse: str = "sum",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Map a genes x samples matrix index to gene symbols and collapse duplicates.

    Returns the mapped matrix and a per-input-gene mapping report.
    """
    gene_symbol_map = gene_symbol_map or {}
    mapped_names: list[str | None] = []
    records = []

    for original_gene in matrix.index.astype(str):
        lookup_candidates = [original_gene, strip_ensembl_version(original_gene)]
        mapped_gene = None
        mapping_status = "unmapped"

        for candidate in lookup_candidates:
            candidate_symbol = clean_gene_label(gene_symbol_map.get(candidate))
            if candidate_symbol is not None:
                mapped_gene = candidate_symbol
                mapping_status = "mapped_reference"
                break

        if mapped_gene is None and keep_unmapped:
            mapped_gene = strip_ensembl_version(original_gene)
            mapping_status = "identity"

        if clean_gene_label(mapped_gene) is None:
            mapped_gene = None
            retained = False
        else:
            retained = True

        mapped_names.append(mapped_gene)
        records.append(
            {
                "original_gene": original_gene,
                "mapped_gene": mapped_gene,
                "mapping_status": mapping_status,
                "retained": retained,
            }
        )

    mapping_report = pd.DataFrame(records)
    retained_mask = mapping_report["retained"].to_numpy()

    mapped = matrix.loc[retained_mask, :].copy()
    mapped.index = mapping_report.loc[retained_mask, "mapped_gene"].astype(str).to_list()

    if mapped.index.duplicated().any():
        if collapse == "sum":
            mapped = mapped.groupby(level=0, sort=False).sum()
        elif collapse == "mean":
            mapped = mapped.groupby(level=0, sort=False).mean()
        elif collapse == "first":
            mapped = mapped.loc[~mapped.index.duplicated(keep="first"), :]
        else:
            raise ValueError("collapse must be one of: 'sum', 'mean', 'first'")

    mapped.index.name = "gene"
    return mapped, mapping_report


def prepare_aracne_expression(
    counts_genes_by_samples: pd.DataFrame,
    target_sum: float = 1e4,
    log1p: bool = True,
    min_nonzero_samples: int = 5,
    min_total_counts: float = 10,
    min_variance: float = 1e-12,
) -> pd.DataFrame:
    """
    Normalize a metacell count matrix into an ARACNe3-ready expression matrix.

    Input and output are both genes x samples/metacells.
    """
    counts = counts_genes_by_samples.copy()
    counts.index = counts.index.astype(str)

    valid_index = counts.index.map(lambda value: clean_gene_label(value) is not None)
    counts = counts.loc[valid_index, :]

    if counts.index.duplicated().any():
        counts = counts.groupby(level=0, sort=False).sum()

    nonzero_samples = (counts > 0).sum(axis=1)
    total_counts = counts.sum(axis=1)
    keep_genes = (
        (nonzero_samples >= min_nonzero_samples)
        & (total_counts >= min_total_counts)
    )
    counts = counts.loc[keep_genes, :]

    sample_depth = counts.sum(axis=0)
    keep_samples = sample_depth > 0
    counts = counts.loc[:, keep_samples]
    sample_depth = sample_depth.loc[keep_samples]

    if counts.shape[1] == 0:
        raise ValueError("No samples/metacells remain after filtering.")
    if counts.shape[0] == 0:
        raise ValueError("No genes remain after filtering.")

    normalized = counts.div(sample_depth, axis=1) * target_sum

    if log1p:
        normalized = np.log1p(normalized)

    gene_variance = normalized.var(axis=1)
    normalized = normalized.loc[gene_variance > min_variance, :]

    if normalized.shape[0] == 0:
        raise ValueError("No genes remain after variance filtering.")

    normalized.index.name = "gene"
    return normalized


def write_expression_matrix(
    expr_genes_by_samples: pd.DataFrame,
    output_path: str | Path,
) -> Path:
    """Write an ARACNe3 expression matrix as TSV with row and column names."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    expr_genes_by_samples.to_csv(
        output_path,
        sep="\t",
        index=True,
        header=True,
        index_label="gene",
    )
    return output_path


def load_regulators_from_file(path: str | Path) -> list[str]:
    """Load one regulator symbol per line from a text file."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Regulator file not found: {path}")

    regulators = (
        pd.read_csv(path, sep="\t", header=None)[0]
        .dropna()
        .astype(str)
        .str.strip()
    )
    return regulators[regulators != ""].drop_duplicates().tolist()


def load_regulators_from_pyviper_groups(
    groups: Sequence[str] = ("tfs", "cotfs"),
    species: str = "human",
) -> list[str]:
    """
    Load regulator symbols from pyVIPER.

    Available groups are "tfs", "cotfs", "sig", and "surf".
    """
    import pyviper

    loader_map = {
        "tfs": pyviper.load.TFs,
        "cotfs": pyviper.load.coTFs,
        "sig": pyviper.load.sig,
        "surf": pyviper.load.surf,
    }

    all_regulators: list[str] = []
    for group in groups:
        if group not in loader_map:
            raise ValueError(
                f"Unknown regulator group: {group}. "
                "Allowed groups are: 'tfs', 'cotfs', 'sig', 'surf'."
            )

        group_regulators = loader_map[group](species=species)
        group_regulators = (
            pd.Series(group_regulators)
            .dropna()
            .astype(str)
            .str.strip()
        )
        group_regulators = group_regulators[group_regulators != ""].tolist()
        print(f"{group}: {len(group_regulators):,} regulators loaded")
        all_regulators.extend(group_regulators)

    regulators = (
        pd.Series(all_regulators)
        .dropna()
        .astype(str)
        .str.strip()
    )
    regulators = sorted(regulators[regulators != ""].unique())
    print(f"Total unique regulators loaded: {len(regulators):,}")
    return regulators


def intersect_regulators_with_expression(
    regulators: Iterable[str],
    expr_genes_by_samples: pd.DataFrame,
    min_regulators: int = 1,
) -> list[str]:
    """Keep only regulators present in the expression matrix gene index."""
    expression_genes = set(expr_genes_by_samples.index.astype(str))
    regulators_in_matrix = sorted(
        {
            str(regulator).strip()
            for regulator in regulators
            if str(regulator).strip() in expression_genes
        }
    )

    if len(regulators_in_matrix) < min_regulators:
        style = summarize_gene_identifier_style(expr_genes_by_samples.index)
        raise ValueError(
            "Too few regulators overlap with the expression matrix "
            f"({len(regulators_in_matrix)} < {min_regulators}). "
            "Check whether expression row names are gene symbols. "
            f"Gene identifier summary: {style}"
        )

    return regulators_in_matrix


def make_balanced_exclusive_regulator_sets(
    regulators_by_type: Mapping[str, Iterable[str]],
    regulator_type_order: Sequence[str],
) -> tuple[dict[str, list[str]], pd.DataFrame]:
    """
    Convert overlapping regulator groups into mutually exclusive sets.

    Duplicated genes are assigned to the currently smallest eligible group with
    deterministic tie-breaking by regulator_type_order.
    """
    regulators_by_type = {
        regulator_type: set(map(str, genes))
        for regulator_type, genes in regulators_by_type.items()
    }

    gene_to_types: dict[str, list[str]] = defaultdict(list)
    for regulator_type in regulator_type_order:
        for gene in regulators_by_type.get(regulator_type, set()):
            gene_to_types[gene].append(regulator_type)

    exclusive_by_type = {regulator_type: set() for regulator_type in regulator_type_order}
    duplicated_genes: list[str] = []

    for gene, regulator_types in gene_to_types.items():
        if len(regulator_types) == 1:
            exclusive_by_type[regulator_types[0]].add(gene)
        else:
            duplicated_genes.append(gene)

    assignment_records = []
    for gene in sorted(duplicated_genes):
        eligible_types = gene_to_types[gene]
        assigned_type = min(
            eligible_types,
            key=lambda regulator_type: (
                len(exclusive_by_type[regulator_type]),
                regulator_type_order.index(regulator_type),
            ),
        )
        exclusive_by_type[assigned_type].add(gene)
        assignment_records.append(
            {
                "gene": gene,
                "assigned_type": assigned_type,
                "candidate_types": ",".join(eligible_types),
                "n_candidate_types": len(eligible_types),
            }
        )

    exclusive_lists = {
        regulator_type: sorted(genes)
        for regulator_type, genes in exclusive_by_type.items()
    }
    assignment_df = pd.DataFrame(assignment_records)
    return exclusive_lists, assignment_df


def write_regulator_list(
    regulators: Iterable[str],
    output_path: str | Path,
) -> Path:
    """Write one regulator per line for ARACNe3."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    regulator_series = pd.Series(list(regulators)).dropna().astype(str).str.strip()
    regulator_series = regulator_series[regulator_series != ""].drop_duplicates().sort_values()
    regulator_series.to_csv(output_path, index=False, header=False)
    return output_path


def validate_aracne_inputs(
    expr_path: str | Path,
    regulator_path: str | Path,
    min_regulators: int = 1,
) -> dict:
    """Validate an ARACNe3 expression matrix and regulator file pair."""
    expr_path = Path(expr_path)
    regulator_path = Path(regulator_path)

    expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    expr = expr.apply(pd.to_numeric, errors="coerce")
    regulators = load_regulators_from_file(regulator_path)

    n_missing = int(expr.isna().sum().sum())
    n_duplicate_genes = int(expr.index.duplicated().sum())
    n_regulators_in_expr = sum(regulator in expr.index for regulator in regulators)

    summary = {
        "expression_path": str(expr_path),
        "regulator_path": str(regulator_path),
        "n_genes": int(expr.shape[0]),
        "n_samples": int(expr.shape[1]),
        "n_regulators": int(len(regulators)),
        "n_regulators_in_expression": int(n_regulators_in_expr),
        "n_missing_values": n_missing,
        "n_duplicate_genes": n_duplicate_genes,
        "min_expression": float(expr.min().min()),
        "max_expression": float(expr.max().max()),
    }

    if n_missing > 0:
        raise ValueError(f"Expression matrix contains missing values: {expr_path}")
    if n_duplicate_genes > 0:
        raise ValueError(f"Expression matrix contains duplicated gene names: {expr_path}")
    if len(regulators) < min_regulators:
        raise ValueError(
            f"Regulator file has too few regulators ({len(regulators)} < {min_regulators}): "
            f"{regulator_path}"
        )
    if n_regulators_in_expr != len(regulators):
        raise ValueError(
            "Some regulators are missing from the expression matrix. "
            "The regulator list should already be intersected with expression genes."
        )

    return summary


def build_aracne3_command(
    aracne3_bin: str | Path,
    expr_path: str | Path,
    regulator_path: str | Path,
    output_dir: str | Path,
    run_id: str,
    n_subnetworks: int = 100,
    threads: int = 8,
    seed: int = 42,
    alpha: float = 0.25,
    adaptive: bool = False,
    subsample: float | None = None,
    no_alpha: bool = False,
    no_maxent: bool = False,
) -> list[str]:
    """Build an ARACNe3 command."""
    command = [
        str(aracne3_bin),
        "-e",
        str(expr_path),
        "-r",
        str(regulator_path),
        "-o",
        str(output_dir),
        "-x",
        str(n_subnetworks),
        "--threads",
        str(threads),
        "--seed",
        str(seed),
        "--runid",
        str(run_id),
    ]

    if no_alpha:
        command.append("--noAlpha")
    else:
        command.extend(["--alpha", str(alpha)])

    if adaptive:
        command.append("--adaptive")
    if subsample is not None:
        command.extend(["--subsample", str(subsample)])
    if no_maxent:
        command.append("--noMaxEnt")

    return command


def format_command(command: Sequence[object]) -> str:
    """Format a command list for shell-readable printing."""
    return " ".join(shlex.quote(str(part)) for part in command)


def run_aracne3(
    command: Sequence[object],
    output_dir: str | Path,
    run_id: str,
    check: bool = True,
) -> dict:
    """Run ARACNe3 and save stdout/stderr logs."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    start_time = time.time()
    result = subprocess.run(command, capture_output=True, text=True)
    elapsed_seconds = time.time() - start_time

    stdout_path = output_dir / f"stdout_{run_id}.txt"
    stderr_path = output_dir / f"stderr_{run_id}.txt"
    stdout_path.write_text(result.stdout)
    stderr_path.write_text(result.stderr)

    run_summary = {
        "return_code": result.returncode,
        "elapsed_seconds": elapsed_seconds,
        "stdout_path": str(stdout_path),
        "stderr_path": str(stderr_path),
    }

    if check and result.returncode != 0:
        raise RuntimeError(
            "ARACNe3 failed.\n"
            f"Return code: {result.returncode}\n"
            f"STDOUT: {stdout_path}\n"
            f"STDERR: {stderr_path}"
        )

    return run_summary


def find_consolidated_network(
    output_dir: str | Path,
    run_id: str,
) -> Path:
    """Locate the consolidated ARACNe3 network output."""
    output_dir = Path(output_dir)
    expected_path = output_dir / f"consolidated-net_{run_id}.tsv"
    if expected_path.exists():
        return expected_path

    candidates = sorted(output_dir.glob("consolidated-net*.tsv"))
    if len(candidates) == 1:
        return candidates[0]

    raise FileNotFoundError(
        f"Could not locate consolidated ARACNe3 network in {output_dir}. "
        f"Expected: {expected_path}. Found {len(candidates)} candidate files."
    )


def summarize_aracne_network(network_path: str | Path) -> dict:
    """Read and summarize a consolidated ARACNe3 network."""
    network_path = Path(network_path)
    if not network_path.exists():
        raise FileNotFoundError(f"Network file not found: {network_path}")

    network = pd.read_csv(network_path, sep="\t")
    summary = {
        "network_path": str(network_path),
        "n_edges": int(network.shape[0]),
        "n_columns": int(network.shape[1]),
        "columns": network.columns.tolist(),
    }

    if network.shape[1] >= 2:
        summary["n_regulators"] = int(network.iloc[:, 0].nunique())
        summary["n_targets"] = int(network.iloc[:, 1].nunique())

    return summary
