from __future__ import annotations

from pathlib import Path
import re
from collections.abc import Iterable, Sequence

import pandas as pd


DEFAULT_INTERACTOME_REQUIRED_COLUMNS = ("regulator", "target")


def sanitize_label(label: object) -> str:
    """Convert a label into a safe file/path component."""
    label = str(label).strip()
    label = re.sub(r"[^A-Za-z0-9_.-]+", "_", label)
    label = re.sub(r"_+", "_", label)
    return label.strip("_") or "label"


def require_columns(
    frame: pd.DataFrame,
    columns: Iterable[str],
    frame_name: str = "DataFrame",
) -> None:
    """Raise a readable error if a table is missing required columns."""
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(
            f"{frame_name} is missing required columns: {missing}\n"
            f"Available columns: {frame.columns.tolist()}"
        )


def save_current_figure(path: str | Path, dpi: int = 300) -> Path:
    """Save the current matplotlib figure and return the written path."""
    import matplotlib.pyplot as plt

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    plt.gcf().savefig(path, dpi=dpi, bbox_inches="tight")
    print(f"Saved figure: {path}")
    return path


def strip_table_suffix(path: str | Path) -> str:
    """Return a table basename without common compressed text suffixes."""
    name = Path(path).name
    for suffix in (".tsv.gz", ".csv.gz", ".txt.gz", ".tsv", ".csv", ".txt"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def infer_run_label_from_interactome_path(
    path: str | Path,
    project_prefix: str = "HT29_TReK",
) -> str:
    """Infer an ARACNe/pyVIPER run label from a notebook-04 interactome filename."""
    stem = strip_table_suffix(path)

    for prefix in (
        "pyviper_interactome_",
        "pruned_pyviper_interactome_",
        "pruned_interactome_",
        "interactome_",
    ):
        if stem.startswith(prefix):
            stem = stem[len(prefix) :]
            break

    run_prefix = f"{project_prefix}_"
    if run_prefix in stem:
        stem = stem[stem.index(run_prefix) :]

    stem = re.sub(r"_top[0-9]+$", "", stem)
    stem = re.sub(r"_x[0-9]+_alpha[^_]+_seed[0-9]+.*$", "", stem)
    return sanitize_label(stem)


def infer_network_group_from_run_label(
    run_label: object,
    project_prefix: str = "HT29_TReK",
) -> tuple[str, str]:
    """Infer display and safe group labels from an HT29 run label."""
    run_label = str(run_label)
    prefix = f"{project_prefix}_"
    group_safe = run_label[len(prefix) :] if run_label.startswith(prefix) else run_label
    group_safe = sanitize_label(group_safe)
    group_label = group_safe.replace("_", " ")
    return group_label, group_safe


def read_interactome_table_header(path: str | Path, nrows: int = 0) -> pd.DataFrame:
    """Read a small preview of an interactome-like table."""
    return pd.read_csv(path, sep="\t", nrows=nrows, compression="infer")


def table_has_required_columns(
    path: str | Path,
    required_columns: Sequence[str] = DEFAULT_INTERACTOME_REQUIRED_COLUMNS,
    case_sensitive: bool = False,
) -> bool:
    """Check required interactome columns without reading the full table."""
    try:
        preview = read_interactome_table_header(path, nrows=0)
    except Exception:
        return False

    if case_sensitive:
        available = set(preview.columns)
        required = set(required_columns)
    else:
        available = {str(column).lower() for column in preview.columns}
        required = {str(column).lower() for column in required_columns}

    return required.issubset(available)


def discover_interactome_paths(
    search_root: str | Path,
    glob_patterns: Sequence[str],
    exclude_terms: Sequence[str] = (),
    required_columns: Sequence[str] = DEFAULT_INTERACTOME_REQUIRED_COLUMNS,
    exclude_directory_terms: Sequence[str] = ("plots", "figures"),
    raise_on_missing_root: bool = False,
) -> list[Path]:
    """Discover interactome-like TSV files under a directory."""
    search_root = Path(search_root)
    exclude_terms = tuple(term.lower() for term in exclude_terms)
    exclude_directory_terms = tuple(term.lower() for term in exclude_directory_terms)

    if not search_root.exists():
        if raise_on_missing_root:
            raise FileNotFoundError(
                f"Interactome search root not found:\n{search_root}\n\n"
                "Run notebook 04 first, or update INTERACTOME_SEARCH_ROOT."
            )
        return []

    paths: list[Path] = []
    seen: set[Path] = set()

    for pattern in glob_patterns:
        for path in sorted(search_root.glob(pattern)):
            if not path.is_file():
                continue
            resolved = path.resolve()
            if resolved in seen:
                continue
            if any(term in path.name.lower() for term in exclude_terms):
                continue
            if any(part.lower() in exclude_directory_terms for part in path.parts):
                continue
            if not table_has_required_columns(path, required_columns=required_columns):
                continue
            seen.add(resolved)
            paths.append(path)

    return paths


def interactome_manifest_from_paths(
    interactome_paths: Sequence[str | Path],
    project_prefix: str = "HT29_TReK",
) -> pd.DataFrame:
    """Build a notebook-05 interactome manifest from discovered paths."""
    records = []

    for path in sorted(Path(p) for p in interactome_paths):
        run_label = infer_run_label_from_interactome_path(
            path,
            project_prefix=project_prefix,
        )
        group_label, group_safe = infer_network_group_from_run_label(
            run_label=run_label,
            project_prefix=project_prefix,
        )
        records.append(
            {
                "run_label": run_label,
                "network_group": group_label,
                "network_group_safe": group_safe,
                "interactome_path": str(path),
                "interactome_path_exists": path.is_file(),
                "source": "discovered_file",
            }
        )

    if not records:
        return pd.DataFrame(
            columns=[
                "run_label",
                "network_group",
                "network_group_safe",
                "interactome_path",
                "interactome_path_exists",
                "source",
            ]
        )

    return (
        pd.DataFrame(records)
        .drop_duplicates(subset=["run_label", "interactome_path"])
        .sort_values(["run_label", "interactome_path"])
        .reset_index(drop=True)
    )


def load_interactome_manifest(
    summary_path: str | Path | None,
    search_root: str | Path,
    glob_patterns: Sequence[str],
    exclude_terms: Sequence[str] = (),
    required_columns: Sequence[str] = DEFAULT_INTERACTOME_REQUIRED_COLUMNS,
    project_prefix: str = "HT29_TReK",
) -> pd.DataFrame:
    """
    Load notebook-04 interactome metadata, falling back to file discovery.

    Notebook 04 writes a rich summary table. Discovery is retained as a fallback
    so notebook 05 still works if the summary was moved or not generated.
    """
    summary_path = None if summary_path is None else Path(summary_path)

    if summary_path is not None and summary_path.is_file():
        manifest = pd.read_csv(summary_path, sep="\t")
        require_columns(manifest, {"run_label", "interactome_path"}, "interactome summary")
        manifest = manifest.copy()
        if "network_group" not in manifest.columns or "network_group_safe" not in manifest.columns:
            inferred = manifest["run_label"].map(
                lambda run_label: infer_network_group_from_run_label(
                    run_label,
                    project_prefix=project_prefix,
                )
            )
            manifest["network_group"] = [item[0] for item in inferred]
            manifest["network_group_safe"] = [item[1] for item in inferred]
        manifest["interactome_path"] = manifest["interactome_path"].astype(str)
        manifest["interactome_path_exists"] = manifest["interactome_path"].map(
            lambda value: Path(value).is_file()
        )
        manifest["source"] = "notebook04_summary"
        return manifest.sort_values(["run_label", "interactome_path"]).reset_index(drop=True)

    paths = discover_interactome_paths(
        search_root=search_root,
        glob_patterns=glob_patterns,
        exclude_terms=exclude_terms,
        required_columns=required_columns,
    )
    return interactome_manifest_from_paths(paths, project_prefix=project_prefix)


def match_interactomes_to_obs_groups(
    interactome_manifest: pd.DataFrame,
    group_values: Iterable[object],
    project_prefix: str = "HT29_TReK",
    deduplicate_per_group: bool = True,
) -> pd.DataFrame:
    """Keep interactomes whose inferred group labels are present in an obs column."""
    require_columns(
        interactome_manifest,
        {"run_label", "network_group", "network_group_safe", "interactome_path"},
        "interactome manifest",
    )

    group_lookup = (
        pd.Series(list(group_values), dtype="object")
        .dropna()
        .astype(str)
        .drop_duplicates()
        .sort_values()
        .to_frame("obs_group")
    )
    group_lookup["obs_group_safe"] = group_lookup["obs_group"].map(sanitize_label)
    safe_to_group = dict(zip(group_lookup["obs_group_safe"], group_lookup["obs_group"], strict=False))

    manifest = interactome_manifest.copy()
    if "network_group_safe" not in manifest.columns:
        inferred = manifest["run_label"].map(
            lambda run_label: infer_network_group_from_run_label(
                run_label,
                project_prefix=project_prefix,
            )
        )
        manifest["network_group"] = [item[0] for item in inferred]
        manifest["network_group_safe"] = [item[1] for item in inferred]

    manifest["obs_group"] = manifest["network_group_safe"].map(safe_to_group)
    manifest["obs_group_safe"] = manifest["obs_group"].map(
        lambda value: sanitize_label(value) if pd.notna(value) else pd.NA
    )

    matched = manifest.loc[manifest["obs_group"].notna()].copy()
    matched["path_length"] = matched["interactome_path"].astype(str).str.len()
    matched = matched.sort_values(
        ["obs_group", "path_length", "interactome_path", "run_label"]
    )

    if deduplicate_per_group:
        matched = matched.drop_duplicates(subset=["obs_group_safe"], keep="first")

    matched = matched.drop(columns=["path_length"])
    return matched.sort_values(["obs_group", "run_label"]).reset_index(drop=True)


def summarize_obs_group_matching(
    obs: pd.DataFrame,
    group_col: str,
    matched_interactomes: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize which single-cell groups have matching interactomes."""
    require_columns(obs, {group_col}, "obs")
    matched_safe = set(matched_interactomes.get("obs_group_safe", pd.Series(dtype=str)).dropna())

    summary = (
        obs[group_col]
        .astype(str)
        .value_counts()
        .rename_axis(group_col)
        .reset_index(name="n_cells")
    )
    summary[f"{group_col}_safe"] = summary[group_col].map(sanitize_label)
    summary["has_matching_interactome"] = summary[f"{group_col}_safe"].isin(matched_safe)
    return summary.sort_values(["has_matching_interactome", "n_cells"], ascending=[False, False])
