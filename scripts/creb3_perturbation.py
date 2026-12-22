"""Explore RNA responses to and from four CREB3-family perturbations in HT29.

Run from the checkout with python scripts/creb3_perturbation.py. The default
dataset matches the downstream 06b–08b analyses. Use --guide-qc-only to plot
on-target RNA measurements from the tracked 06b export without the server H5AD.
Use --network-only to draw directed networks from previously exported results.
"""
import argparse
import os
from pathlib import Path

import matplotlib
if __name__ == "__main__":
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_BASE = Path("/groups/ac2248_gp/pd2853/data")
SOURCE_DATASET = "HT29_TReK_AJ065G_salvaged"
SIGNATURE = Path("analysis/02b_pyviper_metacell_signature_generation/matrices") / (
    "HT29_TReK_legacy_assigned_feature_name_pyviper_metacell_log2fc_signature.h5ad"
)
FAMILY = ("CREB3L1", "CREB3L2", "CREB3L3", "CREB3L4")
TIMEPOINTS = ("1d", "4d")
TARGET = "legacy_silenced_gene"
GUIDE = "legacy_assigned_feature_name"
EXCLUDED = {"", "CONTROL", "NA", "UNASSIGNED", "LEGACY_MISSING", "MULTIPLE_GUIDES",
            "MULTI_GUIDE_MULTI_GENE", "nan", "None"}
KEYS = ["timepoint", "perturbed_gene", "responding_gene"]


def summarize_block(values, obs, genes):
    """Summarize each target's distinct guides in a rectangular slice of .X."""
    if hasattr(values, "toarray"):
        values = values.toarray()
    # 02b produces finite log2FC values. A missing measurement must never count as zero.
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite values in the selected 02b signature block.")
    parts = []
    for (timepoint, target), pos in obs.groupby(["timepoint", TARGET], observed=True).indices.items():
        scores = values[pos]
        parts.append(pd.DataFrame({
            "timepoint": timepoint, "perturbed_gene": target, "responding_gene": genes,
            "median_log2fc": np.median(scores, axis=0), "n_guides": len(pos),
            "n_down": (scores < 0).sum(axis=0), "n_up": (scores > 0).sum(axis=0),
        }))
    return pd.concat(parts, ignore_index=True)


def read_effects(path, design_counts, tfs):
    """Read family columns for incoming effects and family perturbation rows for outgoing effects."""
    import h5py
    try:
        from anndata.io import read_elem
    except ImportError:  # AnnData 0.9 and 0.10
        from anndata.experimental import read_elem

    parts = []
    with h5py.File(path, "r") as h5:
        # The 02b writer stores dense .X plus three large layers. Read just the two .X slices.
        obs = read_elem(h5["obs"])
        genes = read_elem(h5["var"]).index
        kind = read_elem(h5["uns/signature_type"]) if "uns/signature_type" in h5 else None
        # Older 02b exports can lack the type tag. Require their fold-change layers as evidence.
        legacy_log2fc = (kind is None and "layers/FC" in h5 and "layers/log2FC_bootstrap_std" in h5)
        if kind != "guide_timepoint_pseudobulk_log2fc" and not legacy_log2fc:
            raise ValueError(f"Expected the primary 02b guide-level log2FC signature, found {kind!r}.")
        if not genes.is_unique or not obs.index.is_unique:
            raise ValueError("Gene symbols and signature IDs must be unique.")
        matrix = h5["X"]
        if isinstance(matrix, h5py.Group):  # Sparse copies retain their original implicit zeros.
            matrix = read_elem(matrix)

        valid = (obs["timepoint"].isin(TIMEPOINTS) & obs[TARGET].notna()
                 & ~obs[TARGET].isin(EXCLUDED) & obs["perturbation_assignment_class"].eq("SINGLE_GUIDE"))
        meta = obs.loc[valid]
        if meta.empty:
            raise ValueError("No eligible single-guide targeting signatures at 1d or 4d.")
        if meta[GUIDE].isna().any() or meta.duplicated(["timepoint", GUIDE]).any():
            raise ValueError("Expected one signature per identified guide and timepoint.")
        targets = pd.Index(meta[TARGET].unique())
        present = genes.isin(FAMILY)
        print(f"{len(meta)} eligible guide-timepoints, {len(targets)} perturbed genes, {len(genes)} RNA readouts")
        for label, universe in [("perturbed genes", targets), ("RNA readouts", genes)]:
            n_tf = int(universe.isin(tfs).sum())
            print(f"TF view of {label}: {n_tf} retained, {len(universe) - n_tf} outside the TF list")

        # Family-to-family and self effects come from the outgoing block, exactly once.
        external = ~meta[TARGET].isin(FAMILY)
        if present.any() and external.any():
            incoming = matrix[:, np.flatnonzero(present)]
            ext_rows = np.flatnonzero(valid)[external.to_numpy()]
            parts.append(summarize_block(incoming[ext_rows], meta.loc[external], genes[present]))
        if (~external).any():
            focal_rows = np.flatnonzero(valid)[~external.to_numpy()]
            parts.append(summarize_block(matrix[focal_rows, :], meta.loc[~external], genes))

    # Design, observed guide coverage and feature availability answer different questions.
    coverage = pd.DataFrame([
        {"timepoint": tp, "gene": gene, "designed_guides": int(design_counts.get(gene, 0)),
         "observed_guides": int((meta["timepoint"].eq(tp) & meta[TARGET].eq(gene)).sum()),
         "rna_feature_present": gene in genes}
        for tp in TIMEPOINTS for gene in FAMILY
    ])
    print(coverage.to_string(index=False))
    if not parts:
        raise ValueError("No focal transcript or focal perturbation is available to score.")
    effects = pd.concat(parts, ignore_index=True)
    effects["perturbed_is_tf"] = effects["perturbed_gene"].isin(tfs)
    effects["responding_is_tf"] = effects["responding_gene"].isin(tfs)
    return effects, coverage


def select_partners(view, focus, partner, top_per_sign):
    """Select both tails for each focal gene across both endpoints; break ties by symbol."""
    order = []
    for gene in FAMILY:
        rows = view.loc[view[focus].eq(gene)]
        extremes = rows.groupby(partner, sort=True)["median_log2fc"].agg(["min", "max"])
        down = extremes.loc[extremes["min"] < 0, "min"].nsmallest(top_per_sign)
        up = extremes.loc[extremes["max"] > 0, "max"].nlargest(top_per_sign)
        order.extend(down.index)
        order.extend(up.index)
    return list(dict.fromkeys(order))


def plot_effects(view, focus, partner, partners, title, subtitle, dataset):
    """Render both endpoints with identical axes and one symmetric expression scale."""
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(9.5, max(4.6, 3.25 + 0.29 * len(partners))),
                             layout="constrained")
    fig.suptitle(f"{title}\n{dataset}", fontsize=13, fontweight="bold")
    # Preserve all focal columns, including absent perturbations and unmeasured RNA.
    panels = [view.loc[view.timepoint.eq(tp)].pivot(index=partner, columns=focus, values="median_log2fc")
              .reindex(index=partners, columns=FAMILY) for tp in TIMEPOINTS]
    finite = np.concatenate([panel.to_numpy().ravel() for panel in panels])
    finite = finite[np.isfinite(finite)]
    limit = float(np.max(np.abs(finite))) if finite.size and finite.any() else 1.0
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#d9dbdf")
    for ax, tp, panel in zip(axes, TIMEPOINTS, panels):
        ax.set_title({"1d": "1 day (24 h)", "4d": "4 days (96 h)"}[tp], fontsize=11)
        if not partners:
            ax.text(0.5, 0.5, "No ranked response available", transform=ax.transAxes,
                    ha="center", va="center")
            ax.set_axis_off()
            continue
        im = ax.imshow(panel, cmap=cmap, vmin=-limit, vmax=limit, aspect="auto", interpolation="nearest")
        # Mark single-guide measurements and opposing guide signs on the same cells as their medians.
        shown = view.loc[view.timepoint.eq(tp) & view[partner].isin(partners)]
        for mask, marker in [(shown.n_guides.eq(1), "."), (shown.n_up.gt(0) & shown.n_down.gt(0), "x")]:
            marked = shown.loc[mask]
            colors = np.where(marked.median_log2fc.abs() > 0.6 * limit, "white", "#393939")
            ax.scatter(pd.Index(FAMILY).get_indexer(marked[focus]), pd.Index(partners).get_indexer(marked[partner]),
                       marker=marker, s=14, c=colors, linewidths=0.7)
        ax.set_xticks(range(len(FAMILY)), FAMILY, rotation=30, ha="right", fontsize=9)
        ax.set_yticks(range(len(partners)), partners, fontsize=9)
        ax.set_xlabel("Responding transcript" if focus == "responding_gene" else "Silenced gene")
    if partners:
        axes[0].set_ylabel("Silenced gene" if focus == "responding_gene" else "Responding transcript")
        fig.colorbar(im, ax=axes, shrink=0.72, label="Median RNA log2 fold change")
    fig.supxlabel(f"{subtitle}\nGrey = unavailable     • = one guide     × = guides with opposing signs",
                  fontsize=9)
    return fig

def plot_guide_qc(frame, design_counts, source_dataset):
    """Show each observed guide and the within-target median self-expression effect."""
    from matplotlib.lines import Line2D

    guide_col = "legacy_assigned_feature_name"
    effect_col = "expression_effect_log2fc"
    family_rows = frame.loc[frame["legacy_silenced_gene"].isin(FAMILY)]
    family_rows = family_rows.loc[family_rows["timepoint"].isin(TIMEPOINTS)]

    # A shared row for each guide makes a missing measurement at one endpoint visible.
    rows = []
    for gene in FAMILY:
        rows.append((gene, None))
        guides = family_rows.loc[family_rows["legacy_silenced_gene"].eq(gene), guide_col]
        rows.extend((gene, guide) for guide in sorted(guides.dropna().unique()))
    fig, axes = plt.subplots(
        1, len(TIMEPOINTS), sharex=True, sharey=True,
        figsize=(10, 2.5 + 0.32 * len(rows)), squeeze=False,
    )
    median_color, guide_color = "#934419", "#236980"
    for ax, timepoint in zip(axes[0], TIMEPOINTS):
        endpoint = family_rows.loc[family_rows["timepoint"].eq(timepoint)]
        ax.axvline(0, color="0.4", linestyle="--", linewidth=1, zorder=0)
        ax.grid(axis="x", color="0.91", linewidth=0.8)
        for y, (gene, guide) in enumerate(rows):
            group = endpoint.loc[endpoint["legacy_silenced_gene"].eq(gene)]
            if guide is None:
                value = group[effect_col].median()
                marker, color = "D", median_color
                status = "No guide in design" if design_counts.get(gene, 0) == 0 else "No measured guide"
                ax.axhline(y - 0.5, color="0.86", linewidth=0.8, zorder=0)
            else:
                values = group.loc[group[guide_col].eq(guide), effect_col]
                value = values.item() if len(values) else float("nan")
                marker, color, status = "o", guide_color, "Unavailable"
            if pd.notna(value):
                ax.plot(value, y, marker=marker, color=color, markersize=6)
            else:
                ax.text(0.05, y, status, transform=ax.get_yaxis_transform(),
                        va="center", color="0.35", fontsize=8)
        ax.set_title({"1d": "1 day (24 h)", "4d": "4 days (96 h)"}.get(timepoint, timepoint))
        ax.set_xlabel("Self-expression log2 fold change")
        ax.tick_params(axis="y", length=0, pad=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[0, 0].set_ylim(len(rows) - 0.5, -0.5)
    axes[0, 0].set_yticks(range(len(rows)))
    labels = [guide or f"{gene} ({design_counts.get(gene, 0)} designed)" for gene, guide in rows]
    axes[0, 0].set_yticklabels(labels, fontsize=9)
    for label, (_, guide) in zip(axes[0, 0].get_yticklabels(), rows):
        if guide is None:
            label.set_fontweight("bold")
    fig.suptitle("CREB3 subfamily knockdown efficacy", y=0.99, fontsize=15)
    fig.text(0.5, 0.94, f"{source_dataset}  |  Target transcript relative to same-timepoint controls",
             ha="center", fontsize=10)
    handles = [
        Line2D([], [], color=guide_color, marker="o", linestyle="", label="Guide"),
        Line2D([], [], color=median_color, marker="D", linestyle="", label="Median across guides"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 0.97))
    return fig


def write_figures(effects, directory, top_per_sign, dataset):
    for direction, focus, partner in [
        ("incoming", "responding_gene", "perturbed_gene"),
        ("outgoing", "perturbed_gene", "responding_gene"),
    ]:
        # Keep paralog-to-paralog effects in a dedicated 4 × 4 view, outside both rankings.
        external = effects.loc[effects[focus].isin(FAMILY) & ~effects[partner].isin(FAMILY)]
        tf_flag = "perturbed_is_tf" if direction == "incoming" else "responding_is_tf"
        for universe, view in [("genes", external), ("tfs", external.loc[external[tf_flag]])]:
            partners = select_partners(view, focus, partner, top_per_sign)
            label = "TF" if universe == "tfs" else "gene"
            title = (f"CREB3-family RNA responses to other {label} knockdowns" if direction == "incoming"
                     else f"Other {label} transcripts responding to CREB3-family knockdown")
            subtitle = (f"Up to {top_per_sign} decreases and {top_per_sign} increases per family member, "
                        "ranked across both timepoints")
            fig = plot_effects(view, focus, partner, partners, title, subtitle, dataset)
            fig.savefig(directory / f"creb3_{direction}_{universe}_rna_1d_4d.png", dpi=180)
            plt.close(fig)

    # Keep the diagonal visible as an efficacy check alongside all measured paralog pairs.
    family = effects.loc[effects["perturbed_gene"].isin(FAMILY) & effects["responding_gene"].isin(FAMILY)]
    fig = plot_effects(family, "perturbed_gene", "responding_gene", list(FAMILY),
                       "RNA responses within the CREB3 subfamily",
                       "Columns identify the knockdown. The diagonal shows its on-target RNA effect.", dataset)
    fig.savefig(directory / "creb3_within_family_rna_1d_4d.png", dpi=180)
    plt.close(fig)


def main():
    from tempfile import TemporaryDirectory

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dataset", choices=["HT29_TReK", "HT29_TReK_xt2171", SOURCE_DATASET],
                        default=SOURCE_DATASET)
    parser.add_argument("--data-base", type=Path, default=DATA_BASE, help="Parent of dataset directories")
    parser.add_argument("--output-dir", type=Path, help="Default: results/creb3_perturbation/<dataset>")
    parser.add_argument("--top-per-sign", type=int, default=3, help="Display limit per focal gene and sign")
    parser.add_argument("--tf-list", type=Path, help="Optional TF annotations, one human gene symbol per line")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--guide-qc-only", action="store_true", help="Plot the tracked 06b on-target guide effects")
    mode.add_argument("--network-only", nargs="?", const="", metavar="EFFECTS_TSV",
                      help="Draw networks from the saved effect and coverage tables; defaults to this dataset's results")
    parser.add_argument("--network-per-sign", type=int, default=1,
                        help="Maximum partners per sign, focal gene and direction in each network ranking")
    args = parser.parse_args()
    if args.top_per_sign < 1 or args.network_per_sign < 1:
        parser.error("Display limits must be positive")

    data_root = args.data_base / args.source_dataset
    dataset_results = PROJECT_ROOT / "results/creb3_perturbation" / args.source_dataset
    output = args.output_dir or dataset_results
    print(f"Source dataset: {args.source_dataset}\nData root: {data_root}")
    if __package__:
        from .creb3_network import load_network_inputs, write_networks
    else:
        from creb3_network import load_network_inputs, write_networks
    if args.network_only is None:
        reference = pd.read_csv(PROJECT_ROOT / "preprocessing/config/TREK_HT29_Feature_ref_xt.csv", usecols=["name"])
        design_counts = reference["name"].drop_duplicates().str.rsplit("-", n=1).str[0].value_counts()

    if args.guide_qc_only:
        guide_file = (PROJECT_ROOT / "results/06b_metacells_apparent_protein_activity_turnover"
                      / args.source_dataset / "tables/guide_self_effects_with_activity_pattern.tsv.gz")
        if not guide_file.is_file():
            parser.error(f"Missing 06b guide export for the selected dataset: {guide_file}")
        guides = pd.read_csv(guide_file, sep="\t", usecols=["timepoint", TARGET, GUIDE, "expression_effect_log2fc"])
        print(f"Guide self-effects: {guide_file}")
    elif args.network_only is not None:
        effect_file = Path(args.network_only) if args.network_only else dataset_results / "creb3_rna_effects.tsv.gz"
        print(f"Network input: {effect_file}")
        effects, coverage = load_network_inputs(effect_file, args.source_dataset)
    else:
        signature = data_root / SIGNATURE
        if not signature.is_file():
            parser.error(f"Missing primary RNA signature: {signature}. Run where this dataset is mounted.")
        if __package__:
            from . import aracne3_utils
        else:
            import aracne3_utils
        if args.tf_list:
            tfs = set(aracne3_utils.load_regulators_from_file(args.tf_list))
            print(f"TF annotations: {args.tf_list}")
        else:
            tfs = set(aracne3_utils.load_regulators_from_pyviper_groups(("tfs",), species="human"))
            print("TF annotations: human pyVIPER TFs")
        print(f"RNA signature: {signature}")
        effects, coverage = read_effects(signature, design_counts, tfs)

    # Stage outputs before publishing and preserve any earlier figures and tables.
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        if args.guide_qc_only:
            fig = plot_guide_qc(guides, design_counts, args.source_dataset)
            fig.savefig(stage / "creb3_on_target_guide_rna_1d_4d.png", dpi=180)
            plt.close(fig)
        else:
            write_networks(effects, coverage, stage, FAMILY, TIMEPOINTS, args.source_dataset, args.network_per_sign)
            if args.network_only is None:
                write_figures(effects, stage, args.top_per_sign, args.source_dataset)
                effects.insert(0, "source_dataset", args.source_dataset)
                coverage.insert(0, "source_dataset", args.source_dataset)
                effects.sort_values(KEYS).to_csv(stage / "creb3_rna_effects.tsv.gz", sep="\t", index=False)
                coverage.to_csv(stage / "creb3_coverage.tsv", sep="\t", index=False)
        existing = [p.name for p in stage.iterdir() if (output / p.name).exists()]
        if existing:
            parser.error(f"Use a fresh --output-dir to preserve existing outputs: {', '.join(sorted(existing))}")
        for path in sorted(stage.iterdir()):
            # Hard-link a finished file on the same filesystem without overwriting a concurrent run.
            os.link(path, output / path.name)
            print(f"Saved {output / path.name}")


if __name__ == "__main__":
    main()
