"""Draw directed knockdown-to-RNA networks from the CREB3 expression-effect table."""
from pathlib import Path
from textwrap import fill

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
import pandas as pd

SOURCE, READOUT = "perturbed_gene", "responding_gene"
PAIR = [SOURCE, READOUT]
EFFECT = "median_log2fc"
LOWER_RNA, HIGHER_RNA = "#21668a", "#b34529"


def select_external_pairs(rows, focal_col, timepoints, mode, per_sign):
    """Select directed pairs for display. Return which endpoints nominated each pair."""
    candidates = rows.loc[rows[EFFECT].ne(0)].copy()
    candidates["sign"] = np.sign(candidates[EFFECT])
    candidates["size"] = candidates[EFFECT].abs()
    keys = ["timepoint", focal_col, "sign"]
    if mode == "peaks":
        # Nominate both tails at each endpoint, then keep the union in both panels.
        ranked = candidates.sort_values(["size", *PAIR], ascending=[False, True, True])
        chosen = ranked.groupby(keys, sort=False).head(per_sign)
        return chosen.sort_values("timepoint").groupby(PAIR)["timepoint"].agg(",".join).rename("selected_at").reset_index()

    # A persistent increase/decrease must be observed in the same direction at both times.
    candidates["agreement"] = (candidates["n_guides"].ge(2) &
                               candidates[["n_down", "n_up"]].max(axis=1).eq(candidates["n_guides"]))
    repeated = candidates.groupby(PAIR + ["sign"], as_index=False).agg(
        n_times=("timepoint", "nunique"), all_agree=("agreement", "all"), smaller_effect=("size", "min"))
    repeated = repeated.loc[repeated.n_times.eq(len(timepoints))]
    # Prefer multi-guide agreement at both endpoints, then the smaller of the two magnitudes.
    ranked = repeated.sort_values(["all_agree", "smaller_effect", *PAIR], ascending=[False, False, True, True])
    chosen = ranked.groupby([focal_col, "sign"], sort=False).head(per_sign)
    return chosen[PAIR].assign(selected_at=",".join(timepoints))


def plot_external_network(edges, coverage, family, timepoints, title, selection_note, dataset):
    """Draw incoming and outgoing RNA effects in fixed family lanes across endpoints."""

    down, up = LOWER_RNA, HIGHER_RNA
    ink, subtle = "#26394A", "#526472"
    measures = edges.set_index(["timepoint", "perturbed_gene", "responding_gene"])
    assay = coverage.set_index(["timepoint", "gene"])
    max_effect = edges["median_log2fc"].abs().max() if not edges.empty else 0
    # Reuse the union of selected partners so an absent measurement keeps its place.
    lanes = []
    start = 0
    for gene in family:
        incoming = sorted(edges.loc[edges.responding_gene.eq(gene), "perturbed_gene"].unique())
        outgoing = sorted(edges.loc[edges.perturbed_gene.eq(gene), "responding_gene"].unique())
        height = max(2, len(incoming), len(outgoing))
        lanes.append((gene, incoming, outgoing, start, height))
        start += height + 0.48

    caption = fill(selection_note, width=164)
    header_inches = 1.33 + 0.18 * caption.count("\n")
    height_inches = max(6.4, start * 0.49 + header_inches + 0.92)
    fig, axes = plt.subplots(1, len(timepoints), squeeze=False, sharex=True, sharey=True,
                             figsize=(16.0, height_inches))
    fig.subplots_adjust(left=0.024, right=0.986, wspace=0.045,
                        top=1 - header_inches / height_inches, bottom=0.81 / height_inches)
    fig.text(0.028, 1 - 0.13 / height_inches, title, fontsize=18, fontweight="bold", color=ink, va="top")
    fig.text(0.028, 1 - 0.46 / height_inches, dataset, fontsize=10, color=subtle, va="top")
    fig.text(0.028, 1 - 0.71 / height_inches, caption, fontsize=10, color=ink, va="top")

    for ax, tp in zip(axes[0], timepoints):
        ax.set_xlim(0, 1)
        ax.set_ylim(start - 0.45, -0.95)
        ax.axis("off")
        ax.set_title({"1d": "24 hours", "4d": "96 hours"}.get(tp, tp), fontsize=15,
                     fontweight="bold", color=ink, pad=10)
        for x, label, align in ((0.217, "Silenced gene", "right"), (0.5, "CREB3 family", "center"),
                                (0.783, "Responding RNA", "left")):
            ax.text(x, -0.68, label, ha=align, va="center", color=subtle, fontsize=10)
        for k, (gene, incoming, outgoing, first, height) in enumerate(lanes):
            midpoint = first + (height - 1) / 2
            if k % 2 == 0:
                ax.axhspan(first - 0.44, first + height - 0.55, color="#F4F7F8", lw=0)
            if (tp, gene) in assay.index:
                row = assay.loc[(tp, gene)]
                count = int(row.observed_guides)
                status = f"{count} KD guide{'s' if count != 1 else ''}" if count else "No KD guides"
                if not row.rna_feature_present:
                    status += " · RNA unavailable"
            else:
                status = "Coverage unavailable"
            ax.text(0.5, midpoint, gene, ha="center", va="center", fontsize=12, color="white",
                    fontweight="bold", bbox=dict(boxstyle="round,pad=0.34", fc="#304A5B", ec="none"),
                    zorder=3)
            ax.text(0.5, midpoint + 0.45, status, ha="center", va="center", fontsize=8, color=subtle)

            for side, partners in (("in", incoming), ("out", outgoing)):
                for i, partner in enumerate(partners):
                    y = midpoint + i - (len(partners) - 1) / 2
                    # Spread the arrowheads along the focal node so signs remain visible.
                    port_y = midpoint + 0.32 * (i - (len(partners) - 1) / 2) / max(1, len(partners) - 1)
                    if side == "in":
                        key = (tp, partner, gene)
                        tail, head = (0.23, y), (0.431, port_y)
                        label_x, align = 0.217, "right"
                    else:
                        key = (tp, gene, partner)
                        tail, head = (0.569, port_y), (0.77, y)
                        label_x, align = 0.783, "left"
                    color, detail = subtle, "Unavailable"
                    if key in measures.index:
                        effect = measures.loc[key]
                        value = effect.median_log2fc
                        if value == 0:
                            detail = "Median = 0"
                        elif pd.notna(value):
                            color = up if value > 0 else down
                            agree = effect.n_up if value > 0 else effect.n_down
                            # Preserve very small signed values that would round to zero at two decimals.
                            number = f"{value:+.2f}" if abs(value) >= 0.005 else f"{value:+.1g}"
                            detail = f"{number}   {int(agree)}/{int(effect.n_guides)}"
                            arrow = FancyArrowPatch(tail, head, arrowstyle="-|>", mutation_scale=13,
                                                    linewidth=0.8 + 2.4 * abs(value) / max_effect,
                                                    color=color, shrinkA=0, shrinkB=0, zorder=2)
                            ax.add_patch(arrow)
                    ax.text(label_x, y - 0.02, partner, ha=align, va="bottom", color=ink,
                            fontsize=9.5 if len(partner) <= 17 else 8, fontweight="semibold")
                    ax.text(label_x, y + 0.02, detail, ha=align, va="top", color=color, fontsize=8.3)

    fig.text(0.028, 0.56 / height_inches, "↓ RNA after knockdown", color=down, fontsize=10, weight="bold")
    fig.text(0.202, 0.56 / height_inches, "↑ RNA after knockdown", color=up, fontsize=10, weight="bold")
    fig.text(0.38, 0.56 / height_inches, "Arrow width scales with |log2FC| across both panels. Labels give median log2FC and same-sign guides / total.",
             color=ink, fontsize=9.5)
    fig.text(0.028, 0.23 / height_inches, "Arrows point from the silenced gene to the responding transcript. A two-arrow path joins two separate knockdowns. Mediation requires independent evidence.",
             color=subtle, fontsize=9.5)
    return fig


def plot_family_network(edges, coverage, family, timepoints, dataset):
    """Draw signed RNA responses between paralogs, including reciprocal measurements."""

    # A triangle separates reciprocal edges among the three designed perturbations.
    positions = {"CREB3L1": (0., 1.42), "CREB3L2": (-1., 0.),
                 "CREB3L4": (1., 0.), "CREB3L3": (0., -0.80)}
    lower, higher = LOWER_RNA, HIGHER_RNA
    fig, axes = plt.subplots(1, len(timepoints), squeeze=False, figsize=(12, 5.7))
    fig.subplots_adjust(left=.025, right=.975, top=.79, bottom=.14, wspace=.03)
    fig.text(.5, .962, "RNA responses between CREB3 paralogs", ha="center",
             fontsize=18, fontweight="bold", color="#233b49")
    fig.text(.5, .909, f"{dataset}   ·   Arrow runs from silenced gene to responding transcript",
             ha="center", fontsize=10, color="#44545d")
    fig.text(.47, .857, "Blue   Lower RNA after knockdown", ha="right", color=lower, fontsize=10)
    fig.text(.53, .857, "Red   Higher RNA after knockdown", ha="left", color=higher, fontsize=10)

    for ax, tp in zip(axes[0], timepoints):
        ax.set(xlim=(-1.60, 1.60), ylim=(-1.07, 1.74), aspect="equal")
        ax.set_axis_off()
        ax.set_title({"1d": "24 hours", "4d": "96 hours"}.get(tp, tp),
                     fontsize=13, fontweight="bold", pad=4, color="#233b49")
        local = coverage.loc[coverage.timepoint.eq(tp)].set_index("gene")
        all_pairs = edges.loc[edges.timepoint.eq(tp)]
        boxes = {}
        for gene in family:
            x, y = positions[gene]
            row = local.loc[gene]
            n = int(row.observed_guides)
            # The outline distinguishes a measured focal transcript with no perturbation.
            box = FancyBboxPatch((x-.30, y-.12), .60, .24, boxstyle="round,pad=.025,rounding_size=.06",
                                 linewidth=1.2, edgecolor="#527176", facecolor="#f1f6f5",
                                 linestyle="solid" if n else "dashed", zorder=3)
            ax.add_patch(box)
            boxes[gene] = box
            ax.text(x, y+.036, gene, ha="center", va="center", fontsize=10,
                    fontweight="bold", color="#233b49", zorder=4)
            status = f"{n} guide" if n == 1 else f"{n} guides"
            if not row.rna_feature_present:
                status += " · RNA absent"
            ax.text(x, y-.052, status, ha="center", va="center", fontsize=8, color="#44545d", zorder=4)

            if not n:
                incoming = all_pairs.loc[all_pairs.responding_gene.eq(gene), "median_log2fc"]
                annotation = (f"{incoming.eq(0).sum()}/{len(incoming)} measured incoming medians are zero"
                              if len(incoming) else "No measured incoming pairs")
                ax.text(x, y-.21, annotation, ha="center", va="top", fontsize=8, color="#44545d")

        # Reversing an arrow bends the arc onto the other side of the same two nodes.
        local_edges = all_pairs.loc[all_pairs.median_log2fc.ne(0)]
        for edge in local_edges.itertuples(index=False):
            src, dst, effect = edge.perturbed_gene, edge.responding_gene, edge.median_log2fc
            a, b = np.array(positions[src]), np.array(positions[dst])
            color = higher if effect > 0 else lower
            curvature = .23
            arrow = FancyArrowPatch(a, b, patchA=boxes[src], patchB=boxes[dst], shrinkA=2, shrinkB=2,
                                    connectionstyle=f"arc3,rad={curvature}", arrowstyle="-|>",
                                    linewidth=1.6, mutation_scale=14, color=color, zorder=1)
            ax.add_patch(arrow)
            dx, dy = b-a
            lx, ly = (a+b)/2 + curvature/2 * np.array((dy, -dx))
            support = edge.n_up if effect > 0 else edge.n_down
            ax.text(lx, ly, f"{effect:+.3g} ({support}/{edge.n_guides})", ha="center", va="center",
                    fontsize=8.5, color=color, zorder=2,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.2})

    fig.text(.5, .09, "Labels give median RNA log2 fold change and guides agreeing with its sign / total guides.",
             ha="center", fontsize=9.5, color="#344b55")
    fig.text(.5, .044, "Zero medians have no arrow. A node with zero guides has no measured outgoing response. Self-effects are omitted.",
             ha="center", fontsize=9, color="#44545d")
    return fig


def plot_network_overview(edges, coverage, family, timepoints, dataset):
    """Show the selected external and within-family responses in a common directed graph."""

    blue, red, ink = LOWER_RNA, HIGHER_RNA, "#233b49"
    positions = {"CREB3L1": (0., .72), "CREB3L2": (-1.05, -.47),
                 "CREB3L4": (1.05, -.47), "CREB3L3": (0., -1.62)}
    bearings = {"CREB3L1": 90, "CREB3L2": 213, "CREB3L4": -33, "CREB3L3": -90}
    # Place each external gene once. A shared partner keeps its position in both panels.
    external = edges.loc[~(edges.perturbed_gene.isin(family) & edges.responding_gene.isin(family))]
    for focal in family:
        sources = sorted(set(external.loc[external.responding_gene.eq(focal), "perturbed_gene"]))
        targets = sorted(set(external.loc[external.perturbed_gene.eq(focal), "responding_gene"]))
        partners = [p for p in dict.fromkeys(sources + targets) if p not in positions]
        angles = np.linspace(65, -65, len(partners)) if len(partners) > 1 else [0]
        for partner, offset in zip(partners, angles):
            theta = np.deg2rad(bearings[focal] + offset)
            positions[partner] = np.array(positions[focal]) + 1.13 * np.array([np.cos(theta), np.sin(theta)])

    # Both endpoints use the same node coordinates and the same line-width scale.
    xy = np.array(list(positions.values()))
    scale = max(edges.median_log2fc.abs().max(), 1e-8) if not edges.empty else 1.
    fig, axes = plt.subplots(1, len(timepoints), squeeze=False, sharex=True, sharey=True,
                             figsize=(16, 7.5))
    fig.subplots_adjust(left=.018, right=.982, top=.805, bottom=.178, wspace=.04)
    fig.text(.5, .96, "The CREB3 subfamily perturbation network", ha="center",
             color=ink, fontsize=20, fontweight="bold")
    fig.text(.5, .908, f"{dataset}   ·   Arrows point from the silenced gene to the responding RNA",
             ha="center", fontsize=11, color=ink)
    for ax, tp in zip(axes[0], timepoints):
        ax.set(xlim=(xy[:, 0].min()-.45, xy[:, 0].max()+.45),
               ylim=(xy[:, 1].min()-.17, xy[:, 1].max()+.18), aspect="equal")
        ax.set_axis_off()
        ax.set_title({"1d": "24 hours", "4d": "96 hours"}.get(tp, tp), fontsize=14,
                     color=ink, fontweight="bold", pad=9)
        local = coverage.loc[coverage.timepoint.eq(tp)].set_index("gene")
        boxes = {}
        for gene, (x, y) in positions.items():
            focal = gene in family
            unassayed = focal and local.at[gene, "observed_guides"] == 0
            label = f"{gene}\n0 guides" if unassayed else gene
            width = .15 + len(gene)*(.084 if focal else .068)
            height = .30 if unassayed else .19
            box = FancyBboxPatch((x-width/2, y-height/2), width, height,
                                 boxstyle="round,pad=.016,rounding_size=.045",
                                 edgecolor="#5e7e82" if focal else "#b7c6c9",
                                 facecolor="#e4efed" if focal else "white", linewidth=1.2 if focal else .8,
                                 linestyle="dashed" if unassayed else "solid", zorder=3)
            ax.add_patch(box)
            boxes[gene] = box
            ax.text(x, y, label, ha="center", va="center", color=ink, fontsize=10 if focal else 9,
                    fontweight="bold" if focal else "normal", zorder=4)

        measured = edges.loc[edges.timepoint.eq(tp) & edges.median_log2fc.ne(0)]
        pairs = set(zip(measured.perturbed_gene, measured.responding_gene))
        for e in measured.itertuples(index=False):
            src, dst = e.perturbed_gene, e.responding_gene
            if src == dst:
                continue
            effect = e.median_log2fc
            agree = e.n_guides >= 2 and max(e.n_down, e.n_up) == e.n_guides
            bend = .22 if (dst, src) in pairs else 0.
            arrow = FancyArrowPatch(positions[src], positions[dst], patchA=boxes[src], patchB=boxes[dst],
                                    connectionstyle=f"arc3,rad={bend}", arrowstyle="-|>",
                                    shrinkA=3, shrinkB=3, color=red if effect > 0 else blue,
                                    linewidth=.8 + 3 * abs(effect)/scale, mutation_scale=15,
                                    linestyle="solid" if agree else "dashed", zorder=1)
            ax.add_patch(arrow)
    handles = [Line2D([], [], color=blue, lw=2, label="Lower RNA after knockdown"),
               Line2D([], [], color=red, lw=2, label="Higher RNA after knockdown"),
               Line2D([], [], color=ink, lw=.8+3*.25, label=f"|log2FC| {scale*.25:.2g}"),
               Line2D([], [], color=ink, lw=.8+3*.75, label=f"|log2FC| {scale*.75:.2g}"),
               Line2D([], [], color=ink, lw=1.5, ls="--", label="Single guide or incomplete sign agreement")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5,.09), ncol=5, frameon=False,
               fontsize=9.5, handlelength=2)
    fig.text(.5, .071, "External partners show up to one increase and one decrease per paralog and direction "
             "with the same sign at both times. Ranking favors guide agreement.", ha="center", fontsize=10, color=ink)
    fig.text(.5, .031, "All nonzero responses between distinct paralogs are shown. "
             "Each arrow may reflect a direct or indirect response. A two-arrow path joins two separate knockdowns.",
             ha="center", fontsize=10, color=ink)
    return fig


def write_networks(effects, coverage, directory, family, timepoints, dataset, per_sign=1):
    """Write a family-centered overview, focused networks and their source measurements."""
    src_family = effects[SOURCE].isin(family)
    dst_family = effects[READOUT].isin(family)
    edge_sets = []
    overview_parts = []
    for universe, label in [("genes", "All genes"), ("tfs", "TF partners")]:
        for mode in ["peaks", "persistent"]:
            parts = []
            for direction, focal, mask, tf_col in [
                ("incoming", READOUT, ~src_family & dst_family, "perturbed_is_tf"),
                ("outgoing", SOURCE, src_family & ~dst_family, "responding_is_tf"),
            ]:
                view = effects.loc[mask & effects[tf_col]] if universe == "tfs" else effects.loc[mask]
                pairs = select_external_pairs(view, focal, timepoints, mode, per_sign)
                # Retain the measured counterpart even if its effect is zero, weak or reversed.
                rows = view.merge(pairs, on=PAIR, validate="many_to_one")
                parts.append(rows.assign(direction=direction))
                if universe == "genes" and mode == "persistent":
                    # Keep the overview readable even when more partners are requested in the focused plots.
                    if per_sign > 1:
                        first = select_external_pairs(rows, focal, timepoints, mode, 1)
                        rows = rows.merge(first[PAIR], on=PAIR, validate="many_to_one")
                    overview_parts.append(rows.assign(direction=direction))
            chosen = pd.concat(parts, ignore_index=True)
            view_name = f"{universe}_{mode}"
            edge_sets.append(chosen.assign(view=view_name))
            if mode == "peaks":
                title = f"CREB3 network · Largest RNA responses at each timepoint · {label}"
                note = (f"Up to {per_sign} increase and {per_sign} decrease per paralog and direction at each "
                        "endpoint. Both panels show the union.")
            else:
                title = f"CREB3 network · Responses with the same sign at both timepoints · {label}"
                note = (f"Up to {per_sign} per sign, paralog and direction. Ranked by multi-guide agreement "
                        "at both times, then by the smaller absolute effect.")
            fig = plot_external_network(chosen, coverage, family, timepoints, title, note, dataset)
            fig.savefig(directory / f"creb3_network_{view_name}_rna_1d_4d.png", dpi=180, bbox_inches="tight")
            plt.close(fig)

    # Diagonal measurements quantify on-target efficacy and do not demonstrate autoregulation.
    paralogs = effects.loc[src_family & dst_family & effects[SOURCE].ne(effects[READOUT])]
    fig = plot_family_network(paralogs, coverage, family, timepoints, dataset)
    fig.savefig(directory / "creb3_network_within_family_rna_1d_4d.png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    internal = paralogs.assign(direction="within_family", selected_at="all measured")
    edge_sets.append(internal.assign(view="within_family"))
    overview = pd.concat([*overview_parts, internal], ignore_index=True)
    fig = plot_network_overview(overview, coverage, family, timepoints, dataset)
    fig.savefig(directory / "creb3_network_overview_rna_1d_4d.png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    edge_sets.append(overview.assign(view="overview"))
    edges = pd.concat(edge_sets, ignore_index=True).assign(source_dataset=dataset)
    columns = ["source_dataset", "view", "direction", "selected_at", "timepoint", *PAIR, EFFECT,
               "n_guides", "n_down", "n_up", "perturbed_is_tf", "responding_is_tf"]
    edges.sort_values(["view", "direction", *PAIR, "timepoint"]).to_csv(
        directory / "creb3_network_edges_1d_4d.tsv", columns=columns, sep="\t", index=False)


def load_network_inputs(effect_file, dataset):
    """Load the paired exports produced by the main analysis and check their provenance."""
    effect_file = Path(effect_file)
    effects = pd.read_csv(effect_file, sep="\t", keep_default_na=False)
    coverage = pd.read_csv(effect_file.with_name("creb3_coverage.tsv"), sep="\t", keep_default_na=False)
    for frame, keys in [(effects, ["timepoint", *PAIR]), (coverage, ["timepoint", "gene"])]:
        if set(frame["source_dataset"]) != {dataset}:
            raise ValueError(f"Expected only dataset {dataset!r} in the saved network inputs.")
        if frame.duplicated(keys).any():
            raise ValueError(f"Duplicate measurements in network inputs for {keys}.")
    return effects, coverage
