"""Check panel coverage, scoring, and notebook execution on tiny synthetic inputs."""

import ast
import contextlib
import io
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest.mock import patch

import anndata as ad
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
import networkx as nx
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "notebooks/07b_metacells_colon_cancer_pathway_perturbation.ipynb"


def panel_helpers():
    # Follow the repo's AST-loading pattern to avoid unrelated inference dependencies.
    tree = ast.parse((ROOT / "scripts/utils.py").read_text())
    names = {"to_dense", "cancer_panel_coverage", "build_grouped_pathway_effects",
             "build_paired_regulator_activity_changes", "build_regulon_support_changes",
             "plot_downstream_response_timecourse", "plot_group_protein_dotplot",
             "highest_likelihood_shortest_paths", "trace_panel_effects", "plot_paired_regulator_activity_changes",
             "plot_pathway_activity_overview", "plot_pathway_perturbation_network",
             "plot_regulon_support_changes", "plot_turnover_effect_heatmap",
             "summarize_downstream_responses", "summarize_group_protein_effects",
             "_evenly_spaced_positions", "_grouped_source_positions",
             "_plot_pathway_overview_panel", "_draw_canonical_pathway",
             "_build_pathway_trace_layout", "_draw_pathway_trace_branches"}
    module = types.ModuleType("utils")
    module.__dict__.update(np=np, pd=pd, mpl=mpl, plt=plt, nx=nx, sparse=sparse,
                           Line2D=Line2D, FancyArrowPatch=FancyArrowPatch)
    code = ast.Module(body=[node for node in tree.body
                           if isinstance(node, ast.FunctionDef) and node.name in names],
                      type_ignores=[])
    exec(compile(code, "utils.py", "exec"), module.__dict__)
    return module


def make_inputs(namespace, missing_activity=()):
    """Generate paired guides, four self-activity patterns, and small regulons."""
    targets = [f"KD{i}" for i in range(11)]
    groups = namespace["ACTIVITY_PATTERN_ORDER"]
    patterns = [groups[0]] * 2 + [groups[1]] * 5 + [groups[2]] * 2 + [groups[3]] * 2
    members = [gene for genes in namespace["CANCER_PANELS"].values() for gene in genes]
    genes = members + targets + ["INTERMEDIATE"]
    rows = [(time, target, guide) for time in ["1d", "4d"]
            for target in targets for guide in range(3)]
    obs = pd.DataFrame(rows, columns=["timepoint", "legacy_silenced_gene", "guide"])
    obs["legacy_assigned_feature_name"] = [f"{t}_g{g}" for _, t, g in rows]
    obs.index = [f"signature{i}" for i in range(len(obs))]
    rng = np.random.default_rng(42)
    expression = rng.normal(size=(len(rows), len(genes)))
    activity = rng.normal(size=expression.shape)
    signs = [(2, -2), (-2, -2), (2, 2), (-2, 2)]
    for i, (time, target, _) in enumerate(rows):
        expression[i, genes.index(target)] = -1.5
        group = patterns[targets.index(target)]
        activity[i, genes.index(target)] = signs[groups.index(group)][time == "4d"]
    signature = ad.AnnData(expression, obs=obs.copy(), var=pd.DataFrame(index=genes))
    pa = ad.AnnData(activity, obs=obs.copy(), var=pd.DataFrame(index=genes))
    edges = pd.DataFrame([
        (regulator, target, 0.15, 0.5) for regulator in genes for target in genes
        if regulator != target and (regulator in targets or target in members[:5])
    ], columns=["regulator", "target", "mor", "likelihood"])
    network_path = namespace["DATA_ROOT"] / "fixture_interactome.tsv"
    for key in ["SIGNATURE_PATH", "ACTIVITY_PATH", "INTERACTOME_SUMMARY_PATH", "TURNOVER_GROUP_PATH"]:
        namespace[key].parent.mkdir(parents=True, exist_ok=True)
    edges.to_csv(network_path, sep="\t", index=False)
    pd.DataFrame({"network_group_safe": ["1d", "4d"],
                  "interactome_path": [str(network_path)] * 2}).to_csv(
                      namespace["INTERACTOME_SUMMARY_PATH"], sep="\t", index=False)
    pd.DataFrame({"legacy_silenced_gene": targets, "activity_pattern": patterns}).to_csv(
        namespace["TURNOVER_GROUP_PATH"], sep="\t", index=False)
    pa.uns["ht29_trek_pyviper"] = {
        "source_dataset": namespace["SOURCE_DATASET"],
        "signature_input_h5ad": str(namespace["SIGNATURE_PATH"]),
        "interactome_path": str(network_path), "interactome_mode": "integrated",
        "signature_centering": "none", "enrichment": "area",
    }
    signature.write_h5ad(namespace["SIGNATURE_PATH"])
    pa[::-1, ~pa.var_names.isin(missing_activity)].copy().write_h5ad(namespace["ACTIVITY_PATH"])


class CancerPanelTests(unittest.TestCase):
    def test_coverage_requires_both_matrices_and_half_panel(self):
        helpers = panel_helpers()
        panels = {"small": ["A", "B", "C"], "large": list("ABCDEFG")}
        audit, summary, kept = helpers.cancer_panel_coverage(panels, list("ABC"), list("ABC"))
        self.assertEqual(kept, {"small": ["A", "B", "C"]})
        _, _, kept = helpers.cancer_panel_coverage(panels, list("ABC"), list("AB"))
        self.assertFalse(kept)
        self.assertEqual(len(audit), 10)
        self.assertEqual(summary.set_index("panel").loc["large", "n_dropped"], 4)

    def test_panel_mean_preserves_sign_and_differs_from_default_median(self):
        helpers = panel_helpers()
        effects = pd.DataFrame({"group": ["g"]*3, "target": ["KD"]*3,
                                "pathway": ["panel"]*3, "pathway_gene": list("ABC"),
                                "timepoint": ["1d"]*3, "viper_activity": [-3., -3., 9.]})
        args = (effects, {"panel": list("ABC")}, "group", "target", "timepoint")
        scores, _ = helpers.summarize_downstream_responses(*args, member_aggregation="mean")
        self.assertEqual(scores.downstream_response.iloc[0], 1.)
        scores, _ = helpers.summarize_downstream_responses(*args)
        self.assertEqual(scores.downstream_response.iloc[0], -3.)

    def test_notebook_all_panels_and_missing_members(self):
        notebook = json.loads(NOTEBOOK.read_text())
        for missing in [(), ("EPAS1", "LGR5")]:
            with self.subTest(missing=missing), tempfile.TemporaryDirectory() as folder:
                namespace = {"__name__": "__main__"}
                helpers = panel_helpers()
                def render(figure, *args, **kwargs):
                    # Render the full figure without creating large test artifacts.
                    figure.set_dpi(35)
                    figure.canvas.draw()
                with patch.dict("sys.modules", {"utils": helpers}), \
                     patch("matplotlib.figure.Figure.savefig", render), \
                     patch("matplotlib.pyplot.show"), \
                     contextlib.redirect_stdout(io.StringIO()):
                    for cell in notebook["cells"]:
                        if cell["cell_type"] != "code":
                            continue
                        code = "".join(cell["source"])
                        code = code.replace("from IPython.display import display", "display = lambda *args: None")
                        code = code.replace("/groups/ac2248_gp/pd2853/projects/HT29_TReK", folder + "/project")
                        code = code.replace("/groups/ac2248_gp/pd2853/data", folder + "/data")
                        if code.startswith("for label, path in"):
                            make_inputs(namespace, missing)
                        exec(compile(code, f"07b:{cell.get('id')}", "exec"), namespace)
                        namespace["display"] = lambda *args: None
                self.assertEqual(len(namespace["CANCER_PANELS"]), 7)
                self.assertEqual(len(namespace["retained_pathway_genes"]), 6 if missing else 7)
                self.assertEqual(len(namespace["focus_regulators"]), 6 if missing else 7)
                pairs = namespace["pattern_network_edges"].groupby(
                    ["activity_pattern", "pathway", "legacy_silenced_gene", "pathway_gene"]
                ).timepoint.nunique()
                self.assertTrue(pairs.eq(2).all())
                scores = namespace["target_output_scores"]
                self.assertTrue(scores.n_output_proteins.ge(3).all())
                self.assertTrue(namespace["selected_perturbations"].passes_selection_filter.all())
                plt.close("all")

    def test_trace_keeps_paired_endpoint_when_only_one_network_has_a_path(self):
        helpers = panel_helpers()
        edges = pd.DataFrame({
            "selection_timepoint": ["4d", "4d"], "timepoint": ["1d", "4d"],
            "pathway": ["panel", "panel"], "target": ["KD", "KD"],
            "pathway_gene": ["A", "A"], "viper_activity": [-2., 3.],
            "abs_viper_activity": [2., 3.],
        })
        early = nx.DiGraph()
        early.add_edge("KD", "MID", mor=-0.2, likelihood=0.8)
        early.add_edge("MID", "A", mor=0.3, likelihood=0.5)
        traces, effects = helpers.trace_panel_effects(
            edges, {"1d": early, "4d": nx.DiGraph()}, ["panel"],
            ["1d", "4d"], "target", "timepoint", "4d", 3, 100, 100, 10,
        )
        self.assertEqual(effects.pathway_gene.tolist(), ["A", "A"])
        self.assertEqual(effects.aracne_path_found.tolist(), [True, False])
        self.assertEqual(traces.loc[traces.timepoint.eq("1d"), "path_nodes"].unique().tolist(),
                         ["KD|MID|A"])
        self.assertTrue(traces.loc[traces.timepoint.eq("4d"), "aracne_mor"].isna().all())


if __name__ == "__main__":
    unittest.main()
