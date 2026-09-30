"""Exercise missing-input preparation with tiny real AnnData files."""

import ast
import json
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from prepare_bonsai_inputs import prepare_inputs


def export_helpers():
    # Load the real helpers without unrelated scanpy/pyVIPER notebook dependencies.
    names = {"to_dense", "load_bonsai_input_matrices", "audit_bonsai_inputs", "export_bonsai_inputs"}
    tree = ast.parse(Path(__file__).with_name("utils.py").read_text())
    module = types.ModuleType("utils")
    module.__dict__.update(ad=ad, np=np, pd=pd, sparse=sparse)
    code = ast.Module(body=[n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names], type_ignores=[])
    exec(compile(code, "utils.py", "exec"), module.__dict__)
    return module


class BonsaiInputTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "fixture_dataset"
        self.output = self.root / "bonsai/test_run"
        self.signature = (self.root / "analysis/02b_pyviper_metacell_signature_generation/matrices"
                          / "HT29_TReK_legacy_assigned_feature_name_pyviper_metacell_log2fc_signature.h5ad")
        self.activity_path = self.root / "VIPER_activity/HT29_TReK_metacell_matched_interactome_pyviper_activity.h5ad"
        for path in (self.signature, self.activity_path):
            path.parent.mkdir(parents=True)
        obs = pd.DataFrame({"timepoint": ["1d"] * 4 + ["4d"] * 4,
                            "legacy_assigned_feature_name": [f"g{i}" for i in range(8)],
                            "legacy_silenced_gene": ["A", "B", "C", "CONTROL"] * 2,
                            "n_cells": np.arange(8) + 20}, index=[f"s{i}" for i in range(8)])
        signature = ad.AnnData(np.arange(32, dtype=float).reshape(8, 4), obs=obs,
                               var=pd.DataFrame(index=["RNA_ONLY", "R2", "R1", "R3"]))
        self.activity = ad.AnnData(np.arange(32, dtype=float).reshape(8, 4) - 13, obs=obs,
                                   var=pd.DataFrame(index=["R3", "R1", "R2", "ACT_ONLY"]))
        self.activity.uns["ht29_trek_pyviper"] = dict(source_dataset="fixture_dataset",
            signature_input_h5ad=str(self.signature), signature_centering="none", enrichment="area",
            interactome_path=str(self.root / "network.tsv"))
        signature.write_h5ad(self.signature)
        # Ensure export aligns rows by identifiers rather than position.
        self.activity[[5, 1, 7, 0, 4, 2, 6, 3]].copy().write_h5ad(self.activity_path)
        self.helpers = export_helpers()

    def prepare(self, timepoint):
        with patch.dict(sys.modules, {"utils": self.helpers}):
            prepare_inputs(self.root, "fixture_dataset", timepoint, self.output)

    def test_exports_both_timepoints_and_reuses_inputs(self):
        for timepoint, ids in (("1d", ["s0", "s1", "s2"]), ("4d", ["s4", "s5", "s6"])):
            self.prepare(timepoint)
            folder = self.output / f"{timepoint}_activity"
            np.testing.assert_allclose(np.loadtxt(folder / "features.txt"),
                                       self.activity[ids, ["R3", "R1", "R2"]].X.T)
            self.assertEqual((folder / "geneID.txt").read_text().splitlines(), ["R3", "R1", "R2"])
            annotations = pd.read_csv(folder / "annotations/guides.tsv", sep="\t")
            self.assertEqual(annotations.original_signature_id.tolist(), ids)
            self.assertEqual(annotations.cellID.tolist(), [f"leaf_{i:06d}" for i in range(3)])
            self.assertIn("n_cells", annotations)
            manifest = json.loads((folder / "input_manifest.json").read_text())
            self.assertEqual((manifest["n_guides"], manifest["n_features"]), (3, 3))
            before = (folder / "features.txt").stat().st_mtime_ns
            self.prepare(timepoint)
            self.assertEqual((folder / "features.txt").stat().st_mtime_ns, before)
        self.assertFalse((self.output / "1d_expression").exists())

    def test_partial_export_is_preserved(self):
        folder = self.output / "1d_activity"
        folder.mkdir(parents=True)
        (folder / "features.txt").write_text("existing input")
        with self.assertRaisesRegex(FileNotFoundError, "Incomplete Bonsai input"):
            self.prepare("1d")
        self.assertEqual((folder / "features.txt").read_text(), "existing input")

    def test_provenance_mismatch_stops_before_export(self):
        self.activity.uns["ht29_trek_pyviper"]["source_dataset"] = "wrong_dataset"
        self.activity.write_h5ad(self.activity_path)
        with self.assertRaisesRegex(ValueError, "provenance"):
            self.prepare("1d")
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
