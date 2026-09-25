"""Synthetic integration checks for Fishash metadata attachment."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import attach_fishash_assignments as join


class AttachmentTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / 'HT29_TReK_AJ065G_salvaged'
        directory = self.root / 'analysis/h5ad'
        directory.mkdir(parents=True)
        self.source = directory / f'{self.root.name}_joined_matrix_with_legacy_assignments.h5ad'
        self.output = directory / f'{self.root.name}_joined_matrix_with_fishash_and_legacy_assignments.h5ad'
        obs = pd.DataFrame({'dataset': [self.root.name] * 2, 'timepoint': ['4d', '1d'],
                            'barcode': ['AAAA-1', 'AAAA-1'],
                            'legacy_assignment_status': ['LEGACY_MISSING', 'SINGLET']},
                           index=['original_4d', 'original_1d'])
        self.adata = ad.AnnData(sparse.csr_matrix([[1, 2], [3, 4]]), obs=obs,
                               var=pd.DataFrame(index=['GENE1', 'GENE2']))
        self.adata.layers['counts'] = self.adata.X.copy()
        self.adata.write_h5ad(self.source)
        self.manifest = self.root / 'manifest.tsv'
        self.manifest.write_text('timepoint\tgex_sample\tfeature_sample\n1d\tAJ066A\tAJ066FA\n4d\tAJ065A\tAJ065FA\n')
        self.calls_root = self.root / 'guide_assignment/fishash_v1'
        for tp, sample, status, n, guides in [('1d', 'AJ066', 'SINGLET', 1, 'g1'),
                                              ('4d', 'AJ065', 'UNASSIGNED', 0, '')]:
            folder = self.calls_root / tp / f'{sample}FA'
            folder.mkdir(parents=True)
            pd.DataFrame([dict(timepoint=tp, feature_sample=f'{sample}FA', gex_sample=f'{sample}A',
                               cell_barcode='AAAA-1', assignment_status=status, n_guides=n,
                               guide_ids=guides, guide_names=guides, total_guide_umis=n * 10)]).to_csv(
                                   folder / 'assignments.tsv', sep='\t', index=False)

    def test_roundtrip_preserves_counts_order_and_legacy(self):
        command = [sys.executable, join.__file__, '--data-root', str(self.root), '--manifest', str(self.manifest)]
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        actual = ad.read_h5ad(self.output)
        np.testing.assert_array_equal(actual.X.toarray(), self.adata.X.toarray())
        np.testing.assert_array_equal(actual.layers['counts'].toarray(), self.adata.X.toarray())
        self.assertEqual(list(actual.obs_names), list(self.adata.obs_names))
        self.assertEqual(list(actual.var_names), list(self.adata.var_names))
        self.assertEqual(list(actual.obs.legacy_assignment_status), ['LEGACY_MISSING', 'SINGLET'])
        self.assertEqual(list(actual.obs.fishash_assignment_status), ['UNASSIGNED', 'SINGLET'])
        self.assertNotIn('fishash_assignment_status', ad.read_h5ad(self.source).obs)
        self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)

    def test_missing_library_and_duplicate_cells_fail(self):
        calls, _ = join.read_calls(self.calls_root, self.manifest)
        with self.assertRaises(ValueError):
            join.attach(self.adata, calls.iloc[:1], self.root.name)
        self.adata.obs['timepoint'] = '1d'
        with self.assertRaises(ValueError):
            join.attach(self.adata, calls, self.root.name)
        (self.calls_root / '1d/AJ066FA/assignments.tsv').unlink()
        with self.assertRaises(FileNotFoundError):
            join.read_calls(self.calls_root, self.manifest)


if __name__ == '__main__':
    unittest.main()
