"""Verify diagnostic translation direction and joint guide/cell accounting."""

from collections import Counter
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import diagnose_barcode_translation as diagnostic


class TranslationTests(unittest.TestCase):
    def test_translation_and_joint_evidence(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            table = root / 'translation.gz'
            with gzip.open(table, 'wt') as handle:
                handle.write('TTTT CCCC\nGGGG AAAA\n')
            maps, rows = diagnostic.load_translations(table, {'TTTT', 'CCCC'}, 4)
            self.assertEqual(rows, 2)
            self.assertEqual(maps['column1_to_column2'], {'TTTT': 'CCCC'})
            self.assertEqual(maps['column2_to_column1'], {'CCCC': 'TTTT'})
            whitelist = root / 'TRU.txt'
            whitelist.write_text('CCCC\nAAAA\n')
            valid = diagnostic.whitelist_members(whitelist, {'CCCC', 'TTTT'}, 4)
            self.assertEqual(valid, {'CCCC'})
            index = {'CCCC': {'4d:1', '1d:1'}}
            libraries = {'4d:1': {'sample': 'AJ065A'}, '1d:1': {'sample': 'AJ066A'}}
            reads = Counter({('TTTT', True): 5, ('TTTT', False): 2, ('NNNN', True): 1})
            result = diagnostic.evaluate(reads, maps['column1_to_column2'], valid, index, libraries)
            self.assertEqual(result['summary']['any_GEX_cell_pairs'], 7)
            self.assertEqual(result['summary']['any_GEX_cell_and_guide_pairs'], 5)
            self.assertEqual(result['summary']['barcodes_resolved'], 7)
            self.assertTrue(all(r['distinct_guide_positive_cells'] == 1 for r in result['libraries']))
            self.assertEqual(diagnostic.evaluate(reads, None, valid, index, libraries)['summary']['any_GEX_cell_pairs'], 0)
            # Plain table uses a .txt path, avoiding gzip format ambiguity.
            plain = root / 'conflict.txt'
            plain.write_text('TTTT CCCC\nTTTT AAAA\n')
            with self.assertRaisesRegex(ValueError, 'Conflicting'):
                diagnostic.load_translations(plain, {'TTTT'}, 4)

    def test_cli_uses_real_pairing_and_writes_no_results(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for timepoint, sample, bc in [('1d', 'AJ066A', 'AAAA'), ('4d', 'AJ065A', 'CCCC')]:
                outs = root / f'data/HT29_{timepoint}/outs'
                matrix = outs / 'filtered_feature_bc_matrix'
                matrix.mkdir(parents=True)
                (matrix / 'barcodes.tsv').write_text(bc + '-1\n')
                (outs / 'aggregation.csv').write_text(f'sample_id\n{sample}\n')
            manifest = root / 'manifest.tsv'
            manifest.write_text('timepoint\tgex_sample\tfeature_sample\tgex_provenance\n4d\tAJ065A\tAJ065FA\tAJ065A\n')
            reference = root / 'reference.csv'
            reference.write_text('id,name,feature_type,read,pattern,sequence\ng1,G-1,CRISPR Guide Capture,R2,AC(BC)TT,GGGG\n')
            table = root / 'translation.txt'
            table.write_text('TTTT CCCC\n')
            whitelist = root / 'TRU.txt'
            whitelist.write_text('AAAA\nCCCC\n')
            folder = root / 'fastqs/4d/AJ065FA'
            folder.mkdir(parents=True)
            for mate, seq in [(1, 'TTTTACGT'), (2, 'ACGGGGTT')]:
                with gzip.open(folder / f'AJ065FA_S5_L002_R{mate}_001.fastq.gz', 'wt') as handle:
                    handle.write(f'@r1/{mate}\n{seq}\n+\nIIIIIIII\n')
            command = [sys.executable, diagnostic.__file__, '--library', 'AJ065FA',
                       '--data-root', str(root / 'data'), '--fastq-root', str(root / 'fastqs'),
                       '--manifest', str(manifest), '--feature-ref', str(reference),
                       '--translation-table', str(table), '--gex-whitelist', str(whitelist), '--barcode-length', '4']
            result = subprocess.run(command + ['--json'], text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads(result.stdout)
            comparisons = report['lanes'][0]['comparisons']
            self.assertEqual(comparisons['column1_to_column2']['summary']['any_GEX_cell_and_guide_pairs'], 1)
            self.assertEqual(comparisons['column2_to_column1']['summary']['any_GEX_cell_and_guide_pairs'], 0)
            result = subprocess.run(command, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn('column1_to_column2', result.stdout)
            self.assertFalse((root / 'data/guide_assignment').exists())


if __name__ == '__main__':
    unittest.main()
