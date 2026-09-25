"""Test layout diagnosis without server data or UMI-tools."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
import gzip
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import diagnose_feature_barcodes as diagnostic


class DiagnosticTests(unittest.TestCase):
    def test_candidates_are_unique_ambiguous_or_unmatched(self):
        index = {'CCCC': {'4d:1'}, 'CCCA': {'4d:1'}, 'AAAA': {'1d:1'}}
        self.assertEqual(diagnostic.one_change_candidates('NCCC', index), {'CCCC'})
        self.assertEqual(diagnostic.one_change_candidates('CCCN', index), {'CCCC', 'CCCA'})
        self.assertEqual(diagnostic.one_change_candidates('NNCC', index), set())
        counters = defaultdict(Counter)
        for barcode in ('CCCC', 'NCCC', 'CCCN', 'NNCC', 'ACCC'):
            diagnostic.baseline_rescue(barcode, index, ['4d:1'], counters)
        self.assertEqual(dict(counters['4d:1']), {'exact': 1, 'unique_one_N_candidate': 1,
                         'ambiguous_candidates': 1, 'unmatched': 1, 'unique_one_substitution_candidate': 1})

    def test_cli_detects_shift_reverse_complement_and_joint_reads(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for timepoint, sample, barcodes in [('1d', 'AJ066A', 'AAAA-1\n'),
                                              ('4d', 'AJ065A', 'CCCC-1\nAAAA-1\n')]:
                outs = root / f'data/HT29_{timepoint}/outs'
                matrix = outs / 'count/filtered_feature_bc_matrix'
                matrix.mkdir(parents=True)
                (matrix / 'barcodes.tsv').write_text(barcodes)
                (outs / 'aggregation.csv').write_text(f'sample_id\n{sample}\n')
            reference = root / 'reference.csv'
            reference.write_text('id,name,feature_type,read,pattern,sequence\ng1,G-1,CRISPR Guide Capture,R2,AC(BC)TT,GGGG\n')
            manifest = root / 'manifest.tsv'
            manifest.write_text('timepoint\tgex_sample\tfeature_sample\tgex_provenance\n4d\tAJ065A\tAJ065FA\tAJ065A\n')
            folder = root / 'fastqs/4d/AJ065FA'
            folder.mkdir(parents=True)
            for mate, sequences in [(1, ['NNCCCCAA', 'NNGGGGAA', 'AAAAACGT']),
                                    (2, ['ACGGGGTT', 'ACGGGGTT', 'ACGGGGTT'])]:
                with gzip.open(folder / f'AJ065FA_S5_L002_R{mate}_001.fastq.gz', 'wt') as handle:
                    for i, sequence in enumerate(sequences):
                        handle.write(f'@read{i}/{mate}\n{sequence}\n+\n' + 'I' * len(sequence) + '\n')
            result = subprocess.run([sys.executable, diagnostic.__file__, '--library', 'AJ065FA',
                                     '--data-root', str(root / 'data'), '--fastq-root', str(root / 'fastqs'),
                                     '--manifest', str(manifest), '--feature-ref', str(reference),
                                     '--barcode-length', '4', '--max-offset', '4', '--json'],
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads(result.stdout)
            lane = report['lanes'][0]
            self.assertEqual(lane['metrics']['read_pairs'], 3)
            self.assertEqual(lane['metrics']['known_guide_R2_forward'], 3)
            self.assertEqual(len(lane['guide_positive_examples']), 2)
            self.assertTrue(lane['top_guide_positive_layouts'])
            self.assertTrue(all(r['also_known_guide_R2_forward'] > 0 for r in lane['top_guide_positive_layouts']))
            self.assertEqual(lane['metrics']['baseline_barcode_starts_N'], 2)
            self.assertEqual(lane['base_counts_by_cycle_1based']['R1'][0]['N'], 2)
            layouts = {(r['read'], r['orientation'], r['offset_0based'], r['library']): r
                       for r in lane['top_exact_layouts']}
            for orientation in ('forward', 'reverse_complement'):
                match = layouts['R1', orientation, 2, '4d:1']
                self.assertEqual(match['matched_reads'], 1)
                self.assertEqual(match['also_known_guide_R2_forward'], 1)
                self.assertEqual(match['distinct_cells_with_known_guide'], 1)
            # Shared sequences count in both libraries, without forced assignment.
            self.assertEqual({r['exact'] for r in lane['baseline_R1_offset0_by_library']}, {1})
            self.assertFalse((root / 'data/guide_assignment').exists())
            summary = io.StringIO()
            with redirect_stdout(summary):
                diagnostic.print_summary(report)
            self.assertIn('AJ065FA', summary.getvalue())
            self.assertIn('joint_guide_reads', summary.getvalue())


if __name__ == '__main__':
    unittest.main()
