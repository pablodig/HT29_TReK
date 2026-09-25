"""Synthetic read tests for identity, extraction and cross-lane deduplication."""

import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import count_feature_barcodes as counts


class FeatureCountsTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.data = self.root / 'data'
        self.fastqs = self.root / 'fastqs' / '4d'
        self.fastqs.mkdir(parents=True)
        self.outs = self.data / 'HT29_4d/outs'
        matrix = self.outs / 'count/filtered_feature_bc_matrix'
        matrix.mkdir(parents=True)
        (matrix / 'barcodes.tsv').write_text('AAAA-2\nCCCC-2\nGGGG-1\n')
        (self.outs / 'aggregation.csv').write_text('sample_id,molecule_h5\nHT29_4d_AJ065H,h.h5\nAJ065G_salvaged_L002_L003_L004,g.h5\n')
        self.manifest = self.root / 'samples.tsv'
        self.manifest.write_text('timepoint\tgex_sample\tfeature_sample\tgex_provenance\n4d\tAJ065G\tAJ065FG\tAJ065G_salvaged_L002_L003_L004\n')
        self.reference = self.root / 'reference.csv'
        self.reference.write_text('id,name,feature_type,read,pattern,sequence\ng1,GENE-1,CRISPR Guide Capture,R2,AC(BC)TT,GGGG\ng2,CONTROL-1,CRISPR Guide Capture,R2,AC(BC)TT,CCCC\n')

    def lane(self, lane, reads):
        directory = self.fastqs / 'AJ065FG'
        directory.mkdir(exist_ok=True)
        # Index reads must never be parsed by the guide counter.
        (directory / f'AJ065FG_S1_L{lane:03}_I1_001.fastq.gz').write_text('not read by counter')
        for mate in (1, 2):
            path = directory / f'AJ065FG_S1_L{lane:03}_R{mate}_001.fastq.gz'
            with gzip.open(path, 'wt') as handle:
                for i, (r1, r2) in enumerate(reads):
                    seq = (r1, r2)[mate - 1]
                    handle.write(f'@read{i}/{mate}\n{seq}\n+\n' + 'I' * len(seq) + '\n')

    def run_counter(self, mode, *extra):
        return subprocess.run([sys.executable, counts.__file__, mode,
                               '--manifest', str(self.manifest), '--data-root', str(self.data),
                               '--fastq-root', str(self.fastqs.parent), '--feature-ref', str(self.reference),
                               '--library', 'AJ065FG', '--barcode-length', '4', '--umi-start', '4',
                               '--barcode-mode', 'identity',
                               *extra], text=True, capture_output=True)

    def test_inspection_without_umi_and_actual_gem_order(self):
        self.lane(1, [('AAAAACGT', 'ACGGGGTT')])
        result = self.run_counter('inspect')
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(report['matrix_gem_group'], '2')
        self.assertEqual(report['metrics']['known_guide_reads'], 1)
        self.assertFalse((self.data / 'guide_assignment').exists())

    def test_pool_lanes_preserve_weak_guides_and_zero_cells(self):
        # A abundant UMI and its one-base error merge; distant UMI stays distinct.
        reads = [('AAAAACGT', 'ACGGGGTT')] * 5
        reads += [('AAAAACGA', 'ACGGGGTT'), ('AAAATTTT', 'ACGGGGTT'),
                  ('AAAAGGGG', 'ACCCCCTT'), ('GGGGACGT', 'ACGGGGTT')]
        self.lane(2, reads)
        self.lane(3, [('AAAAACGT', 'ACGGGGTT')])
        self.lane(4, [('AAAAACGT', 'ACGGGGTT')])
        result = self.run_counter('count', '--umi-length', '4')
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.data / 'guide_assignment/feature_counts_v1/4d/AJ065FG'
        with gzip.open(output / 'matrix.mtx.gz', 'rt') as handle:
            lines = handle.read().splitlines()
        self.assertEqual(lines[1:], ['2 2 2', '1 1 2', '2 1 1'])
        with gzip.open(output / 'barcodes.tsv.gz', 'rt') as handle:
            self.assertEqual(handle.read(), 'AAAA-2\nCCCC-2\n')
        self.assertNotEqual(self.run_counter('count', '--umi-length', '4').returncode, 0)

    def test_missing_mate_rejected(self):
        self.lane(1, [('AAAAACGT', 'ACGGGGTT')])
        next(self.fastqs.rglob('*R2*')).unlink()
        self.assertNotEqual(self.run_counter('inspect').returncode, 0)

    def test_translation_before_dedup_and_no_identity_fallback(self):
        table = self.root / 'translation.txt'
        table.write_text('TTTT AAAA\nTTTC AAAA\nGGGA CCCC\n')
        self.lane(2, [('TTTTACGT', 'ACGGGGTT'), ('AAAAACGT', 'ACGGGGTT')])
        self.lane(3, [('TTTCACGT', 'ACGGGGTT')])
        result = self.run_counter('count', '--umi-length', '4', '--barcode-mode', 'nxt-to-tru',
                                  '--translation-table', str(table))
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(report['guide_umis'], 1)
        self.assertEqual(report['metrics']['gex_cell_and_guide_reads'], 2)
        self.assertEqual(len(report['translation_sha256']), 64)
        output = self.data / 'guide_assignment/feature_counts_v2_nxt_tru/4d/AJ065FG'
        with gzip.open(output / 'barcodes.tsv.gz', 'rt') as handle:
            self.assertEqual(handle.read(), 'AAAA-2\nCCCC-2\n')

    def test_translation_conflicts_and_invalid_rows(self):
        table = self.root / 'translation.txt'
        for content in ('TTTT AAAA\nTTTT CCCC\n', 'TTTT\n', 'NNNN AAAA\n'):
            table.write_text(content)
            with self.assertRaises(ValueError):
                counts.translated_cell_map(table, {'AAAA': 'AAAA-2', 'CCCC': 'CCCC-2'}, 4)

    def test_duplicate_basename_rejected(self):
        self.lane(1, [('AAAAACGT', 'ACGGGGTT')])
        duplicate = self.fastqs / 'duplicate'
        duplicate.mkdir()
        original = next(self.fastqs.rglob('*R1*'))
        (duplicate / original.name).write_bytes(original.read_bytes())
        result = self.run_counter('inspect')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Duplicate FASTQ', result.stderr)

    def test_truncated_record_rejected(self):
        self.lane(1, [('AAAAACGT', 'ACGGGGTT')])
        with gzip.open(next(self.fastqs.rglob('*R2*')), 'wt') as handle:
            handle.write('@read0/2\nACGGGGTT\n+\n')
        self.assertNotEqual(self.run_counter('count', '--umi-length', '4').returncode, 0)
        self.assertFalse((self.data / 'guide_assignment/feature_counts_v1/4d/AJ065FG').exists())

    def test_unverified_umi_and_unsalvaged_g_rejected(self):
        self.assertNotEqual(self.run_counter('count').returncode, 0)
        self.lane(1, [('AAAAACGT', 'ACGGGGTT')])
        (self.outs / 'aggregation.csv').write_text('sample_id\nHT29_4d_AJ065G\n')
        self.assertNotEqual(self.run_counter('inspect').returncode, 0)

    def test_mate_identifiers_rejected(self):
        self.lane(1, [('AAAAACGT', 'ACGGGGTT')])
        with gzip.open(next(self.fastqs.rglob('*R2*')), 'wt') as handle:
            handle.write('@different/2\nACGGGGTT\n+\nIIIIIIII\n')
        self.assertNotEqual(self.run_counter('inspect').returncode, 0)

    def test_archived_salvage_invocation_with_original_aggregate_name(self):
        self.lane(2, [('AAAAACGT', 'ACGGGGTT')])
        (self.outs / 'aggregation.csv').write_text('sample_id,molecule_h5\nHT29_4d_AJ065H,h.h5\nHT29_4d_AJ065G,/old/HT29_4d_AJ065G/outs/molecule_info.h5\n')
        invocation = self.root / '_invocation'
        definition = [{'library_type': 'Gene Expression', 'sample_names': ['AJ065G'],
                       'read_path': '/fastqs/AJ065G_salvaged_L002_L003_L004'}]
        invocation.write_text('call SC_RNA_COUNTER_CS(\n sample_id = "HT29_4d_AJ065G",\n sample_def = '
                              + json.dumps(definition) + ',\n)')
        result = self.run_counter('inspect', '--salvage-invocation', str(invocation))
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(report['matrix_gem_group'], '2')
        self.assertEqual(len(report['salvage_invocation']['sha256']), 64)
        original = invocation.read_text()
        for invalid in (original.replace('salvaged_L002_L003_L004', 'original'),
                        original.replace('sample_id = "HT29_4d_AJ065G"', 'sample_id = "HT29_4d_AJ065H"')):
            invocation.write_text(invalid)
            result = self.run_counter('inspect', '--salvage-invocation', str(invocation))
            self.assertNotEqual(result.returncode, 0)

    def test_mro_trailing_commas_preserve_quoted_paths(self):
        invocation = self.root / '_invocation'
        invocation.write_text('''@include "rna/sc_rna_counter_cs.mro"
call SC_RNA_COUNTER_CS(
    sample_id = "HT29_4d_AJ065G",
    sample_def = [
        {
            "fastq_id": null,
            "fastq_mode": "ILMN_BCL2FASTQ",
            "gem_group": null,
            "lanes": null,
            "library_type": "Gene Expression",
            "read_path": "/fastqs/,]/AJ065G_salvaged_L002_L003_L004",
            "sample_indices": ["any",],
            "sample_names": ["AJ065G"],
            "subsample_rate": null,
        },
    ],
    no_bam = true,
)
''')
        row = counts.read_manifest(self.manifest)[0]
        result = counts.read_salvage_invocation(invocation, row)
        self.assertEqual(result['sample_id'], 'HT29_4d_AJ065G')
        self.assertEqual(result['read_path'], '/fastqs/,]/AJ065G_salvaged_L002_L003_L004')
        import hashlib
        self.assertEqual(result['sha256'], hashlib.sha256(invocation.read_bytes()).hexdigest())
        # Invalid literals must still fail rather than being evaluated as code.
        invocation.write_text(invocation.read_text().replace('"fastq_id": null,', 'fastq_id: null,'))
        with self.assertRaises(json.JSONDecodeError):
            counts.read_salvage_invocation(invocation, row)


    def test_complete_user_inventory(self):
        indices = {'1d': [2, 5, 1, 7, 16, 3, 4, 6], '4d': [5, 7, 6, 2, 1, 4, 3, 8]}
        manifest = counts.read_manifest(counts.PROJECT_ROOT / 'preprocessing/config/feature_samples.tsv')
        self.assertEqual(len(manifest), 16)
        for row in manifest:
            sample = row['feature_sample']
            index = indices[row['timepoint']][ord(sample[-1]) - ord('A')]
            directory = self.fastqs.parent / row['timepoint'] / sample
            directory.mkdir(parents=True, exist_ok=True)
            for lane in (2, 3, 4):
                for read in ('I1', 'R1', 'R2'):
                    (directory / f'{sample}_S{index}_L{lane:03}_{read}_001.fastq.gz').touch()
            pairs = counts.fastq_pairs(self.fastqs.parent, row)
            self.assertEqual(len(pairs), 3)
            self.assertTrue(all(a.parent == directory and b.parent == directory for a, b in pairs))
        self.assertEqual(len(list(self.fastqs.parent.rglob('*.fastq.gz'))), 144)

    def test_slurm_wrapper_selects_manifest_library(self):
        # Use a real reference guide to exercise the wrapper without sbatch.
        reference, pattern = counts.read_reference(counts.PROJECT_ROOT / 'preprocessing/config/TREK_HT29_Feature_ref_xt.csv')
        guide = reference[0]
        r2 = guide['pattern'].replace('(BC)', guide['sequence'])
        self.lane(2, [('AAAAACGT', r2)])
        environment = {**os.environ, 'PROJECT_ROOT': str(counts.PROJECT_ROOT),
                       'DATA_ROOT': str(self.data), 'FEATURE_FASTQ_ROOT': str(self.fastqs.parent),
                       'FEATURE_MANIFEST': str(self.manifest), 'SLURM_ARRAY_TASK_ID': '0',
                       'BARCODE_LENGTH': '4', 'UMI_START': '4', 'UMI_LENGTH': '4',
                       'BARCODE_MODE': 'identity',
                       'FEATURE_OUTPUT_ROOT': str(self.root / 'wrapper-output'),
                       'PYTHON': sys.executable}
        result = subprocess.run(['bash', str(counts.PROJECT_ROOT / 'preprocessing/scripts/run_feature_counts.slurm')],
                                env=environment, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(report['feature_sample'], 'AJ065FG')
        self.assertEqual(report['guide_umis'], 1)


if __name__ == '__main__':
    unittest.main()
