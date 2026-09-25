#!/usr/bin/env python3
"""Read-only diagnosis of feature read layout and GEX barcode correspondence."""

import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path

from count_feature_barcodes import (
    DATA_ROOT, FEATURE_ROOT, PROJECT_ROOT, fastq_pairs, paired_reads,
    read_manifest, read_reference,
)
from map_legacy_bc_assignments import read_aggregation_csv, resolve_matrix_dir


def reverse_complement(sequence):
    return sequence.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def load_cells(root, length):
    """Index both timepoints; shared barcode sequences retain all memberships."""
    index = defaultdict(set)
    libraries = {}
    for timepoint in ('1d', '4d'):
        outs = root / f'HT29_{timepoint}' / 'outs'
        groups = read_aggregation_csv(outs / 'aggregation.csv')
        for gem, sample in groups.items():
            libraries[f'{timepoint}:{gem}'] = {'timepoint': timepoint, 'gem_group': gem,
                                             'sample': sample, 'cells': 0}
        matrix = resolve_matrix_dir(outs)
        path = matrix / 'barcodes.tsv.gz'
        opener = gzip.open
        if not path.exists():
            path, opener = matrix / 'barcodes.tsv', open
        with opener(path, 'rt') as handle:
            for line in handle:
                barcode, gem = line.strip().rsplit('-', 1)
                if len(barcode) != length or gem not in groups:
                    raise ValueError(f'Unexpected barcode in {path}: {line.strip()}')
                key = f'{timepoint}:{gem}'
                index[barcode].add(key)
                libraries[key]['cells'] += 1
    return dict(index), libraries


def one_change_candidates(sequence, index):
    """Diagnostic candidates only, not a probabilistic barcode corrector."""
    if set(sequence) - set('ACGTN') or sequence.count('N') > 1:
        return set()
    positions = [sequence.index('N')] if 'N' in sequence else range(len(sequence))
    return {variant for pos in positions for base in 'ACGT'
            if base != sequence[pos]
            and (variant := sequence[:pos] + base + sequence[pos + 1:]) in index}


def baseline_rescue(barcode, index, libraries, counters):
    exact = index.get(barcode, set())
    candidates = defaultdict(set)
    for variant in one_change_candidates(barcode, index):
        for library in index[variant]:
            candidates[library].add(variant)
    for library in libraries:
        if library in exact:
            status = 'exact'
        elif len(candidates[library]) == 1:
            status = 'unique_one_N_candidate' if 'N' in barcode else 'unique_one_substitution_candidate'
        elif len(candidates[library]) > 1:
            status = 'ambiguous_candidates'
        else:
            status = 'unmatched'
        counters[library][status] += 1


def summarize_lane(r1_path, r2_path, index, libraries, pattern, guides, args):
    metrics = Counter()
    profiles = {read: [Counter() for _ in range(args.profile_bases)] for read in ('R1', 'R2')}
    hits, joint = Counter(), Counter()
    distinct = defaultdict(set)
    joint_distinct = defaultdict(set)
    examples = []
    rescue = defaultdict(Counter)
    lengths = {read: Counter() for read in profiles}
    for r1, r2 in paired_reads(r1_path, r2_path, args.reads_per_pair):
        metrics['read_pairs'] += 1
        matches = list(pattern.finditer(r2))
        known = len(matches) == 1 and matches[0][1] in guides
        if known and len(examples) < args.examples:
            examples.append({'guide_sequence': matches[0][1], 'r1': r1, 'r2': r2})
        barcode = r1[:args.barcode_length]
        metrics['baseline_barcode_contains_N'] += 'N' in barcode
        metrics['baseline_barcode_starts_N'] += barcode.startswith('N')
        if len(barcode) == args.barcode_length:
            baseline_rescue(barcode, index, libraries, rescue)
        else:
            metrics['baseline_barcode_too_short'] += 1
        for read, sequence in (('R1', r1), ('R2', r2)):
            lengths[read][len(sequence)] += 1
            for position, base in enumerate(sequence[:args.profile_bases]):
                profiles[read][position][base] += 1
            # Coordinates always refer to the original read window, even for RC.
            for offset in range(min(args.max_offset + 1, len(sequence) - args.barcode_length + 1)):
                window = sequence[offset:offset + args.barcode_length]
                for orientation, candidate in (('forward', window), ('reverse_complement', reverse_complement(window))):
                    for library in index.get(candidate, ()):
                        key = (read, orientation, offset, library)
                        hits[key] += 1
                        joint[key] += known
                        distinct[key].add(candidate)
                        if known:
                            joint_distinct[key].add(candidate)
            for orientation, oriented in (('forward', sequence), ('reverse_complement', reverse_complement(sequence))):
                found = list(pattern.finditer(oriented))
                metrics[f'pattern_{read}_{orientation}'] += bool(found)
                metrics[f'known_guide_{read}_{orientation}'] += len(found) == 1 and found[0][1] in guides
    rankings = []
    for (read, orientation, offset, library), value in hits.most_common():
        key = (read, orientation, offset, library)
        rankings.append({'read': read, 'orientation': orientation, 'offset_0based': offset,
                         'library': library, 'sample': libraries[library]['sample'],
                         'matched_reads': value, 'pct_all_pairs': round(100 * value / metrics['read_pairs'], 3),
                         'distinct_cell_barcodes': len(distinct[key]),
                         'distinct_cells_with_known_guide': len(joint_distinct[key]),
                         'also_known_guide_R2_forward': joint[key]})
    guide_rankings = sorted((r for r in rankings if r['also_known_guide_R2_forward']),
                           key=lambda r: (r['also_known_guide_R2_forward'], r['distinct_cells_with_known_guide']),
                           reverse=True)
    baseline = []
    for library, details in libraries.items():
        baseline.append({'library': library, **details, **rescue[library],
                         'also_known_guide_R2_forward': joint['R1', 'forward', 0, library]})
    return {'r1': str(r1_path), 'r2': str(r2_path), 'metrics': dict(metrics),
            'read_lengths': lengths, 'top_exact_layouts': rankings[:args.top],
            'top_guide_positive_layouts': guide_rankings[:args.top],
            'guide_positive_examples': examples,
            'baseline_R1_offset0_by_library': baseline,
            'base_counts_by_cycle_1based': {read: [{'cycle': i + 1, **c} for i, c in enumerate(values)]
                                           for read, values in profiles.items()}}


def print_summary(report):
    print(f"Library: {report['expected_pairing']['feature_sample']}; expected GEX: {report['expected_pairing']['gex_sample']}")
    print(f"Dataset: {report['parameters']['data_root']}")
    print('Diagnostic only. Offsets are zero-based; library matches are nonexclusive.')
    for lane in report['lanes']:
        metrics = lane['metrics']
        total = metrics.get('read_pairs', 0)
        print(f"\n{Path(lane['r1']).name}: {total} sampled pairs")
        for key in ('known_guide_R2_forward', 'baseline_barcode_starts_N', 'baseline_barcode_contains_N'):
            value = metrics.get(key, 0)
            print(f'  {key}: {value} ({100 * value / total if total else 0:.2f}%)')
        for read, cycles in lane['base_counts_by_cycle_1based'].items():
            worst = sorted(cycles, key=lambda c: c.get('N', 0), reverse=True)[:5]
            print(f"  {read} highest-N cycles (1-based, N count): " +
                  ', '.join(f"{c['cycle']}:{c.get('N', 0)}" for c in worst))
        print('  Top exact layouts: read orientation offset sample reads distinct_cells joint_guide_reads')
        for row in lane['top_exact_layouts'][:5]:
            print(f"    {row['read']} {row['orientation']} {row['offset_0based']} {row['sample']} "
                  f"{row['matched_reads']} {row['distinct_cell_barcodes']} {row['also_known_guide_R2_forward']}")
        baseline = sorted(lane['baseline_R1_offset0_by_library'],
                          # Exact and candidate matches remain diagnostic, not assignments.
                          key=lambda r: r.get('exact', 0) + r.get('unique_one_N_candidate', 0) + r.get('unique_one_substitution_candidate', 0),
                          reverse=True)
        selected = baseline[:5]
        selected += [r for r in baseline[5:] if report['expected_pairing']['gex_sample'] in r['sample']]
        print('  Baseline R1 offset 0: sample exact unique_N unique_substitution ambiguous unmatched joint_guide_reads')
        for row in selected:
            values = [row.get(k, 0) for k in ('exact', 'unique_one_N_candidate', 'unique_one_substitution_candidate',
                                            'ambiguous_candidates', 'unmatched', 'also_known_guide_R2_forward')]
            print(f"    {row['sample']} " + ' '.join(map(str, values)))
        print('  Top GUIDE-POSITIVE layouts: read orientation offset sample joint_reads distinct_joint_cells')
        for row in lane['top_guide_positive_layouts'][:5]:
            print(f"    {row['read']} {row['orientation']} {row['offset_0based']} {row['sample']} "
                  f"{row['also_known_guide_R2_forward']} {row['distinct_cells_with_known_guide']}")
        for example in lane['guide_positive_examples']:
            print(f"  Guide-positive pair ({example['guide_sequence']}):\n    R1 {example['r1']}\n    R2 {example['r2']}")
    print('\nCandidate recovery is not applied correction. No UMI length or chemistry is inferred.')
    print('Use --json for every library, full cycle profiles and provenance.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', required=True)
    parser.add_argument('--data-root', type=Path, default=DATA_ROOT)
    parser.add_argument('--fastq-root', type=Path, default=FEATURE_ROOT)
    parser.add_argument('--manifest', type=Path, default=PROJECT_ROOT / 'preprocessing/config/feature_samples.tsv')
    parser.add_argument('--feature-ref', type=Path, default=PROJECT_ROOT / 'preprocessing/config/TREK_HT29_Feature_ref_xt.csv')
    parser.add_argument('--reads-per-pair', type=int, default=10000)
    parser.add_argument('--barcode-length', type=int, default=16)
    parser.add_argument('--max-offset', type=int, default=40)
    parser.add_argument('--profile-bases', type=int, default=60)
    parser.add_argument('--top', type=int, default=20)
    parser.add_argument('--examples', type=int, default=2, help='Guide-positive paired sequences per lane/chunk; 0 disables')
    parser.add_argument('--json', action='store_true', help='Print the full machine-readable report instead of a compact summary')
    args = parser.parse_args()
    if min(args.reads_per_pair, args.barcode_length, args.profile_bases, args.top) < 1 or args.max_offset < 0 or args.examples < 0:
        parser.error('Invalid sample size or coordinate limits')
    rows = [r for r in read_manifest(args.manifest) if r['feature_sample'] == args.library]
    if len(rows) != 1:
        parser.error('Library must identify one manifest row')
    index, libraries = load_cells(args.data_root, args.barcode_length)
    reference, pattern = read_reference(args.feature_ref)
    guides = {r['sequence'] for r in reference}
    report = {'diagnostic_only': True, 'parameters': {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
              'expected_pairing': rows[0], 'libraries': libraries,
              'feature_ref_sha256': hashlib.sha256(args.feature_ref.read_bytes()).hexdigest(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'interpretation': ['Head sample of each lane/chunk, not random sampling or full-file QC.',
                                 'Library overlaps are nonexclusive because barcode sequences can recur across libraries.',
                                 'One-change candidates are diagnostic only; no corrections or assignments are applied.',
                                 'GEX cell lists exclude noncell droplets; unmatched reads are not necessarily sequencing errors.',
                                 'Layout scan and top-hit ranking do not establish chemistry or UMI length.'],
              'lanes': []}
    for r1, r2 in fastq_pairs(args.fastq_root, rows[0]):
        report['lanes'].append(summarize_lane(r1, r2, index, libraries, pattern, guides, args))
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print_summary(report)


if __name__ == '__main__':
    main()
