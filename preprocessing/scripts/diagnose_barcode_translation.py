#!/usr/bin/env python3
"""Compare raw and translated feature barcodes without changing any assignments."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

from count_feature_barcodes import DATA_ROOT, FEATURE_ROOT, PROJECT_ROOT, fastq_pairs, paired_reads, read_manifest, read_reference
from diagnose_feature_barcodes import load_cells


BARCODES = Path('/apps/ohpc/pub/apps/cellranger/9.0.0/lib/python/cellranger/barcodes')


def open_text(path):
    return gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()


def fingerprint(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def load_translations(path, observed, length):
    """Stream the full table, retaining only mappings needed for sampled reads."""
    maps = {'column1_to_column2': {}, 'column2_to_column1': {}}
    rows = 0
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith('#'):
                continue
            columns = line.split()
            if len(columns) != 2 or any(len(s) != length or set(s) - set('ACGT') for s in columns):
                raise ValueError(f'Expected two {length}-base columns at {path}:{number}')
            rows += 1
            for mode, source, target in [('column1_to_column2', *columns),
                                         ('column2_to_column1', *columns[::-1])]:
                if source in observed:
                    previous = maps[mode].get(source)
                    if previous is not None and previous != target:
                        raise ValueError(f'Conflicting translation for {source} in {mode}')
                    maps[mode][source] = target
    if not rows:
        raise ValueError('Empty translation table')
    return maps, rows


def whitelist_members(path, candidates, length):
    matches = set()
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):
                continue
            barcode = line.strip()
            if len(barcode) != length or set(barcode) - set('ACGT'):
                raise ValueError(f'Expected single-column barcode whitelist: {path}')
            if barcode in candidates:
                matches.add(barcode)
    return matches


def collect_lane(r1, r2, args, pattern, guides):
    # Count repeated observed barcodes, retaining their joint guide evidence.
    reads = Counter()
    for left, right in paired_reads(r1, r2, args.reads_per_pair):
        matches = list(pattern.finditer(right))
        known = len(matches) == 1 and matches[0][1] in guides
        reads[left[:args.barcode_length], known] += 1
    if not reads:
        raise ValueError(f'No read pairs in {r1}')
    return reads


def evaluate(reads, mapping, valid, index, libraries):
    summary = Counter()
    by_library = {key: Counter() for key in libraries}
    distinct = {key: set() for key in libraries}
    joint_distinct = {key: set() for key in libraries}
    for (raw, known), count in reads.items():
        target = raw if mapping is None else mapping.get(raw)
        summary['read_pairs'] += count
        summary['known_guide_pairs'] += count * known
        summary['barcodes_resolved'] += count * (target is not None)
        summary['TRU_whitelist_pairs'] += count * (target in valid)
        summary['TRU_whitelist_and_guide_pairs'] += count * (target in valid and known)
        memberships = index.get(target, ())
        summary['any_GEX_cell_pairs'] += count * bool(memberships)
        summary['any_GEX_cell_and_guide_pairs'] += count * bool(memberships) * known
        for library in memberships:
            by_library[library]['cell_pairs'] += count
            by_library[library]['cell_and_guide_pairs'] += count * known
            distinct[library].add(target)
            if known:
                joint_distinct[library].add(target)
    return {'summary': dict(summary), 'libraries': [
        {'library': key, **metadata, 'cell_pairs': by_library[key]['cell_pairs'],
         'cell_and_guide_pairs': by_library[key]['cell_and_guide_pairs'],
         'distinct_cells': len(distinct[key]), 'distinct_guide_positive_cells': len(joint_distinct[key])}
        for key, metadata in libraries.items()]}


def print_summary(report):
    print(f"Library: {report['pairing']['feature_sample']}; expected GEX: {report['pairing']['gex_sample']}")
    print(f"Translation table: {report['translation_table']} ({report['table_rows']} rows)")
    print(f"TRU whitelist: {report['gex_whitelist']}")
    print('R1 offset 0; exact matches only. Both column directions are tested, not assumed.')
    for lane in report['lanes']:
        print(f"\n{Path(lane['r1']).name}")
        for mode, result in lane['comparisons'].items():
            s = result['summary']
            print(f"  {mode}: pairs={s['read_pairs']}, guide_pairs={s['known_guide_pairs']}, "
                  f"resolved={s['barcodes_resolved']}, TRU={s['TRU_whitelist_pairs']}, "
                  f"TRU+guide={s['TRU_whitelist_and_guide_pairs']}, "
                  f"any_GEX={s['any_GEX_cell_pairs']}, any_GEX+guide={s['any_GEX_cell_and_guide_pairs']}")
            ranked = sorted(result['libraries'], key=lambda r: (r['cell_and_guide_pairs'], r['cell_pairs']), reverse=True)
            selected = ranked[:3] + [r for r in ranked[3:] if report['pairing']['gex_sample'] in r['sample']]
            print('    sample cell_pairs cell+guide_pairs distinct_cells distinct_guide_positive_cells')
            for r in selected:
                print(f"    {r['sample']} {r['cell_pairs']} {r['cell_and_guide_pairs']} "
                      f"{r['distinct_cells']} {r['distinct_guide_positive_cells']}")
    print('\nRead-only diagnostic. Counts, assignments, UMI length and pairing remain unchanged.')
    print('Library matches are nonexclusive; shared barcodes are not proof of contamination.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', required=True)
    parser.add_argument('--data-root', type=Path, default=DATA_ROOT)
    parser.add_argument('--fastq-root', type=Path, default=FEATURE_ROOT)
    parser.add_argument('--manifest', type=Path, default=PROJECT_ROOT / 'preprocessing/config/feature_samples.tsv')
    parser.add_argument('--feature-ref', type=Path, default=PROJECT_ROOT / 'preprocessing/config/TREK_HT29_Feature_ref_xt.csv')
    parser.add_argument('--translation-table', type=Path, default=BARCODES / 'translation/3M-february-2018_NXT.txt.gz')
    parser.add_argument('--gex-whitelist', type=Path, default=BARCODES / '3M-february-2018_TRU.txt.gz')
    parser.add_argument('--barcode-length', type=int, default=16)
    parser.add_argument('--reads-per-pair', type=int, default=10000)
    parser.add_argument('--json', action='store_true')
    args = parser.parse_args()
    if min(args.barcode_length, args.reads_per_pair) < 1:
        parser.error('Barcode length and read limit must be positive')
    rows = [r for r in read_manifest(args.manifest) if r['feature_sample'] == args.library]
    if len(rows) != 1:
        parser.error('Library must identify exactly one manifest row')
    index, libraries = load_cells(args.data_root, args.barcode_length)
    reference, pattern = read_reference(args.feature_ref)
    guides = {r['sequence'] for r in reference}
    pairs = fastq_pairs(args.fastq_root, rows[0])
    lanes = [collect_lane(r1, r2, args, pattern, guides) for r1, r2 in pairs]
    observed = {barcode for lane in lanes for barcode, known in lane}
    translations, table_rows = load_translations(args.translation_table, observed, args.barcode_length)
    candidates = observed | {v for mapping in translations.values() for v in mapping.values()}
    valid = whitelist_members(args.gex_whitelist, candidates, args.barcode_length)
    report = {'diagnostic_only': True, 'pairing': rows[0], 'table_rows': table_rows,
              'translation_table': str(args.translation_table), 'gex_whitelist': str(args.gex_whitelist),
              'parameters': {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
              'hashes': {label: fingerprint(path) for label, path in
                         [('translation_table', args.translation_table), ('gex_whitelist', args.gex_whitelist),
                          ('feature_ref', args.feature_ref), ('script', Path(__file__))]},
              'sampling': 'First read pairs of each lane/chunk; not random sampling or full integrity check.',
              'lanes': []}
    for (r1, r2), reads in zip(pairs, lanes):
        comparisons = {mode: evaluate(reads, mapping, valid, index, libraries)
                       for mode, mapping in {'untranslated': None, **translations}.items()}
        report['lanes'].append({'r1': str(r1), 'r2': str(r2), 'comparisons': comparisons})
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print_summary(report)


if __name__ == '__main__':
    main()
