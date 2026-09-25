#!/usr/bin/env python3
"""Inspect or count guide FASTQs against cells in an existing GEX aggregate.

Exact-match extraction with optional NXT-to-TRU translation, not mismatch correction. UMI-tools
provides directional UMI deduplication within each library, cell and guide.
"""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
from importlib.metadata import version
from itertools import groupby, zip_longest
import json
from pathlib import Path
import re
import sqlite3
from statistics import median
import sys
import tempfile

from map_legacy_bc_assignments import read_aggregation_csv, resolve_matrix_dir


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = Path('/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged')
FEATURE_ROOT = Path('/groups/ac2248_gp/pd2853/data/HT29_TReK_features_fastq')
TRANSLATION_TABLE = Path('/apps/ohpc/pub/apps/cellranger/9.0.0/lib/python/cellranger/barcodes/translation/3M-february-2018_NXT.txt.gz')


def translated_cell_map(path, cells, length):
    """Retain only NXT barcodes whose column-2 TRU identity is a paired GEX cell."""
    mapping = {}
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.split()
            if len(fields) != 2 or any(len(s) != length or set(s) - set('ACGT') for s in fields):
                raise ValueError(f'Invalid translation row {line_number} in {path}')
            source, target = fields
            if target in cells:
                if source in mapping and mapping[source] != cells[target]:
                    raise ValueError(f'Conflicting translation for {source}')
                mapping[source] = cells[target]
    if not mapping:
        raise ValueError('Translation table has no targets in the paired GEX cells')
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return mapping, digest.hexdigest()


def read_manifest(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    keys = [(r['timepoint'], r['feature_sample']) for r in rows]
    if not rows or len(keys) != len(set(keys)):
        raise ValueError('Empty or duplicate feature manifest entries')
    return rows


def fastq_pairs(root, row):
    """Match complete sample tokens, so AJ065F cannot accidentally select FA."""
    pattern = re.compile(rf"^{re.escape(row['feature_sample'])}(?:_S\d+)?_L\d{{3}}_R([12])_\d+\.(?:fastq|fq)\.gz$")
    reads = {}
    for path in sorted((root / row['timepoint']).rglob('*.gz')):
        match = pattern.fullmatch(path.name)
        if match:
            key = re.sub(r'_R[12]_', '_R?_', path.name)
            mate = int(match[1])
            if (key, mate) in reads:
                raise ValueError(f'Duplicate FASTQ basename: {path.name}')
            reads[key, mate] = path
    keys = sorted({key for key, mate in reads})
    if not keys or any((key, mate) not in reads for key in keys for mate in (1, 2)):
        raise ValueError(f"Missing or unpaired FASTQs for {row['feature_sample']}")
    return [(reads[key, 1], reads[key, 2]) for key in keys]


def read_fastq(path):
    """Validate four-line FASTQs; gzip also verifies integrity on full reads."""
    with gzip.open(path, 'rt') as handle:
        while header := handle.readline():
            sequence, plus, quality = (handle.readline().rstrip('\r\n') for _ in range(3))
            if not header.startswith('@') or not plus.startswith('+') or len(sequence) != len(quality) or not sequence:
                raise ValueError(f'Malformed FASTQ record in {path}: {header.strip()}')
            read_id = re.sub(r'/[12]$', '', header.split()[0][1:])
            yield read_id, sequence.upper()


def paired_reads(r1, r2, limit=0):
    for index, pair in enumerate(zip_longest(read_fastq(r1), read_fastq(r2))):
        if limit and index >= limit:
            break
        left, right = pair
        if left is None or right is None or left[0] != right[0]:
            raise ValueError(f'FASTQ mates out of sync: {r1}, {r2}, record {index + 1}')
        yield left[1], right[1]


def read_reference(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle))
    patterns = {r['pattern'] for r in rows}
    lengths = {len(r['sequence']) for r in rows}
    if len(patterns) != 1 or len(lengths) != 1 or any(r['read'] != 'R2' or r['feature_type'] != 'CRISPR Guide Capture' for r in rows):
        raise ValueError('Expected one R2 CRISPR pattern and uniform guide lengths')
    pattern = patterns.pop()
    if pattern.count('(BC)') != 1:
        raise ValueError('Expected one (BC) in guide pattern')
    prefix, suffix = pattern.split('(BC)')
    if set(prefix + suffix) - set('ACGT'):
        raise ValueError('This extractor requires literal ACGT flanks')
    for field in ('id', 'name', 'sequence'):
        if len({r[field] for r in rows}) != len(rows):
            raise ValueError(f'Duplicate {field} in reference; ambiguous guide mapping')
    regex = re.compile(re.escape(prefix) + f"([ACGT]{{{lengths.pop()}}})" + re.escape(suffix))
    return rows, regex


def read_salvage_invocation(path, row):
    """Read MRO literal fields with trailing commas, never execute the invocation."""
    contents = path.read_bytes()
    text = contents.decode()
    # MRO permits trailing commas in arrays/objects. Protect quoted strings so
    # comma/bracket characters inside paths or escaped strings remain unchanged.
    text = re.sub(r'("(?:\\.|[^"\\])*")|,\s*(?=[}\]])',
                  lambda match: match[1] if match[1] is not None else '', text)
    fields = {}
    for field in ('sample_id', 'sample_def'):
        match = re.search(rf'^\s*{field}\s*=\s*', text, re.MULTILINE)
        if not match:
            raise ValueError(f'Missing {field} in {path}')
        fields[field] = json.JSONDecoder().raw_decode(text[match.end():])[0]
    definitions = fields['sample_def']
    if not isinstance(definitions, list) or len(definitions) != 1:
        raise ValueError('Expected one salvaged GEX library in invocation')
    definition = definitions[0]
    if (definition.get('library_type') != 'Gene Expression'
            or definition.get('sample_names') != [row['gex_sample']]
            or Path(definition.get('read_path', '')).name != row['gex_provenance']
            or row['gex_provenance'] != 'AJ065G_salvaged_L002_L003_L004'):
        raise ValueError('Invocation does not identify the expected salvaged AJ065G FASTQs')
    return {'path': str(path.resolve()), 'sha256': hashlib.sha256(contents).hexdigest(),
            'sample_id': fields['sample_id'], 'read_path': definition['read_path']}


def cell_map(data_root, row, barcode_length, salvage_evidence=None):
    """Use the actual aggregate order, including salvaged G, never legacy order."""
    outs = data_root / f"HT29_{row['timepoint']}" / 'outs'
    groups = read_aggregation_csv(outs / 'aggregation.csv')
    token = re.compile(rf"(?:^|_){re.escape(row['gex_sample'])}(?:_|$)")
    matches = [(gem, sample) for gem, sample in groups.items() if token.search(sample)]
    if len(matches) != 1:
        raise ValueError(f"Expected one aggregate entry for {row['gex_sample']}; found {matches}")
    gem, sample = matches[0]
    if row['gex_sample'] == 'AJ065G':
        with (outs / 'aggregation.csv').open() as handle:
            entries = list(csv.DictReader(handle))
        entry = next(r for r in entries if r.get('sample_id', r.get('library_id')) == sample)
        if salvage_evidence is not None and salvage_evidence['sample_id'] != sample:
            raise ValueError('Salvage invocation sample_id differs from the aggregate entry')
        if not any('salvaged' in value for value in entry.values() if value) and salvage_evidence is None:
            raise ValueError('AJ065G provenance requires a salvaged aggregate path or --salvage-invocation')
    matrix = resolve_matrix_dir(outs)
    barcodes = matrix / 'barcodes.tsv.gz'
    opener = gzip.open
    if not barcodes.exists():
        barcodes, opener = matrix / 'barcodes.tsv', open
    with opener(barcodes, 'rt') as handle:
        selected = [line.strip() for line in handle if line.strip().rsplit('-', 1)[-1] == gem]
    mapping = {bc.rsplit('-', 1)[0]: bc for bc in selected}
    if not mapping or len(mapping) != len(selected) or any(len(bc) != barcode_length for bc in mapping):
        raise ValueError(f'Invalid or absent cell barcodes for {sample}')
    return mapping, sample, gem


def extract(r1, r2, mapping, guides, pattern, args, metrics):
    metrics['read_pairs'] += 1
    metrics[f'r1_length_{len(r1)}'] += 1
    metrics[f'r2_length_{len(r2)}'] += 1
    matches = list(pattern.finditer(r2))
    metrics['r2_pattern_reads'] += bool(matches)
    if len(matches) == 1:
        metrics[f'r2_pattern_offset_{matches[0].start()}'] += 1
    guide = matches[0][1] if len(matches) == 1 else None
    metrics['known_guide_reads'] += guide in guides
    barcode = r1[args.barcode_start:args.barcode_start + args.barcode_length]
    metrics['gex_cell_barcode_reads'] += barcode in mapping
    metrics['gex_cell_and_guide_reads'] += barcode in mapping and guide in guides
    if guide not in guides or barcode not in mapping:
        return None
    if args.umi_length is None:
        return None
    umi = r1[args.umi_start:args.umi_start + args.umi_length]
    if len(umi) != args.umi_length or set(umi) - set('ACGT'):
        metrics['invalid_umi_reads'] += 1
        return None
    metrics['usable_reads'] += 1
    # Deduplicate canonical cell identities, including aliases across lanes.
    return mapping[barcode].rsplit('-', 1)[0], guides[guide], umi


def collect(db, pairs, mapping, guides, pattern, args, metrics):
    insert = ('INSERT INTO molecules VALUES (?, ?, ?, 1) ON CONFLICT(cell, guide, umi) '
              'DO UPDATE SET reads=reads+1')
    batch = []
    for r1, r2 in pairs:
        for left, right in paired_reads(r1, r2, args.inspect_reads if args.mode == 'inspect' else 0):
            result = extract(left, right, mapping, guides, pattern, args, metrics)
            if result and db is not None:
                batch.append(result)
            if len(batch) >= 10000:
                db.executemany(insert, batch)
                db.commit()
                batch.clear()
    if batch:
        db.executemany(insert, batch)
        db.commit()


def write_counts(db, output, mapping, reference, method):
    from umi_tools import UMIClusterer
    clusterer = UMIClusterer(cluster_method=method)
    cells = sorted(mapping)
    cell_index = {cell: index + 1 for index, cell in enumerate(cells)}
    coordinates = []
    cursor = db.execute('SELECT cell, guide, umi, reads FROM molecules ORDER BY cell, guide, umi')
    # Pool lanes before deduplication; each query group is one cell-guide pair.
    for (cell, guide), records in groupby(cursor, key=lambda r: (r[0], r[1])):
        umis = {r[2].encode(): r[3] for r in records}
        count = len(clusterer(umis, threshold=1))
        coordinates.append((guide + 1, cell_index[cell], count))
    if not coordinates:
        raise ValueError('No usable guide molecules; inspect read structure and barcode matching')
    with gzip.open(output / 'matrix.mtx.gz', 'wt') as handle:
        handle.write('%%MatrixMarket matrix coordinate integer general\n')
        handle.write(f'{len(reference)} {len(cells)} {len(coordinates)}\n')
        for guide, cell, count in coordinates:
            handle.write(f'{guide} {cell} {count}\n')
    with gzip.open(output / 'features.tsv.gz', 'wt') as handle:
        csv.writer(handle, delimiter='\t').writerows((r['id'], r['name'], r['feature_type']) for r in reference)
    with gzip.open(output / 'barcodes.tsv.gz', 'wt') as handle:
        handle.writelines(mapping[cell] + '\n' for cell in cells)
    depths = Counter()
    for guide, cell, count in coordinates:
        depths[cell] += count
    return {'guides': len(reference), 'cells': len(cells), 'nonzero_pairs': len(coordinates),
            'guide_umis': sum(r[2] for r in coordinates),
            'cells_with_guide_counts': len(depths), 'zero_count_cells': len(cells) - len(depths),
            'median_guide_umis_per_gex_cell': median(depths[i + 1] for i in range(len(cells)))}


def run_library(args, row):
    pairs = fastq_pairs(args.fastq_root, row)
    evidence = None
    if row['gex_sample'] == 'AJ065G' and args.salvage_invocation:
        evidence = read_salvage_invocation(args.salvage_invocation, row)
    mapping, sample, gem = cell_map(args.data_root, row, args.barcode_length, evidence)
    read_mapping = mapping
    translation_hash = None
    if args.barcode_mode == 'nxt-to-tru':
        read_mapping, translation_hash = translated_cell_map(args.translation_table, mapping, args.barcode_length)
    reference, pattern = read_reference(args.feature_ref)
    guides = {r['sequence']: i for i, r in enumerate(reference)}
    metrics = Counter()
    report = {'mode': args.mode, **row, 'aggregate_sample_id': sample, 'matrix_gem_group': gem,
              'data_root': str(args.data_root), 'gex_cells': len(mapping),
              'salvage_invocation': evidence,
              'translation_sha256': translation_hash,
              'recognized_feature_barcodes': len(read_mapping),
              'feature_ref_sha256': hashlib.sha256(args.feature_ref.read_bytes()).hexdigest(),
              'manifest_sha256': hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
              'extractor_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'python_version': sys.version,
              'parameters': {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
              'fastqs': [{'r1': str(a), 'r2': str(b), 'r1_bytes': a.stat().st_size,
                          'r2_bytes': b.stat().st_size} for a, b in pairs]}
    if args.mode == 'inspect':
        collect(None, pairs, read_mapping, guides, pattern, args, metrics)
    else:
        output = args.output_root / row['timepoint'] / row['feature_sample']
        if output.exists():
            raise FileExistsError(f'Refusing to overwrite {output}')
        output.parent.mkdir(parents=True, exist_ok=True)
        # Publish only complete outputs; temporary SQLite storage bounds read memory.
        with tempfile.TemporaryDirectory(prefix='.feature-', dir=output.parent) as temporary:
            work = Path(temporary)
            with sqlite3.connect(work / 'molecules.sqlite') as db:
                db.execute('CREATE TABLE molecules (cell TEXT, guide INTEGER, umi TEXT, reads INTEGER, PRIMARY KEY(cell, guide, umi)) WITHOUT ROWID')
                collect(db, pairs, read_mapping, guides, pattern, args, metrics)
                report.update(write_counts(db, work, mapping, reference, args.umi_method))
            (work / 'molecules.sqlite').unlink()
            report['umi_tools_version'] = version('umi-tools')
            report['metrics'] = dict(metrics)
            (work / 'provenance.json').write_text(json.dumps(report, indent=2) + '\n')
            work.rename(output)
    report['metrics'] = dict(metrics)
    print(json.dumps(report, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['inspect', 'count'])
    parser.add_argument('--manifest', type=Path, default=PROJECT_ROOT / 'preprocessing/config/feature_samples.tsv')
    parser.add_argument('--data-root', type=Path, default=DATA_ROOT)
    parser.add_argument('--fastq-root', type=Path, default=FEATURE_ROOT)
    parser.add_argument('--feature-ref', type=Path, default=PROJECT_ROOT / 'preprocessing/config/TREK_HT29_Feature_ref_xt.csv')
    parser.add_argument('--output-root', type=Path)
    parser.add_argument('--library', help='Feature sample, e.g. AJ065FA; required for count')
    parser.add_argument('--barcode-mode', choices=['nxt-to-tru', 'identity'], default='nxt-to-tru')
    parser.add_argument('--translation-table', type=Path, default=TRANSLATION_TABLE)
    parser.add_argument('--salvage-invocation', type=Path,
                        help='Archived AJ065G Cell Ranger _invocation proving salvaged FASTQ input')
    parser.add_argument('--barcode-start', type=int, default=0, help='Zero-based R1 barcode start')
    parser.add_argument('--barcode-length', type=int, default=16)
    parser.add_argument('--umi-start', type=int, default=16, help='Zero-based R1 UMI start')
    parser.add_argument('--umi-length', type=int, help='Required for count; verify chemistry first')
    parser.add_argument('--umi-method', choices=['directional', 'unique'], default='directional')
    parser.add_argument('--inspect-reads', type=int, default=100000, help='Read pairs per FASTQ pair, inspection only')
    args = parser.parse_args()
    if args.mode == 'count' and (not args.library or not args.umi_length):
        parser.error('count requires --library and an experimentally verified --umi-length')
    if min(args.barcode_start, args.umi_start) < 0 or args.barcode_length < 1 or args.inspect_reads < 1 or (args.umi_length is not None and args.umi_length < 1):
        parser.error('Invalid read coordinates or inspection limit')
    if args.umi_length and max(args.barcode_start, args.umi_start) < min(args.barcode_start + args.barcode_length, args.umi_start + args.umi_length):
        parser.error('Cell barcode and UMI coordinates overlap')
    version_dir = 'feature_counts_v2_nxt_tru' if args.barcode_mode == 'nxt-to-tru' else 'feature_counts_v1'
    args.output_root = args.output_root or args.data_root / 'guide_assignment' / version_dir
    if args.mode == 'count':
        # Fail before streaming large FASTQs when the environment is incomplete.
        from umi_tools import UMIClusterer
    rows = read_manifest(args.manifest)
    if args.library:
        rows = [r for r in rows if r['feature_sample'] == args.library]
        if len(rows) != 1:
            parser.error('Library must identify exactly one manifest row')
    for row in rows:
        run_library(args, row)


if __name__ == '__main__':
    main()
