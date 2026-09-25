#!/usr/bin/env python3
"""Add Fishash metadata to the existing joined GEX object, preserving legacy calls."""

import argparse
import hashlib
from pathlib import Path
import tempfile

import anndata as ad
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_ROOT = Path('/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged')
KEYS = ['timepoint', 'barcode']
FIELDS = ['feature_sample', 'gex_sample', 'assignment_status', 'n_guides',
          'guide_ids', 'guide_names', 'total_guide_umis']


def read_calls(root, manifest):
    """Require every listed library, including explicit unassigned cells."""
    tables, hashes = [], {}
    rows = pd.read_csv(manifest, sep='\t', dtype=str, keep_default_na=False)
    if rows.empty or rows.duplicated(['timepoint', 'feature_sample']).any():
        raise ValueError('Empty or duplicate feature manifest')
    for row in rows.to_dict('records'):
        path = root / row['timepoint'] / row['feature_sample'] / 'assignments.tsv'
        table = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
        required = {'timepoint', 'cell_barcode', *FIELDS}
        if table.empty or not required.issubset(table.columns):
            raise ValueError(f'Empty or incomplete Fishash table: {path}')
        for field in ('timepoint', 'feature_sample', 'gex_sample'):
            if not table[field].eq(row[field]).all():
                raise ValueError(f'Library identity mismatch ({field}): {path}')
        for field in ('n_guides', 'total_guide_umis'):
            values = pd.to_numeric(table[field], errors='raise')
            if values.isna().any() or (values < 0).any() or (values % 1 != 0).any():
                raise ValueError(f'Invalid {field}: {path}')
            table[field] = values.astype('int64')
        n = table['n_guides']
        expected = n.map(lambda x: 'UNASSIGNED' if x == 0 else 'SINGLET' if x == 1 else 'MULTIPLE_GUIDES')
        if not table['assignment_status'].eq(expected).all():
            raise ValueError(f'Inconsistent assignment statuses: {path}')
        for field in ('guide_ids', 'guide_names'):
            lengths = table[field].map(lambda x: len(x.split(';')) if x else 0)
            if not lengths.eq(n).all():
                raise ValueError(f'Inconsistent {field}: {path}')
        tables.append(table.rename(columns={'cell_barcode': 'barcode'}))
        hashes[str(path.resolve())] = hashlib.sha256(path.read_bytes()).hexdigest()
    calls = pd.concat(tables, ignore_index=True).set_index(KEYS)
    if not calls.index.is_unique:
        raise ValueError('Duplicate timepoint/barcode keys across Fishash libraries')
    return calls, hashes


def attach(adata, calls, dataset):
    """Align by biological cell identity, never by row position or barcode alone."""
    if not {'dataset', 'timepoint', 'barcode', 'legacy_assignment_status'}.issubset(adata.obs.columns):
        raise ValueError('Expected the original joined GEX object with legacy metadata')
    if not adata.obs['dataset'].eq(dataset).all():
        raise ValueError(f'Input object is not exclusively from {dataset}')
    keys = pd.MultiIndex.from_frame(adata.obs[KEYS].astype(str))
    if not keys.is_unique:
        raise ValueError('Duplicate timepoint/barcode keys in GEX object')
    missing, extra = keys.difference(calls.index), calls.index.difference(keys)
    if len(missing) or len(extra):
        raise ValueError(f'Cell sets differ: {len(missing)} GEX cells missing calls; '
                         f'{len(extra)} Fishash cells absent from GEX. Use the full original joined object.')
    aligned = calls.reindex(keys)
    for field in FIELDS:
        column = 'fishash_' + field
        if column in adata.obs:
            raise ValueError(f'Refusing to replace existing column: {column}')
    for field in FIELDS:
        # Positional assignment after explicit reindex preserves original obs_names/order.
        adata.obs['fishash_' + field] = aligned[field].to_numpy()
    print(adata.obs.groupby(['timepoint', 'fishash_assignment_status'], observed=True).size().to_string())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-root', type=Path, default=DATA_ROOT)
    parser.add_argument('--input', type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--fishash-root', type=Path)
    parser.add_argument('--manifest', type=Path, default=PROJECT_ROOT / 'preprocessing/config/feature_samples.tsv')
    args = parser.parse_args()
    dataset = args.data_root.name
    directory = args.data_root / 'analysis/h5ad'
    source = args.input or directory / f'{dataset}_joined_matrix_with_legacy_assignments.h5ad'
    output = args.output or directory / f'{dataset}_joined_matrix_with_fishash_and_legacy_assignments.h5ad'
    if output.exists() or output.resolve() == source.resolve():
        raise FileExistsError(f'Refusing to overwrite {output}')
    calls, hashes = read_calls(args.fishash_root or args.data_root / 'guide_assignment/fishash_v1', args.manifest)
    print(f'Reading {source}', flush=True)
    adata = ad.read_h5ad(source)
    attach(adata, calls, dataset)
    adata.uns['fishash_attachment'] = {
        'source_h5ad': str(source.resolve()), 'data_root': str(args.data_root.resolve()),
        'assignment_paths': list(hashes), 'assignment_sha256': list(hashes.values()),
        'manifest_sha256': hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
        'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'join_keys': KEYS, 'note': 'Metadata only; expression and legacy labels unchanged.',
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.fishash-join-', dir=output.parent) as temporary:
        pending = Path(temporary) / 'joined.h5ad'
        adata.write_h5ad(pending, compression='gzip')
        pending.rename(output)
    print(f'Saved {output}: {adata.n_obs:,} cells x {adata.n_vars:,} genes', flush=True)


if __name__ == '__main__':
    main()
