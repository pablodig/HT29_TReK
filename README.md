# HT29_TReK

This repo now has two working sections:

1. `preprocessing/`: raw FASTQ processing with Cell Ranger, aggregation by
   timepoint, and legacy barcode-assignment mapping.
2. `analysis/`: exploration of the generated gene x cell UMI matrices and the
   joined silenced-gene assignments.

## Current Matrix Inputs

The final aggregated Cell Ranger matrices are on the cluster:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/count/filtered_feature_bc_matrix/
```

Each matrix directory should contain:

```text
barcodes.tsv.gz
features.tsv.gz
matrix.mtx.gz
```

Legacy silenced-gene assignment tables are joined to the matrices by barcode:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignments.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignments.tsv
```

Summary files:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignment_summary.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignment_summary.tsv
```

`HT29_4d_AJ065G` is intentionally excluded because its FASTQ is corrupted. The
4d aggregate has seven GEX libraries, while the legacy GEM mapping keeps
`AJ065H` aligned to original legacy GEM group 8.

## Start Here

For the completed raw-data workflow, see:

```bash
preprocessing/README.md
```

For the first matrix exploration workflow, open:

```bash
analysis/notebooks/01_ht29_trek_matrix_initial_exploration.ipynb
```

For a quick non-notebook inventory on the cluster:

```bash
python3 analysis/scripts/summarize_10x_matrices.py --strict
```

## Repository Layout

```text
HT29_TReK/
  README.md
  preprocessing/
    README.md
    config/
    r_scripts/
    scripts/
    logs/
  analysis/
    README.md
    notebooks/
    scripts/
    results/
  docs/
```

