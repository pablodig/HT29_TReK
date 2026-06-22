# HT29 TReK Matrix Analysis

This section starts from the completed Cell Ranger aggregate matrices and the
legacy silenced-gene assignment TSVs.

## Inputs

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignments.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignments.tsv
```

## First Notebook

```bash
analysis/notebooks/01_ht29_trek_matrix_initial_exploration.ipynb
```

The notebook follows the same pattern as the CRC atlas exploration notebook:
load safely, inspect structure, summarize metadata, join assignment annotations,
calculate basic QC metrics, and optionally write an analysis-ready AnnData file.

## Quick Inventory

Run this on the cluster from the repo root:

```bash
python3 analysis/scripts/summarize_10x_matrices.py --strict
```

By default it reads from `/groups/ac2248_gp/pd2853/data/HT29_TReK` and writes:

```bash
analysis/results/matrix_inventory.tsv
```

