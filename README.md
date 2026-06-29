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

For pyVIPER representative metacell generation and ARACNe-ready network inputs,
open:

```bash
analysis/notebooks/02_ht29_trek_metacell_generation_pyviper.ipynb
```

For ARACNe3 expression normalization, regulator-list generation, input
validation, and SLURM run planning, open:

```bash
analysis/notebooks/03_ht29_trek_aracne3_network_inputs.ipynb
```

After notebook 03 writes its manifest on the cluster, submit ARACNe3 jobs with:

```bash
bash analysis/scripts/submit_aracne3_array.sh
```

For conversion of completed ARACNe3 networks into pyVIPER interactomes, open:

```bash
analysis/notebooks/04_ht29_trek_viper_interactome_generation.ipynb
```

For single-cell VIPER protein activity inference from the selected
`HT29_TReK_AJ065G_salvaged` matrix and notebook-04 interactomes, open:

```bash
analysis/notebooks/05_ht29_trek_viper_activity_inference.ipynb
```

For manuscript-inspired downstream exploration of the notebook-05 VIPER
protein activity objects, open:

```bash
analysis/notebooks/06_ht29_trek_manuscript_viper_activity_playground.ipynb
```

For a quick non-notebook inventory on the cluster:

```bash
python3 analysis/scripts/summarize_10x_matrices.py --strict
```

## Conda Environment

The project environment is defined in:

```bash
environment.yml
```

After uploading or pulling the repo on the cluster, create the environment from
the repo root:

```bash
cd /groups/ac2248_gp/pd2853/projects/HT29_TReK
conda env create -f environment.yml
conda activate ht29_trek
python -m ipykernel install --user --name ht29_trek --display-name "Python (ht29_trek)"
```

If `mamba` is available, it is usually faster:

```bash
mamba env create -f environment.yml
conda activate ht29_trek
python -m ipykernel install --user --name ht29_trek --display-name "Python (ht29_trek)"
```

To update an existing environment after changing `environment.yml`:

```bash
conda env update -n ht29_trek -f environment.yml --prune
```

Quick smoke test:

```bash
python analysis/scripts/summarize_10x_matrices.py --strict
```

## Repository Layout

```text
HT29_TReK/
  README.md
  environment.yml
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
