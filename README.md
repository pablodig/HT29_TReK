# HT29 TReK

This repository supports the HT29 TReK project: a pooled CRISPRi/CROP-seq
perturbational single-cell dataset used to study transcriptional-regulator
knockdown, gene-expression responses, VIPER-inferred protein activity, and
regulatory network structure in HT-29 cells.

The current workflow has two major parts:

1. `preprocessing/`: Cell Ranger processing, timepoint aggregation, and legacy
   guide-assignment mapping.
2. `analysis/`: QC, perturbation-set construction, metacell generation, ARACNe3
   network inference inputs, pyVIPER interactome generation, single-cell and
   metacell VIPER activity inputs, and manuscript-inspired validation.

## Project Objective

The practical objective is to rebuild and interpret a usable HT29 TReK analysis
stack from raw or reprocessed matrices:

- Align GEX FASTQs with Cell Ranger.
- Recover per-cell perturbation labels from legacy barcode-assignment objects.
- QC cells and genes while preserving 1d/24h and 4d/96h timepoints.
- Build representative metacells for regulatory-network inference.
- Build perturbation-level metacell signatures for pyVIPER activity inference.
- Generate ARACNe3 networks and convert them into pyVIPER interactomes.
- Infer single-cell protein activity with pyVIPER.
- Infer perturbation-metacell protein activity with pyVIPER.
- Inspect whether perturbations produce expected expression and protein-activity
  effects, especially in Wnt/TGF/MYC, MAX/MYC, and E2F/cell-cycle examples.

The downstream VIPER analyses are inspired by the Tan/Worley et al. HT29 TReK
manuscript. They should be treated as a current re-analysis using this repo's
preprocessing and network-generation choices, not as exact reproductions of all
reported manuscript panels.

## Current Matrix Inputs

Aggregated Cell Ranger matrices:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/count/filtered_feature_bc_matrix/
```

Legacy guide assignments joined by barcode:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignments.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignments.tsv
```

Legacy guide assignment summaries:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignment_summary.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignment_summary.tsv
```

`HT29_4d_AJ065G` is intentionally excluded because its FASTQ is corrupted. The
4d aggregate has seven GEX libraries, while the legacy GEM mapping keeps
`AJ065H` aligned to original legacy GEM group 8.

The current downstream analysis root is:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/
```

## Start Here

For raw preprocessing:

```text
preprocessing/README.md
```

For the analysis workflow:

```text
analysis/README.md
```

For result interpretation and selected figures:

```text
analysis/results/README.md
```

The main notebook sequence is:

```text
analysis/notebooks/00_ht29_trek_three_matrix_paper_benchmark.ipynb
analysis/notebooks/01_ht29_trek_matrix_initial_exploration.ipynb
analysis/notebooks/02_ht29_trek_metacell_generation_pyviper.ipynb
analysis/notebooks/02b_ht29_trek_pyviper_metacell_signature_generation.ipynb
analysis/notebooks/03_ht29_trek_aracne3_network_inputs.ipynb
analysis/notebooks/04_ht29_trek_viper_interactome_generation.ipynb
analysis/notebooks/05_ht29_trek_viper_activity_inference.ipynb
analysis/notebooks/05b_ht29_trek_metacell_viper_activity_inference.ipynb
analysis/notebooks/06_ht29_trek_manuscript_viper_activity_playground.ipynb
analysis/notebooks/06b_ht29_trek_metacell_manuscript_viper_activity_playground.ipynb
analysis/notebooks/07_ht29_trek_viper_protein_activity_gene_silencing_validation.ipynb
analysis/notebooks/07b_ht29_trek_metacell_viper_protein_activity_gene_silencing_validation.ipynb
```

After notebook 03 writes its ARACNe3 manifest on the cluster, submit network
jobs with:

```bash
bash analysis/scripts/submit_aracne3_array.sh
```

## Conda Environment

The project environment is defined in:

```text
environment.yml
```

Create the environment from the repo root on the cluster:

```bash
cd /groups/ac2248_gp/pd2853/projects/HT29_TReK
conda env create -f environment.yml
conda activate ht29_trek
python -m ipykernel install --user --name ht29_trek --display-name "Python (ht29_trek)"
```

If `mamba` is available:

```bash
mamba env create -f environment.yml
conda activate ht29_trek
python -m ipykernel install --user --name ht29_trek --display-name "Python (ht29_trek)"
```

Update an existing environment:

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
  analysis/
    README.md
    notebooks/
    scripts/
    results/
  docs/
```

## Interpretation Notes

- Keep the distinction between 1d/24h and 4d/96h throughout the analysis.
- For gene-level perturbation analyses, `SINGLE_GUIDE` and
  `MULTI_GUIDE_SAME_GENE` are usable; `MULTI_GUIDE_MULTI_GENE` and `OTHER` are
  not interpreted as clean gene-level perturbations.
- Negative expression, perturbation, and VIPER activity effects indicate
  reduction after perturbation; positive values indicate increase.
- VIPER outputs represent inferred regulator/protein activity, not gene
  expression.
