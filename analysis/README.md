# HT29 TReK Analysis

The `analysis/` directory starts after raw Cell Ranger preprocessing and legacy
guide-assignment mapping. It contains notebooks and helper scripts for QC,
metacell generation, ARACNe3 network preparation, pyVIPER interactome creation,
single-cell and metacell protein-activity inference inputs, and
manuscript-inspired validation.

Large intermediate and final matrix outputs are written to the cluster data
tree. Small figures, tables, summaries, and plot-ready extracts are written to
`analysis/results/`.

## Main Inputs

Aggregated Cell Ranger matrices:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/count/filtered_feature_bc_matrix/
```

Legacy guide assignment tables:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignments.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignments.tsv
```

Downstream dataset root used by the current notebooks:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/
```

## Notebook Workflow

Run or inspect notebooks in order unless you are starting from an already saved
intermediate object.

| Notebook | Purpose | Main outputs |
|---|---|---|
| `00_ht29_trek_three_matrix_paper_benchmark.ipynb` | Compare available matrices with paper-level summary metrics. | Benchmark summaries for orientation. |
| `01_ht29_trek_matrix_initial_exploration.ipynb` | Join expression and legacy assignments, compute QC, classify perturbation assignment status, run Scrublet, and save QC AnnData objects. | QC figures/tables in `analysis/results/01_initial_matrix_exploration/`; large `.h5ad` files under the data root. |
| `02_ht29_trek_metacell_generation_pyviper.ipynb` | Build representative metacells by timepoint for ARACNe network inference. | Metacell figures in `analysis/results/02_metacell_generation/`; ARACNe-ready matrices under the data root. |
| `02b_ht29_trek_pyviper_metacell_signature_generation.ipynb` | Build perturbation-level metacell `log2FC` signatures for pyVIPER input using same-timepoint bootstrapped controls. | Signature `.h5ad`, metadata, and QC summaries under the data root. |
| `03_ht29_trek_aracne3_network_inputs.ipynb` | Normalize metacell expression, build regulator files, validate expression/regulator pairs, and write ARACNe3 run manifests. | ARACNe3 input TSVs and manifests under the data root. |
| `04_ht29_trek_viper_interactome_generation.ipynb` | Convert completed ARACNe3 networks into pyVIPER interactomes. | Interactome summaries under the data root; network preview figures in `analysis/results/04_viper_interactome_generation/`. |
| `05_ht29_trek_viper_activity_inference.ipynb` | Infer single-cell VIPER protein activity using the selected `1d` and `4d` interactomes. | Activity figures in `analysis/results/05_single_cell_viper_activity_inference/`; full activity `.h5ad` under the data root. |
| `05b_ht29_trek_metacell_viper_activity_inference.ipynb` | Infer VIPER protein activity from notebook-02b signed perturbation metacell signatures. | Activity figures in `analysis/results/05b_metacell_viper_activity_inference/`; full activity `.h5ad` under the data root. |
| `06_ht29_trek_manuscript_viper_activity_playground.ipynb` | Recreate lightweight manuscript-inspired VIPER analyses and exploratory activity-edge summaries. | Figures, summaries, tables, and plot data in `analysis/results/06_manuscript_viper_activity_playground/`. |
| `06b_ht29_trek_metacell_manuscript_viper_activity_playground.ipynb` | Recreate the notebook-06 manuscript-inspired analyses using notebook-02b metacell expression signatures and notebook-05b metacell VIPER activity. | Figures, summaries, tables, and plot data in `analysis/results/06b_metacell_manuscript_viper_activity_playground/`. |
| `07_ht29_trek_viper_protein_activity_gene_silencing_validation.ipynb` | Build compact expression/VIPER identity matrices and MYC/MAX activity-modulator plots. | Focused figures in `analysis/results/07_viper_protein_activity_gene_silencing_validation/`. |
| `07b_ht29_trek_metacell_viper_protein_activity_gene_silencing_validation.ipynb` | Build all-perturbation overview and VIPER-selected identity views using z-scored notebook-02b metacell expression signatures and notebook-05b metacell VIPER activity. | Focused figures in `analysis/results/07b_metacell_viper_protein_activity_gene_silencing_validation/` when figure saving is enabled. |

## Core Parameters And Conventions

- Preserve the distinction between `1d`/24h and `4d`/96h.
- Preserve sgRNA-level versus target-gene-level interpretation.
- Treat non-targeting/scrambled guides as controls.
- `SINGLE_GUIDE` and `MULTI_GUIDE_SAME_GENE` cells form the gene-level
  perturbation set used for most downstream analyses.
- `MULTI_GUIDE_MULTI_GENE` and `OTHER` are excluded from gene-level
  perturbation analyses.
- Negative expression or VIPER activity effects indicate reduction after
  perturbation; positive effects indicate increase.
- VIPER activity is inferred regulator/protein activity, not mRNA expression.

## ARACNe3 Submission

After notebook 03 writes the ARACNe3 manifest on the cluster, submit the array
from the repo root:

```bash
bash analysis/scripts/submit_aracne3_array.sh
```

For manual submission, replace `11` with the numeric maximum array task printed
by notebook 03.

```bash
sbatch --array=0-11 analysis/scripts/run_aracne3.sh
```

## Helper Scripts

```text
analysis/scripts/summarize_10x_matrices.py
analysis/scripts/aracne3_utils.py
analysis/scripts/viper_interactome_utils.py
analysis/scripts/viper_activity_utils.py
analysis/scripts/submit_aracne3_array.sh
analysis/scripts/run_aracne3.sh
```

Notebook-creation scripts, including
`create_pyviper_metacell_signature_notebook.py` and
`create_metacell_viper_activity_inference_notebook.py`, plus
`create_metacell_manuscript_viper_activity_playground_notebook.py` and
`create_metacell_viper_protein_activity_gene_silencing_validation_notebook.py`,
are also kept in
`analysis/scripts/` so the notebooks can be regenerated in a controlled way
after structural edits.

## Results Guide

The results README is the best entry point for interpreting saved figures and
tables:

```text
analysis/results/README.md
```

It includes selected figures and notes on how expression z-scores, VIPER
activity scores, identity matrices, Wnt/TGF/MYC plots, and MYC/MAX modulator
plots should be interpreted.

## Quick Inventory

Run this on the cluster from the repo root:

```bash
python3 analysis/scripts/summarize_10x_matrices.py --strict
```

By default it reads from `/groups/ac2248_gp/pd2853/data/HT29_TReK`.
