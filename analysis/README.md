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

## Notebooks

```bash
analysis/notebooks/01_ht29_trek_matrix_initial_exploration.ipynb
analysis/notebooks/02_ht29_trek_metacell_generation_pyviper.ipynb
analysis/notebooks/03_ht29_trek_aracne3_network_inputs.ipynb
analysis/notebooks/04_ht29_trek_viper_interactome_generation.ipynb
analysis/notebooks/05_ht29_trek_viper_activity_inference.ipynb
analysis/notebooks/06_ht29_trek_manuscript_viper_activity_playground.ipynb
```

The first notebook follows the same pattern as the CRC atlas exploration
notebook: load safely, inspect structure, summarize metadata, join assignment
annotations, calculate QC metrics, define downstream perturbation working sets,
and optionally write analysis-ready AnnData files.

The second notebook uses the selected `HT29_TReK_AJ065G_salvaged` QC
gene-level perturbation AnnData from notebook 01, runs pyVIPER-style
preprocessing, builds representative metacells by timepoint by default, and
exports ARACNe-ready `genes x metacells` TSVs under:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/02_metacell_generation_pyviper/aracne_input/
```

The third notebook prepares those metacell matrices for ARACNe3 by normalizing
expression, creating matched pyVIPER regulator files, validating each
expression/regulator pair, and writing a SLURM run manifest under:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/03_aracne3_network_generation/
```

After running notebook 03, submit the ARACNe3 array from the cluster repo root
with the helper script:

```bash
bash analysis/scripts/submit_aracne3_array.sh
```

For manual submission, replace `N` with the numeric maximum array task printed
by notebook 03, for example `--array=0-11`; do not submit the literal string
`0-N`.

The fourth notebook converts completed ARACNe3 consolidated networks into
pyVIPER-compatible interactome tables under:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/04_viper_interactome_generation/
```

Its lightweight network plot PNGs are saved under:

```bash
analysis/results/04_viper_interactome_generation/
```

The fifth notebook runs single-cell VIPER/metaVIPER protein activity inference
from the selected `HT29_TReK_AJ065G_salvaged` AnnData and notebook-04
interactomes. It writes large activity outputs under:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/05_single_cell_viper_activity_inference/
```

Its small notebook figures are saved under:

```bash
analysis/results/05_single_cell_viper_activity_inference/
```

The sixth notebook starts from the notebook-05 VIPER protein activity AnnData
and group-mean activity table to recreate and extend manuscript-style analyses:
self-inactivation of silenced regulators, exploratory activity-regulating
edges, Wnt/TGF/MYC and E2F module heatmaps, timepoint sign flips, and
downsampled saturation checks. It writes large downstream tables under:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/06_manuscript_viper_activity_playground/
```

Its small notebook figures are saved under:

```bash
analysis/results/06_manuscript_viper_activity_playground/
```

## Quick Inventory

Run this on the cluster from the repo root:

```bash
python3 analysis/scripts/summarize_10x_matrices.py --strict
```

By default it reads from `/groups/ac2248_gp/pd2853/data/HT29_TReK` and writes:

```bash
analysis/results/matrix_inventory.tsv
```
