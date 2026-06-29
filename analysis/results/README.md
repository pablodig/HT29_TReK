# Analysis Results

Notebook-generated tables and figures are written here.

Generated outputs are ignored by git by default. Small notebook figures and
tables are written under:

```text
analysis/results/01_initial_matrix_exploration/
analysis/results/02_metacell_generation/
analysis/results/04_viper_interactome_generation/
analysis/results/05_single_cell_viper_activity_inference/
analysis/results/06_manuscript_viper_activity_playground/
```

Notebook 06 also writes its compact `summary/`, `tables/`, and `plot_data/`
subdirectories under its project-local results folder so downstream review files
sync with the repo.

Large AnnData, metacell, ARACNe3 expression, regulator, network, interactome,
and protein-activity outputs are written under the selected downstream data
root on the cluster:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/
```
