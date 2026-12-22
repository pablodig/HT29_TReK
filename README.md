# HT29 TReK

This repository supports the HT29 TReK project: a pooled CRISPRi/CROP-seq
perturbational single-cell dataset used to study transcriptional-regulator
knockdown, gene-expression responses, VIPER-inferred protein activity, and
regulatory network structure in HT-29 cells.

The current workflow has two major parts:

1. `preprocessing/`: Cell Ranger processing, timepoint aggregation, and legacy
   guide-assignment mapping.
2. Top-level `notebooks/`, `scripts/`, `reference_data/`, and `results/`: QC,
   perturbation-set construction, metacell generation, ARACNe3 network inputs,
   pyVIPER interactome generation, protein-activity inference, and validation.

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
notebooks/README.md
```

For result interpretation and selected figures:

```text
results/README.md
```

The main notebook sequence is:

```text
notebooks/00_ht29_trek_three_matrix_paper_benchmark.ipynb
notebooks/01_ht29_trek_matrix_initial_exploration.ipynb
notebooks/02_ht29_trek_metacell_generation_pyviper.ipynb
notebooks/02b_ht29_trek_pyviper_metacell_signature_generation.ipynb
notebooks/03_ht29_trek_aracne3_network_inputs.ipynb
notebooks/04_ht29_trek_viper_interactome_generation.ipynb
notebooks/05_ht29_trek_viper_activity_inference.ipynb
notebooks/05b_metacell_viper_protein_activity_inference.ipynb
notebooks/06b_metacells_apparent_protein_activity_turnover.ipynb
notebooks/07b_metacells_colon_cancer_pathway_perturbation.ipynb
```

After notebook 03 writes its ARACNe3 manifest on the cluster, submit network
jobs with:

```bash
bash scripts/submit_aracne3_array.sh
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
conda env update -n ht29_trek -f environment.yml
```

The environment includes UMI-tools, R 4.5 and Fishash dependencies. Install the
pinned Fishash package after updating, following [preprocessing setup](preprocessing/README.md#counting-after-diagnostic-validation).

Quick smoke test:

```bash
python scripts/summarize_10x_matrices.py --strict
```

## Repository Layout

```text
HT29_TReK/
  README.md
  environment.yml
  AGENTS.md
  preprocessing/
    README.md
    config/
    r_scripts/
    scripts/
  notebooks/
    README.md
  scripts/
  reference_data/
  results/
    README.md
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

### Bonsai in `ht29_trek`

Update the existing environment in a server terminal, then restart the notebook's
`ht29_trek` kernel:

```bash
conda env update -n ht29_trek -f environment.yml
conda activate ht29_trek
```

`environment.yml` includes Bonsai's runtime dependencies (`ruamel.yaml`, `psutil`,
and the existing scientific stack), plus `networkx` for tree inspection. Python
remains 3.11; we do not import the upstream Python-3.12+ dependency pins into this
shared environment. Validate the environment on the server before a full fit.

The reviewed upstream Bonsai repository has no `pyproject.toml` or `setup.py`, so
it cannot be installed as a pip Git dependency in the YAML. It is executed from
a pinned source checkout using the same `ht29_trek` Python. The saved 08b output
confirms this checkout already exists on the server. For a **new installation only**:

```bash
mkdir -p /groups/ac2248_gp/pd2853/software
git clone https://github.com/dhdegroot/Bonsai-data-representation.git /groups/ac2248_gp/pd2853/software/Bonsai-data-representation
git -C /groups/ac2248_gp/pd2853/software/Bonsai-data-representation checkout b16ef6f0a164610327022c7d0b92de82b3596aad
```

Bonsai fitting is submitted separately from the notebook. The source path is set
by `BONSAI_ROOT` in the SLURM environment (default: the checkout above). Each task
first runs `scripts/prepare_bonsai_inputs.py`: missing exports are created from the
existing 07b signature/activity `.h5ad` files under `DATA_ROOT`, with the same
provenance checks, target exclusions, shared features and signed scores as 08b.
Complete exports are reused; partial input directories require inspection. No
upstream signatures or VIPER scores are recalculated. No notebook export is required.
The default run is stored under:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/bonsai/guide_responses_exploratory_v1/
  1d_activity/          # input matrices, annotations, configuration and provenance
    results/           # intermediates and final tree
  4d_activity/
    results/
```

Submit in a server terminal from the project root:

```bash
mkdir -p logs
sbatch slurms/run_ht29_trek_bonsai_activity.slurm
```

Array task 0 fits 1d, task 1 fits 4d; tasks run sequentially. To submit only an
unstarted endpoint, use `sbatch --array=0` or `sbatch --array=1` before the script
path. The allocation is 1 CPU, 100 GB memory and 48 hours per task. This raises
memory headroom to match the user's usual notebook allocation; actual peak usage
has not been measured. The runner is single-process, so allocating 16 CPUs alone
would leave most cores idle. Extra CPUs require a separate MPI implementation.
Logs are `logs/ht29-bonsai-activity-<job>_<task>.out` and `.err`; inspect jobs with
`squeue -u "$USER"`. No jobs are launched from the notebook.

For a custom dataset, explicitly export `SOURCE_DATASET` and `DATA_ROOT` before
submission. For a custom run, pass its run directory as the script's first argument;
set `BONSAI_INPUT_ROOT` to the identical path in the notebook. Full Bonsai output
remains under the selected data root. Only deliberately selected lightweight
figures/tables belong in `PROJECT_ROOT/results/`.

Let any existing fit finish at its original path. Previously created runs under
`analysis/08b_bonsai/` are preserved; do not launch a duplicate fit just because
the default path changed. They can be visualized in place by setting
`BONSAI_INPUT_ROOT` explicitly, or relocated on the server after completion.
The runner skips completed results and refuses to overwrite unfinished fits.
Use notebook sections 1–4 and 9 for visualization when the results are ready.

## CREB3 subfamily RNA perturbation analysis

From the server checkout, submit one Slurm job for both timepoints. It activates
`ht29_trek` and defaults to `HT29_TReK_AJ065G_salvaged`, the dataset used by the
downstream perturbation-network analysis.

```bash
cd /groups/ac2248_gp/pd2853/projects/HT29_TReK
mkdir -p logs
sbatch slurms/run_creb3_perturbation.slurm
```

The job requests one CPU, 8 GB of memory, and two hours. Follow its progress in
`logs/ht29-creb3-<jobid>.out` and `.err`. The batch script accepts the same options
as `python scripts/creb3_perturbation.py`. For a repeat run, pass
`--output-dir results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/run2`
after the Slurm script name to preserve earlier results.

The module reads the existing notebook 02b primary single-guide pseudobulk
signatures. Each value is the median guide log2 fold change relative to
same-timepoint controls. A negative value means the responding transcript
decreased after knockdown. The 24 h and 96 h estimates are calculated separately.

Five heatmaps under `results/creb3_perturbation/<dataset>/` show incoming effects
on the four family transcripts, outgoing effects on other transcripts, TF-only
views of each direction (human pyVIPER TF annotations), and the complete
within-family comparison. By default the ranked plots show up to three decreases
and three increases per focal gene across either timepoint. The full
`creb3_rna_effects.tsv.gz` retains every measured pair and counts of guides with
each sign. These rankings are descriptive. Sparse transcripts and opposing guide
effects can produce unstable rankings. The guide design has no CREB3L3 knockdown,
so its RNA can contribute only as a readout where measured.

The tracked [guide efficacy plot](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_on_target_guide_rna_1d_4d.png)
uses the 06b on-target RNA export. To reproduce it locally, run
`python scripts/creb3_perturbation.py --guide-qc-only --output-dir /tmp/creb3-guide-qc`
with a fresh output directory.

### Directed CREB3 networks

The [network overview](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_network_overview_rna_1d_4d.png)
connects the four paralogs and their persistent external partners in one graph per
timepoint. Each external partner is chosen from the all-gene ranking below, up to
one per sign and direction per paralog. Every measured nonzero between-paralog
response is shown. Exact effects and guide counts for each view are in the
[network edge table](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_network_edges_1d_4d.tsv).

Read each arrow from the silenced gene to the responding transcript. Blue indicates
lower RNA after knockdown, consistent with the source supporting the readout’s
expression. Red indicates higher RNA after knockdown, consistent with the source
restraining its expression. Either response can arise indirectly. Two consecutive
arrows join separate knockdowns, so they leave mediation through the middle gene open.

| Partners | Largest responses at either endpoint | Same direction at both endpoints |
| --- | --- | --- |
| All genes | [Peak network](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_network_genes_peaks_rna_1d_4d.png) | [Persistent network](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_network_genes_persistent_rna_1d_4d.png) |
| Human pyVIPER TFs | [Peak TF network](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_network_tfs_peaks_rna_1d_4d.png) | [Persistent TF network](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_network_tfs_persistent_rna_1d_4d.png) |

The peak networks nominate the largest increase and decrease per paralog, direction,
and timepoint, then show those pairs at both endpoints. The persistent networks
rank pairs with the same nonzero sign at both endpoints. They prioritize pairs
where all guides agree (at least two at each endpoint), then rank by the smaller
absolute median log2FC. These are display rankings. The full effects table retains
every measurement. Each arrow label gives its median and the fraction of guides
with that sign. The [within-family network](results/creb3_perturbation/HT29_TReK_AJ065G_salvaged/creb3_network_within_family_rna_1d_4d.png)
shows every nonzero off-diagonal paralog response.

The full Slurm job draws these networks automatically. To redraw them locally from
the saved tables, choose a fresh destination. Set `--network-per-sign` to show
more partners, or pass the same options to the Slurm script.

```bash
python scripts/creb3_perturbation.py --network-only --output-dir /tmp/creb3-networks
```

### Findings in HT29

TCF7L2 knockdown raised CREB3L1 RNA (+0.41 and +0.58 log2FC at 24 and 96 h).
CREB3L1 knockdown raised both TEAD2 (+0.25, +0.31) and DPP4 (+0.44, +0.45).
All three guides agreed on each response at both endpoints. CREB3L4 knockdown
produced a time-dependent response in FAM83D (−1.73, +0.27), also with agreement
across all three guides at each endpoint.

Within the family, CREB3L4 knockdown lowered CREB3L2 RNA (−0.21, −0.27).
CREB3L1 knockdown produced small increases in CREB3L4 RNA (+0.16, +0.13), with
two of three guides increasing it at both endpoints. The decrease in CREB3L4
induction reported during butyrate-induced differentiation in LS174T cells
therefore did not recur in this HT29 screen. [Asada et al., Figure 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC3318704/)

CREB3L3 RNA was assayed. Four of 979 external knockdowns at 24 h and two of 977
at 96 h yielded a nonzero median for it. None recurred at both endpoints, and
each came from one positive guide paired with a zero guide. The library had no
CREB3L3 knockdown for measuring outgoing effects.
