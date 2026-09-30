# HT29 TReK Analysis

The downstream workflow starts after raw Cell Ranger preprocessing and legacy
guide-assignment mapping. Analysis notebooks live in `notebooks/`, reusable
helpers and cluster submission scripts live in `scripts/`, lightweight
reference tables live in `reference_data/`, and selected outputs live in
`results/`. Together they cover QC, metacell generation, ARACNe3 network
preparation, pyVIPER interactome creation, single-cell and metacell
protein-activity inference, and manuscript-inspired validation.

Large intermediate and final matrix outputs are written to the cluster data
tree. Small figures, tables, summaries, and plot-ready extracts are written to
`results/`.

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
| `01_ht29_trek_matrix_initial_exploration.ipynb` | Join expression and legacy assignments, compute QC, classify perturbation assignment status, run Scrublet, and save QC AnnData objects. | QC figures/tables in `results/01_initial_matrix_exploration/`; large `.h5ad` files under the data root. |
| `02_ht29_trek_metacell_generation_pyviper.ipynb` | Build representative metacells by timepoint for ARACNe network inference. | Metacell figures in `results/02_metacell_generation/`; ARACNe-ready matrices under the data root. |
| `02b_metacell_signature_generation.ipynb` | Build absolute-expression guide-by-timepoint pseudobulks and select a representative control guide independently at 1d and 4d. | Absolute-expression `.h5ad` under the data root; metadata and QC summaries in `results/02b_metacell_signature_generation/`. |
| `03_ht29_trek_aracne3_network_inputs.ipynb` | Normalize metacell expression, build regulator files, validate expression/regulator pairs, and write ARACNe3 run manifests. | ARACNe3 input TSVs and manifests under the data root. |
| `04_ht29_trek_viper_interactome_generation.ipynb` | Convert completed ARACNe3 networks into pyVIPER interactomes. | Interactome summaries under the data root; network preview figures in `results/04_viper_interactome_generation/`. |
| `05_ht29_trek_viper_activity_inference.ipynb` | Infer single-cell VIPER protein activity using the selected `1d` and `4d` interactomes. | Activity figures in `results/05_single_cell_viper_activity_inference/`; full activity `.h5ad` under the data root. |
| `05b_metacell_viper_protein_activity_inference.ipynb` | Validate control-referenced metacell pyVIPER activity, compare raw NES with same-timepoint across-perturbation z-scores, and inspect expression/VIPER identity matrices. | PNG figures in `results/05b_metacell_viper_protein_activity_inference/`; the full activity `.h5ad` remains under the selected data root. |
| `06b_metacells_apparent_protein_activity_turnover.ipynb` | Classify paired 1d and 4d self-expression and VIPER responses into four temporal activity patterns. | Figures, eligibility summaries, and activity-pattern tables in `results/06b_metacells_apparent_protein_activity_turnover/`. |
| `07_ht29_trek_viper_protein_activity_gene_silencing_validation.ipynb` | Build compact expression/VIPER identity matrices and MYC/MAX activity-modulator plots. | Focused figures in `results/07_viper_protein_activity_gene_silencing_validation/`. |
| `07b_metacells_colon_cancer_pathway_perturbation.ipynb` | Compare colorectal-cancer pathway effects across the four temporal activity groups, investigate late-switch TGFBR1/SMAD7 regulons, and trace a stringent 4d-selected cohort through ARACNe. | Pathway and trace tables, four group networks, three group summaries, two focused TGFBR1/SMAD7 figures, and six pathway-by-timepoint PNGs in `results/07b_metacells_colon_cancer_pathway_perturbation/`. |

`08b_metacells_perturbation_activity_networks.ipynb` starts perturbation-to-activity
networks from the same signature, activity, interactome-summary, and temporal-group
inputs as 07b. It preserves the salvaged-dataset lineage, audits provenance,
summarizes distinct-guide evidence, and annotates exploratory edge tables with
timepoint-specific ARACNe connections across all shared expression/VIPER regulators.
Run on the server in the existing analysis environment.
Section 8 shows matched 1d/4d network overviews, a configurable single-perturbation
network (initially PHB2), and individual-guide activity responses. Pair limits are
for display only; biological filters and effect signs are unchanged. Figures show
inline, with optional PNG export that refuses to overwrite files. Confidence
calibration remains to be implemented. Section 8.1 compares expression and activity
networks on an identical displayed pair set, selected from both layers, and reports
all-pair sign concordance with matched 1d/4d density plots. Each layer retains its
own measurement units and scale.

Section 8 also includes an uncapped per-perturbation activity network and a searchable
response table. All finite off-diagonal responses are shown; only labels are limited.

Section 8.2 adds incoming/reciprocal responses for `FOCUS_TARGET`: a full paired
experimental-target table, matched incoming/outgoing graphs, signed heatmaps,
guide counts/efficacy, and a raw-guide drill-down. Partners are ranked by maximum
incoming effect across endpoints; `RECIPROCAL_DISPLAY_PARTNERS` controls figure size
and `RECIPROCAL_PARTNERS` optionally selects a manual list. Zero and unavailable
counterparts remain distinct; no biological thresholds or feedback claims are added.
After sections 1–7, run the section 8 settings cell and 8.2 directly to bypass the
large overview/comparison figures. New figures are shown inline; optional exports
are PNG-only and refuse overwrites.

The end of 8.2 expands the first-layer partner set into outer incoming neighborhoods.
`EXPANSION_DEPTH` (default 2), `EXPANSION_PARTNERS_PER_NODE` (2), and
`EXPANSION_CROSS_PAIRS` (10) control display size. `EXPANSION_MIN_ABS_ACTIVITY`
(2.0) requires incoming effects at or beyond ±2 at either endpoint for each
expansion layer, including first-layer seeds. Each plotted arrow must independently
pass that cutoff at its own endpoint; weak reverses are omitted from the graph.
Cross-pairs are ranked among qualifying pairs. Increase `RECIPROCAL_DISPLAY_PARTNERS`
for more seed candidates, or set the cutoff to 0.0 to restore the previous view.
The full directed matrix and searchable table retain every pair among selected
nodes, including weak/zero/missing counterparts. The cutoff is on guide-median
activity magnitude, not statistical significance. Layer/parent provenance and
shared scales are explicit; rings do not establish causal steps.

Section 8.3 builds one dataset-wide, unrooted network from all perturbation targets
and all activity readouts, retaining separate 1d/4d scores on a shared spectral
layout. It first renders every finite off-diagonal response without an edge cap,
then shows the complete directed-response matrix. Only text labels are limited.
`UNIFIED_MIN_ABS_ACTIVITY` starts at 0.0; after inspecting the full graph, set it
to e.g. 2.0 and rerun the optional trimming cell. Trimming changes arrows only;
all nodes, coordinates, scales and full measurements remain fixed. Dense edges
are rasterized in batches; full rendering may still take time on the server.
No PHB2/focus/expansion cells are needed: run sections 1–7, the section 8 imports,
then 8.3. No upstream universe, normalization or biological filter is changed.

Section 9 visualizes externally fitted protein-activity trees. It contains no job
submission, fitting or input-export code. Section 9.1 reads run status. Each SLURM
task prepares missing activity inputs from the existing 07b matrices using
`scripts/prepare_bonsai_inputs.py` and reuses complete exports. Submit
`slurms/run_ht29_trek_bonsai_activity.slurm` separately from a server terminal using
the root README instructions. Task 0 is 1d, task 1 is 4d (sequential); default
resources are 1 CPU, 100 GB and 48 hours per task. Full Bonsai runs live under
`DATA_ROOT/bonsai/guide_responses_exploratory_v1/`; SLURM logs are in `PROJECT_ROOT/logs/`.
Run sections 1–4 and section 9 to inspect completed trees; the edge tables are not
required. Historical `analysis/08b_bonsai/` runs remain intact and can be read by
explicitly pointing `BONSAI_INPUT_ROOT` to their old location. Let active fits finish
before moving any server directories. Activity-only inference/settings are preserved.
Inputs/intermediates stay under the selected data root. This first pass assumes
small measurement error, preserves feature weighting, and is explicitly exploratory;
it neither estimates calibrated MR programs nor establishes causal tree branches.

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
bash scripts/submit_aracne3_array.sh
```

For manual submission, replace `11` with the numeric maximum array task printed
by notebook 03.

```bash
sbatch --array=0-11 scripts/run_aracne3.sh
```

## Helper Scripts

```text
scripts/summarize_10x_matrices.py
scripts/utils.py
scripts/aracne3_utils.py
scripts/viper_interactome_utils.py
scripts/viper_activity_utils.py
scripts/submit_aracne3_array.sh
scripts/run_aracne3.sh
```

Analysis notebooks are edited directly; their removed creation scripts are not
required to rerun the workflows.

## Results Guide

The results README is the best entry point for interpreting saved figures and
tables:

```text
results/README.md
```

It includes selected figures and notes on how expression z-scores, VIPER
activity scores, identity matrices, Wnt/TGF/MYC plots, and MYC/MAX modulator
plots should be interpreted.

## Quick Inventory

Run this on the cluster from the repo root:

```bash
python3 scripts/summarize_10x_matrices.py --strict
```

By default it reads from `/groups/ac2248_gp/pd2853/data/HT29_TReK`.
