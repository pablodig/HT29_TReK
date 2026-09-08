# HT29 TReK Analysis Results

This directory contains the small, reviewable outputs from the HT29 TReK
analysis notebooks: figures, compact summary tables, and plot-ready extracts.
Large matrices, AnnData objects, ARACNe inputs, ARACNe networks, pyVIPER
interactomes, and full protein-activity matrices are written to the cluster
data tree instead:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/
```

The overall analysis goal is to reprocess the HT29 TReK pooled CRISPRi/CROP-seq
dataset, validate cell and perturbation quality, build ARACNe-derived regulatory
networks, infer single-cell and perturbation-metacell VIPER protein activity,
and use those activity profiles to inspect manuscript-inspired
regulatory modules such as Wnt/TGF/MYC, MAX/MYC, and E2F/cell-cycle programs.

## Reading The Results

Across the downstream analyses, sign is interpreted consistently:

- Negative values mean lower expression or lower inferred activity after
  perturbation.
- Positive values mean higher expression or higher inferred activity after
  perturbation.
- VIPER values are inferred regulator/protein activity scores, not mRNA
  expression and not measured protein abundance.

For identity matrices and focused validation plots, values are same-timepoint
baseline-relative z-scores:

```text
z-score = (perturbation mean - baseline mean) / baseline SD
```

The baseline is same-timepoint control cells when enough controls are available.
Expression values are computed from log-normalized counts per 10,000 before
z-scoring. VIPER activity values come from the notebook-05 activity matrix and
are then z-scored against the same baseline.

## Result Directories

```text
01_initial_matrix_exploration/
02_metacell_generation/
02b_pyviper_metacell_signature_generation/
04_viper_interactome_generation/
05_single_cell_viper_activity_inference/
05b_metacell_viper_activity_inference/
06_manuscript_viper_activity_playground/
07b_metacells_colon_cancer_pathway_perturbation/
07_viper_protein_activity_gene_silencing_validation/
05b_metacell_viper_protein_activity_inference/
```

Notebook 03 prepares ARACNe3 inputs and run manifests on the cluster, but it
does not currently write small project-local figures into this directory.

## 01 Initial Matrix Exploration

Notebook:

```text
notebooks/01_ht29_trek_matrix_initial_exploration.ipynb
```

This notebook joins Cell Ranger expression matrices with legacy guide
assignments, computes cell QC metrics, runs Scrublet by timepoint/library, and
creates downstream perturbation working sets.

Key choices and outputs:

- Perturbation classes are `SINGLE_GUIDE`, `MULTI_GUIDE_SAME_GENE`,
  `MULTI_GUIDE_MULTI_GENE`, and `OTHER`.
- `OTHER` means the cell did not have a clean usable gene-level guide
  assignment, for example unassigned, missing, blank, or unmappable legacy
  assignment information.
- Scrublet was run separately by `timepoint` and `cellranger_id` with expected
  doublet rate 0.06 and automatic per-library thresholds. The saved threshold
  summary is in
  `01_initial_matrix_exploration/tables/scrublet_doublet_summary.tsv`.
- Downstream QC keeps cells with at least 1,000 detected genes, mitochondrial
  fraction below 20%, and no Scrublet doublet call.
- Genes are retained in the QC object if observed in at least 10 post-QC cells.
- The gene-level perturbation set retains `SINGLE_GUIDE` and
  `MULTI_GUIDE_SAME_GENE` cells.

Selected figures:

![QC-filtered UMAP](01_initial_matrix_exploration/figures/qc_filtered_umap_overview.png)

![QC metric distributions](01_initial_matrix_exploration/figures/qc_filtered_metric_distributions.png)

Important tables:

```text
01_initial_matrix_exploration/tables/qc_filtered_dataset_summary.tsv
01_initial_matrix_exploration/tables/qc_filtered_assignment_class_counts.tsv
01_initial_matrix_exploration/tables/qc_filtered_gene_level_target_coverage.tsv
01_initial_matrix_exploration/tables/scrublet_doublet_summary.tsv
01_initial_matrix_exploration/tables/scrublet_doublet_timepoint_summary.tsv
```

## 02 Metacell Generation

Notebook:

```text
notebooks/02_ht29_trek_metacell_generation_pyviper.ipynb
```

This notebook creates representative metacells for network inference. It starts
from the QC gene-level perturbation AnnData, caps each timepoint at 5,000 cells
for memory, applies pyVIPER-style preprocessing, computes correlation distance,
and generates representative metacells by timepoint.

Key parameters:

- Minimum 200 genes per cell for the metacell input safeguard.
- Genes with at least 10 total counts are retained.
- Counts are normalized to 10,000 per cell and log transformed.
- 3,000 highly variable genes are used for PCA.
- 400 representative metacells are generated per timepoint.

Selected figures:

![Metacell UMAP by timepoint](02_metacell_generation/metacell_umap_by_group_timepoint.png)

![Single-cell versus metacell UMAP](02_metacell_generation/single_cell_vs_metacell_umap.png)

Large ARACNe-ready metacell matrices are written on the cluster under:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/02_metacell_generation_pyviper/aracne_input/
```

## 02b pyVIPER Metacell Signature Generation

Notebook:

```text
notebooks/02b_ht29_trek_pyviper_metacell_signature_generation.ipynb
```

This notebook builds perturbation-level metacell signatures for pyVIPER input.
Each default row is a `timepoint x legacy_assigned_feature_name` metacell
signature. Targeting cells are summed from raw counts, normalized to 10,000
counts, and compared against same-timepoint bootstrapped control metacells with
the same number of cells.

Key parameters:

- Default perturbation unit: `legacy_assigned_feature_name`.
- Controls are detected from `legacy_silenced_gene == "CONTROL"`, the
  repo-native collapsed label for individual `CONTROL-*` guide features.
- 100 same-timepoint control subsamples are used by default.
- `.X` in the saved AnnData stores signed `log2FC`, where negative values mean
  reduced expression after perturbation and positive values mean increased
  expression.

The pyVIPER-ready signature AnnData is written on the cluster under:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/analysis/02b_pyviper_metacell_signature_generation/matrices/
```

## 04 VIPER Interactome Generation

Notebook:

```text
notebooks/04_ht29_trek_viper_interactome_generation.ipynb
```

Notebook 04 converts completed ARACNe3 networks into pyVIPER-compatible
interactomes. The ARACNe networks were generated from the notebook-03 inputs
using 100 subnetworks, seed 42, 8 threads, and alpha 0.25.

The final pyVIPER interactomes are available for:

- `HT29_TReK_1d`
- `HT29_TReK_4d`
- `HT29_TReK_all_exported`

Selected figures:

![1d network preview](04_viper_interactome_generation/network_plot_HT29_TReK_1d_top50regulators_top10edges_per_regulator.png)

![4d network preview](04_viper_interactome_generation/network_plot_HT29_TReK_4d_top50regulators_top10edges_per_regulator.png)

## 05 Single-Cell VIPER Activity Inference

Notebook:

```text
notebooks/05_ht29_trek_viper_activity_inference.ipynb
```

This notebook selects the `1d` and `4d` pyVIPER interactomes because they match
the observed timepoint groups, then uses them for single-cell activity
inference. The pooled `all_exported` interactome is available from notebook 04
but is not used in the default notebook-05 run.

Main run summary:

- Input: 98,197 gene-level perturbation cells.
- Expression input after target restriction: 98,197 cells x 21,245 genes.
- Output: 98,197 cells x 5,590 inferred regulators.
- pyVIPER enrichment: `area`.
- Minimum targets per regulator: 30.
- Activity AnnData output is written on the cluster as
  `HT29_TReK_single_cell_viper_activity.h5ad`.

The protein-activity UMAP is built from inferred regulator activities, not gene
expression. The strongest visual pattern is a timepoint-associated activity
state shift between 1d and 4d.

Selected figures:

![Protein activity UMAP metadata](05_single_cell_viper_activity_inference/protein_activity_umap_metadata.png)

![Top variable VIPER regulators](05_single_cell_viper_activity_inference/protein_activity_umap_top_variable_regulators.png)

![Timepoint-ranked VIPER regulators](05_single_cell_viper_activity_inference/ranked_viper_regulators_dotplot_by_timepoint.png)

The top-variable activity overlays are variance-selected regulators:

```text
XPO6, XRN2, KMT2B, NCOR1, SMC1A, SAP30, CENPF, STAM, ATAD2, PRC1, USP33, TRIP13
```

These are not necessarily the most causal regulators. They mark regulators
whose inferred activity varies strongly across the plotted single-cell activity
landscape. Many are associated with chromatin regulation, RNA processing,
proliferation, or mitotic/cell-cycle state.

## 05b Control-Referenced Metacell VIPER Activity Inference

Runner:

```text
slurms/run_ht29_trek_metacell_pyviper_activity.sh
scripts/run_ht29_trek_metacell_pyviper_activity.py
```

The runner subtracts the selected representative control-guide expression
pseudobulk separately at `1d` and `4d`, then runs aREA with the shared
integrated top-100 interactome. The selected all-zero reference row from each
timepoint is excluded before inference; other control guides remain available
as QC observations.

Lightweight run summaries and control-reference QC tables are written under:

```text
results/05b_metacell_viper_activity_inference/
    HT29_TReK_AJ065G_salvaged_absolute_expression_pseudobulk_timepoint_control_referenced_1d_4d_integrated_top100/
```

The full activity AnnData is written on the cluster under:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged/VIPER_activity/HT29_TReK_absolute_expression_pseudobulk_timepoint_control_referenced_integrated_interactome_pyviper_activity.h5ad
```

## 06 Manuscript-Inspired VIPER Activity Playground

Notebook:

```text
notebooks/06_ht29_trek_manuscript_viper_activity_playground.ipynb
```

This notebook starts from the notebook-05 activity outputs and recreates
lightweight, notebook-native analogues of analyses from the Tan/Worley et al.
HT29 TReK manuscript. It should be interpreted as a re-analysis inspired by the
paper, not as an exact reproduction of every manuscript panel or value.

Analyses include:

- Self-inactivation of silenced regulators.
- Expression silencing identity matrices.
- Matched expression versus VIPER self-activity comparisons.
- Exploratory activity-regulating edges.
- Wnt/TGF/MYC and E2F/cell-cycle module heatmaps.
- MYC/MAX and other focus-target modulator rankings.
- Timepoint sign-flip screens.
- Downsampling/saturation checks.

Selected figures:

![Expression versus VIPER identity scatter](06_manuscript_viper_activity_playground/gene_silencing_vs_viper_activity_identity_scatter.png)

![Wnt/TGF/MYC activity heatmap](06_manuscript_viper_activity_playground/wnt_tgf_myc_activity_heatmap.png)

![Focus target activity modulators](06_manuscript_viper_activity_playground/focus_target_activity_modulators.png)

![Self-activity saturation](06_manuscript_viper_activity_playground/self_activity_saturation_downsampling.png)

Important tables:

```text
06_manuscript_viper_activity_playground/tables/HT29_TReK_self_inactivation_viper_activity.tsv
06_manuscript_viper_activity_playground/tables/HT29_TReK_exploratory_activity_regulating_edges.tsv
06_manuscript_viper_activity_playground/tables/HT29_TReK_focus_module_activity_edges.tsv
06_manuscript_viper_activity_playground/tables/HT29_TReK_top_activity_modulators_for_focus_targets.tsv
06_manuscript_viper_activity_playground/tables/HT29_TReK_timepoint_sign_flip_activity_edges.tsv
```

## 07b CRC Pathway Perturbation-Activity Network

Notebook:

```text
notebooks/07b_metacells_colon_cancer_pathway_perturbation.ipynb
```

Notebook 07b reads notebook-02b signed `log2FC` metacell signatures,
notebook-05b VIPER protein activity, notebook-04 interactomes, and the four
paired activity-pattern groups exported by notebook 06b from one explicitly
selected `SOURCE_DATASET`. Inputs are not silently mixed across dataset roots.
Guide signatures are aligned and aggregated to median
`timepoint x perturbed target` summaries.

Section 10 retains every eligible target in each notebook-06b activity group:
delayed activity reduction, early and sustained reduction, sustained
non-negative activity, and late compensatory sign switch. For each target and
CRC pathway, the pathway-protein endpoint with the largest absolute VIPER
effect across 1d and 4d is selected and then held fixed in both panels. Network
endpoint ranking is descriptive rather than a significance test. Network edges
always represent
perturbation-associated VIPER responses; solid edges additionally have a direct
ARACNe regulator-to-target edge, while dotted edges may be indirect. Negative
values consistently mean reduced expression or reduced inferred activity after
perturbation.

Section 10 creates one paired overview per activity group. Edge width is
normalized to the largest absolute VIPER response across both timepoint panels
within that group, so widths are directly comparable between 1d and 4d.

Sections 11-12 provide complementary views without ranking out any turnover
target. Section 11 shows every perturbation-by-pathway-protein response in one
paired heatmap. Section 12 summarizes each protein by group at 1d, 4d, and
`4d - 1d`; dot color is the median signed pyVIPER response and dot area is the
fraction with absolute activity at least 1. This threshold is a display metric,
not a filter or significance cutoff.

Section 13 investigates TGFBR1 and SMAD7 in the late compensatory sign-switch
group. It retains every group member in a paired activity plot, audits regulon
overlap, and uses the exact shared integrated interactome recorded by the
pyVIPER activity object. Its target-level `likelihood x MoR x expression`
quantity is a transparent directional support proxy rather than an exact
additive decomposition of rank-based aREA. All represented regulon targets are
saved; only the figure is limited to the top 15 per regulator. Section 14 then
summarizes named downstream effectors/readouts using a median within each
perturbation followed by a group median and interquartile range. It is a
descriptive response index, not a validated pathway-activation score.

Section 9 separately traces a stringent top-five-per-pathway cohort selected at
4d through the matching timepoint-specific ARACNe interactomes. Targets without
a retained path remain visible through a gray dotted fallback edge and are not
interpreted as ARACNe-supported.

Section 15 annotates the retained paths. Sections 16-18 use only the 4d-selected
cohort and draw one network per pathway and timepoint. Gray activation and
inhibition edges are
literature-curated pathway scaffolds; red and blue edges are ARACNe-derived
perturbation traces. Canonical pathway nodes remain neutral, while
perturbation-specific branch nodes are colored by VIPER activity and labeled
with expression log2FC. These paths remain mechanistic hypotheses rather than
observed causal trajectories.

Small outputs are written under:

```text
07b_metacells_colon_cancer_pathway_perturbation/
```

Outputs:

```text
07b_metacells_colon_cancer_pathway_perturbation/HT29_TReK_crc_pathway_gene_coverage.tsv
07b_metacells_colon_cancer_pathway_perturbation/HT29_TReK_crc_pathway_selected_perturbations.tsv
07b_metacells_colon_cancer_pathway_perturbation/HT29_TReK_crc_pathway_network_edges.tsv
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_pathway_activity_delayed_activity_reduction.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_pathway_activity_early_sustained_reduction.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_pathway_activity_sustained_nonnegative_activity.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_pathway_activity_late_compensatory_sign_switch.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_turnover_group_activity_heatmap.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_turnover_group_protein_dotplot.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_turnover_group_downstream_timecourse.png
07b_metacells_colon_cancer_pathway_perturbation/late_switch_tgfbr1_smad7_activity_changes.tsv
07b_metacells_colon_cancer_pathway_perturbation/late_switch_tgfbr1_smad7_regulon_support_changes.tsv
07b_metacells_colon_cancer_pathway_perturbation/late_switch_tgfbr1_smad7_activity_dumbbell.png
07b_metacells_colon_cancer_pathway_perturbation/late_switch_tgfbr1_smad7_regulon_support_heatmap.png
07b_metacells_colon_cancer_pathway_perturbation/HT29_TReK_crc_pathway_aracne_trace_edges.tsv
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_wnt_beta_catenin_aracne_trace_network_1d.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_wnt_beta_catenin_aracne_trace_network_4d.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_egfr_ras_mapk_aracne_trace_network_1d.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_egfr_ras_mapk_aracne_trace_network_4d.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_tgf_beta_smad_aracne_trace_network_1d.png
07b_metacells_colon_cancer_pathway_perturbation/metacell_crc_tgf_beta_smad_aracne_trace_network_4d.png
```

Files from older notebook-06b runs may remain in this directory but are not
read by the current workflow.

## 07 Gene-Silencing And VIPER Validation

Notebook:

```text
notebooks/07_ht29_trek_viper_protein_activity_gene_silencing_validation.ipynb
```

Notebook 07 is a compact validation notebook focused on identity matrices and
MYC/MAX examples. It uses the same sign convention as the rest of the project:
negative means lower expression or lower inferred activity after perturbation.

Section 5 builds top-gene expression and VIPER identity matrices. Rows are
silenced genes; columns are measured expression genes or VIPER regulators. The
genes are selected from the strongest expression-level knockdowns.

Section 6 focuses on Wnt/TGF/MYC genes:

```text
MYC, MAX, CTNNB1, TCF7L2, SMAD2, SMAD3, SOX9, ID2
```

`SMAD4` is part of the intended focus set but did not pass the common
gene/regulator and cell-count filters in the plotted run.

Section 7 ranks perturbations by their effect on MYC and MAX VIPER activity.
The clearest pathway-consistent result is that `MAX` silencing lowers inferred
`MYC` activity, especially at 4d, consistent with the MYC/MAX partnership. The
strongest 4d MYC activity decreases also include perturbations of transcription
elongation and RNA polymerase II machinery, such as `SUPT5H`, `SUPT6H`,
`POLR2A`, and `POLR2K`. These should be treated as hypotheses from the current
re-analysis, not as exact values reported in the paper.

Selected figures:

![1d Wnt/TGF/MYC identity matrices](07_viper_protein_activity_gene_silencing_validation/identity_matrices_1d_Wnt_TGF_MYC.png)

![4d Wnt/TGF/MYC identity matrices](07_viper_protein_activity_gene_silencing_validation/identity_matrices_4d_Wnt_TGF_MYC.png)

![1d MYC/MAX modulators](07_viper_protein_activity_gene_silencing_validation/myc_max_activity_modulators_1d.png)

![4d MYC/MAX modulators](07_viper_protein_activity_gene_silencing_validation/myc_max_activity_modulators_4d.png)

## 05b Metacell Protein-Activity Validation

Notebook:

```text
notebooks/05b_metacell_viper_protein_activity_inference.ipynb
```

The default `INPUT_MODE = "guide"` pairs notebook 02b's absolute
`log1p(CP10K)` guide-by-timepoint pseudobulks with the 4,111-signature by
5,590-regulator control-referenced activity output recorded by pyVIPER job
300299. The notebook validates the activity provenance, allows the two selected
control-reference expression rows to be absent from activity, and aligns all
remaining observations by signature ID. The earlier concordant-guide consensus
pair remains available through `INPUT_MODE = "consensus"`.

Guide rows are summarized to target-gene rows by median. Each activity identity
view compares the raw NES relative to the selected same-timepoint control with
a second scale that z-scores each regulator across all eligible target-level
perturbations at that timepoint. Controls are excluded from the z-score
background. The raw zero retains the control interpretation; the z-score shows
how unusual an effect is among perturbations.

Section 5 shows expression, raw pyVIPER, and standardized pyVIPER identity
matrices for all testable target genes. Section 6 selects the strongest raw
control-referenced self-inactivation hits and compares the same three views.
Section 9.1 calculates the 50% and 80% target-expression reduction strata from
the normalized CP10K layer relative to the exact selected control pseudobulk.

Small figures are written to a dataset- and mode-specific subfolder under:

```text
results/05b_metacell_viper_protein_activity_inference/
    HT29_TReK_AJ065G_salvaged/
        guide/
            control_referenced_job_300299/
```

Set `INPUT_MODE = "consensus"` to write the earlier consensus analysis to the
parallel `consensus/legacy_consensus/` folder without mixing normalization
backgrounds or overwriting control-referenced guide figures.

## Manuscript Context

The attached bioRxiv manuscript uses the HT29 TReK perturbation dataset to
validate causal gene-regulatory networks, infer protein activity after
transcriptional-regulator silencing, build activity-regulating network edges,
and inspect Wnt/TGF/MYC, MAX/MYC, and E2F examples.

The analyses in notebooks 06, 06b, 07, and 07b are manuscript-inspired
re-analyses using the current preprocessing, ARACNe, and pyVIPER workflow. Use
language such as "consistent with the manuscript framework" or "inspired by the
manuscript figures" unless a panel has been explicitly reproduced from the
original paper.
