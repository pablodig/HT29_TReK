# HT29_TReK

This repo preprocesses the HT29 TReK dataset from FASTQs. The default workflow is:

1. Run `cellranger count` for all 32 FASTQ samples and generate BAM files.
2. Run `cellranger aggr` separately for `1d` and `4d` to create regenerated gene-expression UMI matrices.
3. Add the archived TReK PolII/PolIII sgRNA count matrices and cell-level barcode assignments.
4. Export final feature x cell matrices and cell silencing annotations.

The final output is a matrix for each timepoint with gene-expression rows plus TReK sgRNA rows, and a table identifying the silencing feature assigned to each cell.

## Inputs

FASTQs:

```bash
/groups/ac2248_gp/shares/HT29_TReK_fastq
```

Cell Ranger reference:

```bash
/groups/ac2248_gp/shares/sequencing_alignment/genomes/refdata-gex-GRCh38-2024-A
```

The FASTQ inventory in `results/initial_inventory/` found 32 samples:

- `1d`: `AJ066A-H` and `AJ066FA-FH`
- `4d`: `AJ065A-H` and `AJ065FA-FH`
- Each sample has lanes `002-004` and reads `I1/R1/R2`.

Archived TReK files used to add silencing information after Cell Ranger:

```bash
/ifs/archive/c2b2/ac_lab/xt2171/TREK/HT29/1d/aggr/HT29_1d_PreProcess.rda
/ifs/archive/c2b2/ac_lab/xt2171/TREK/HT29/1d/aggr/HT29_1d_BCassignment.rda
/ifs/archive/c2b2/ac_lab/xt2171/TREK/HT29/4d/aggr/HT29_4d_PreProcess.rda
/ifs/archive/c2b2/ac_lab/xt2171/TREK/HT29/4d/aggr/HT29_4d_BCassignment.rda
```

These paths are listed in:

```bash
config/trek_preprocessed_sources.tsv
```

`*_PreProcess.rda` provides `exprs_PolIIBC` and `exprs_PolIIIBC`. `*_BCassignment.rda` provides `BC_assigned`, `PolII_BC_assigned`, and `PolIII_BC_assigned`.

## Outputs

Per-sample Cell Ranger outputs, including BAMs:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>/outs/
```

Key per-sample files:

```bash
filtered_feature_bc_matrix/
raw_feature_bc_matrix/
molecule_info.h5
possorted_genome_bam.bam
web_summary.html
```

Regenerated Cell Ranger gene-expression aggregates:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/filtered_feature_bc_matrix/
```

Final TReK-integrated feature x cell matrices:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/trek_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/trek_feature_bc_matrix/
```

Each final matrix directory contains:

```bash
barcodes.tsv.gz
features.tsv.gz
matrix.mtx.gz
feature_metadata.tsv
```

The final matrix rows include:

```text
gene-expression features from regenerated Cell Ranger counts
PolII_sgRNA_* features from archived exprs_PolIIBC
PolIII_sgRNA_* features from archived exprs_PolIIIBC
```

Cell-level silencing annotations:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_cell_silencing_annotation.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_cell_silencing_annotation.tsv
```

## Run The Full Workflow

From the repo root on the HPC cluster:

```bash
bash scripts/submit_full_preprocessing.sh
```

This submits the jobs with Slurm dependencies:

```text
Cell Ranger count array -> 1d/4d Cell Ranger aggr -> final TReK export
```

BAM generation is on by default through `CREATE_BAM=true`.

Optional settings:

```bash
CREATE_BAM=true bash scripts/submit_full_preprocessing.sh
WRITE_DENSE_TSV=true bash scripts/submit_full_preprocessing.sh
OUT_DIR=/groups/ac2248_gp/pd2853/data/HT29_TReK bash scripts/submit_full_preprocessing.sh
PARTITION=<slurm_partition> bash scripts/submit_full_preprocessing.sh
ACCOUNT=<slurm_account> bash scripts/submit_full_preprocessing.sh
QOS=<slurm_qos> bash scripts/submit_full_preprocessing.sh
```

If Slurm reports an invalid partition, list available partitions with:

```bash
sinfo -s
```

Then rerun with the correct partition name:

```bash
PARTITION=<slurm_partition> bash scripts/submit_full_preprocessing.sh
```

The dense TSV option also writes:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_gene_sgrna_UMI_counts_matrix.tsv.gz
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_gene_sgrna_UMI_counts_matrix.tsv.gz
```

## Manual Workflow

Count all samples:

```bash
sbatch --array=0-31 scripts/run_cellranger_count.slurm
```

Aggregate regenerated gene-expression matrices:

```bash
sbatch --export=ALL,AGGR_SET=1d scripts/run_cellranger_count.slurm aggr
sbatch --export=ALL,AGGR_SET=4d scripts/run_cellranger_count.slurm aggr
```

After both `aggr` jobs finish, add TReK PolII/PolIII features and cell assignments:

```bash
sbatch scripts/export_trek_preprocessed.slurm
```

The export step defaults to:

```bash
GENE_SOURCE=cellranger
MATRIX_SUBDIR=trek_feature_bc_matrix
```

So the gene-expression counts come from the regenerated Cell Ranger aggregates, while the PolII/PolIII count blocks and cell assignments come from the archived TReK `.rda` files.

## Check Outputs

Check the final matrices:

```bash
ls /groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/trek_feature_bc_matrix/
ls /groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/trek_feature_bc_matrix/
```

Check export summaries:

```bash
cat /groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_export_summary.tsv
cat /groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_export_summary.tsv
```

Check cell silencing annotations:

```bash
head /groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_cell_silencing_annotation.tsv
head /groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_cell_silencing_annotation.tsv
```

The export summary reports how many regenerated Cell Ranger cells overlapped the archived PolII/PolIII matrices. If overlap is unexpectedly low or zero, verify that `cellranger aggr` used the same sample order as the original TReK aggregation.

## Repository Layout

```bash
HT29_TReK/
  README.md
  config/
    samples.tsv
    trek_preprocessed_sources.tsv
  scripts/
    run_cellranger_count.slurm
    submit_full_preprocessing.sh
    export_trek_preprocessed.R
    export_trek_preprocessed.slurm
  results/
    initial_inventory/
```

## Notes

- `run_cellranger_count.slurm` defaults to the GRCh38 2024-A reference listed above.
- `cellranger count` writes BAM files by default.
- The TReK export keeps only cells present in the regenerated Cell Ranger aggregate and in both archived PolII/PolIII matrices.
- The `silenced_gene` column is copied from the consolidated TReK assignment label. Unassigned cells are marked `UNASSIGNED`; cells with multiple assignments are marked `MULTIPLE`.
