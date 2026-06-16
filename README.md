# HT29_TReK

This repo runs Cell Ranger on the HT29 TReK FASTQs and keeps the outputs needed for downstream analysis:

- per-sample filtered gene x cell UMI matrices
- per-sample raw unfiltered matrices
- `molecule_info.h5` files for aggregation/reanalysis
- BAM files generated in a group-share temporary output root
- barcode/cell annotation tables that can carry the silenced gene assignment
- Cell Ranger `aggr` outputs for the final `1d` and `4d` matrices

## Data Inventory Used

The inventory in `results/initial_inventory/` shows:

- Processed data root: `/groups/ac2248_gp/shares/HT29_TReK`
- FASTQ root: `/groups/ac2248_gp/shares/HT29_TReK_fastq`
- FASTQ files: 288 total
- Samples: 32 total
- Timepoints: `1d` and `4d`
- Per sample: 9 FASTQs, lanes `002-004`, reads `I1/R1/R2`
- Existing processed matrices:
  - `/groups/ac2248_gp/shares/HT29_TReK/GEO_upload/HT29_1d_UMI_counts_matrix.txt`
  - `/groups/ac2248_gp/shares/HT29_TReK/GEO_upload/HT29_4d_UMI_counts_matrix.txt`

The inventory does not show a Cell Ranger libraries CSV, feature reference CSV, or sample-to-silenced-gene design table. Because of that, this repo defaults to gene-expression Cell Ranger counts. The manifest has a `silenced_gene` column, currently set to `UNKNOWN`, that should be filled from the experimental design map when available.

## Repository Layout

```bash
HT29_TReK/
  README.md
  config/
    samples.tsv
  results/
    initial_inventory/
  scripts/
    run_cellranger_count.slurm
```

## Main Outputs

Per-sample Cell Ranger count output is written under the group-share run root:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>/
```

The project directory receives symlinks:

```bash
cellranger_out/<cellranger_id> -> /groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>
```

The final per-sample filtered gene x cell UMI matrix is:

```bash
cellranger_out/<cellranger_id>/outs/filtered_feature_bc_matrix/
```

The raw unfiltered matrix and high-information raw outputs are:

```bash
cellranger_out/<cellranger_id>/outs/raw_feature_bc_matrix/
cellranger_out/<cellranger_id>/outs/molecule_info.h5
cellranger_out/<cellranger_id>/outs/possorted_genome_bam.bam
cellranger_out/<cellranger_id>/outs/web_summary.html
```

Because `cellranger_out/<cellranger_id>` is a symlink, the BAM file physically lives under `/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/`.

Final preprocessed matrices are written as two separate Cell Ranger aggregate outputs:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/filtered_feature_bc_matrix/
```

## Silenced Gene Per Cell

The gene-expression FASTQs and inventory alone do not identify which gene was silenced in each cell unless that information is encoded by either:

1. the sample-level experimental design, where each sample corresponds to one silenced gene, or
2. a TReK/feature-barcode library with a Cell Ranger `libraries.csv` plus `feature_ref.csv`.

For sample-level assignments, fill `config/samples.tsv`:

```text
cellranger_id	timepoint	fastq_dir	gex_fastq_sample	silenced_gene	libraries_csv	feature_ref
HT29_1d_AJ066A	1d	/groups/ac2248_gp/shares/HT29_TReK_fastq/1d/AJ066A	AJ066A	MY_TARGET_GENE	NA	NA
```

After each count, the script writes:

```bash
metadata/<cellranger_id>.filtered_barcodes.tsv
```

After all counts finish, combine those into:

```bash
metadata/filtered_cell_silencing_annotation.tsv
```

If the TReK signal is actually a feature barcode, update the `libraries_csv` and `feature_ref` columns instead of relying only on the sample-level `silenced_gene` column.

## Requirements

On the cluster you need:

1. Slurm.
2. Cell Ranger, expected module: `cellranger/9.0.0`.
3. A Cell Ranger-compatible human GRCh38 transcriptome reference.
4. Read access to `/groups/ac2248_gp/shares/HT29_TReK_fastq`.
5. Write access to `/groups/ac2248_gp/shares/`.

Find the transcriptome reference on the cluster:

```bash
find /groups /opt /shared -maxdepth 6 -type d -name 'refdata*gex*GRCh38*' 2>/dev/null
find /groups /opt /shared -maxdepth 6 -type d -name 'refdata*cellranger*GRCh38*' 2>/dev/null
```

## Step 1: Check The Manifest

Check the manifest row count:

```bash
awk -F '\t' '$0 !~ /^#/ && $0 !~ /^[[:space:]]*$/ && $1 != "cellranger_id" {n++} END {print n}' config/samples.tsv
```

It should print `32`, so the Slurm array is `0-31`.

Optional: regenerate a detected FASTQ sample summary:

```bash
bash scripts/run_cellranger_count.slurm inspect
```

This writes:

```bash
config/detected_fastq_samples.tsv
```

## Step 2: Fill The Silenced-Gene Map

Edit:

```bash
nano config/samples.tsv
```

Replace `UNKNOWN` in the `silenced_gene` column with the true target gene for each sample. Leave it as `UNKNOWN` only if the design map is not available yet.

## Step 3: Submit Cell Ranger Count Jobs

Replace the transcriptome path with the real GRCh38 reference:

```bash
sbatch \
  --array=0-31 \
  --export=ALL,TRANSCRIPTOME=/path/to/refdata-gex-GRCh38-2020-A \
  scripts/run_cellranger_count.slurm
```

By default, `CREATE_BAM=true`, so BAM files are generated inside:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>/outs/
```

To skip BAM generation:

```bash
sbatch \
  --array=0-31 \
  --export=ALL,TRANSCRIPTOME=/path/to/refdata-gex-GRCh38-2020-A,CREATE_BAM=false \
  scripts/run_cellranger_count.slurm
```

## Step 4: Check Count Outputs

Example for one sample:

```bash
ls cellranger_out/HT29_1d_AJ066A/outs/filtered_feature_bc_matrix/
```

Expected files:

```bash
barcodes.tsv.gz
features.tsv.gz
matrix.mtx.gz
```

Also inspect:

```bash
cellranger_out/HT29_1d_AJ066A/outs/web_summary.html
```

## Step 5: Combine Cell Metadata

After all count jobs finish:

```bash
bash scripts/run_cellranger_count.slurm write-metadata
bash scripts/run_cellranger_count.slurm collect-metadata
```

This creates:

```bash
metadata/filtered_cell_silencing_annotation.tsv
```

To also write raw barcode metadata for all unfiltered barcodes/droplets, rerun count jobs or completed-output metadata generation with:

```bash
WRITE_RAW_BARCODE_METADATA=true bash scripts/run_cellranger_count.slurm write-metadata
METADATA_SCOPE=raw bash scripts/run_cellranger_count.slurm collect-metadata
```

## Step 6: Generate Final 1d And 4d Matrices

Cell Ranger `aggr` combines per-sample `molecule_info.h5` files into final matrices. The script uses `AGGR_NORMALIZE=none` by default so UMI counts are not downsample-normalized.

The default preprocessed-data directory is:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK
```

Aggregate all 1d samples:

```bash
sbatch \
  --export=ALL,AGGR_SET=1d \
  scripts/run_cellranger_count.slurm aggr
```

Aggregate all 4d samples:

```bash
sbatch \
  --export=ALL,AGGR_SET=4d \
  scripts/run_cellranger_count.slurm aggr
```

The final aggregated gene x cell UMI matrices are:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/filtered_feature_bc_matrix/
```

Project-side symlinks are also created under:

```bash
cellranger_aggr/
```

So the same matrices can also be reached as:

```bash
cellranger_aggr/HT29_1d/outs/filtered_feature_bc_matrix/
cellranger_aggr/HT29_4d/outs/filtered_feature_bc_matrix/
```

The script also attempts to write aggregate-level cell annotations:

```bash
metadata/HT29_1d.filtered_cell_silencing_annotation.tsv
metadata/HT29_4d.filtered_cell_silencing_annotation.tsv
```

## Notes

- `filtered_feature_bc_matrix` is the gene x called-cell UMI matrix usually used for downstream analysis.
- `raw_feature_bc_matrix`, `molecule_info.h5`, and BAM preserve more of the raw Cell Ranger information.
- Cell Ranger cannot infer a silenced gene per cell from gene-expression counts alone. That annotation must come from the experiment design or a feature-barcode/TReK reference.
- The existing GEO-upload matrices in the processed-data directory are useful references, but the current workflow regenerates matrices from FASTQs.
