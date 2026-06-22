# HT29 TReK Raw Data Preprocessing

This section preprocesses the HT29 TReK single-cell RNA-seq FASTQs into
aggregated gene x cell UMI matrices and attaches per-cell silenced-gene
assignments from the original legacy barcode-assignment objects.

The current workflow is intentionally narrow:

1. Run `cellranger count` in Gene Expression mode for all HT29 1d and 4d FASTQ
   GEX libraries listed in `preprocessing/config/samples.tsv`.
2. Run `cellranger aggr` separately for `HT29_1d` and `HT29_4d`.
3. Map legacy `HT29_*_BCassignment.rda` cell-to-guide calls onto the aggregated
   Cell Ranger barcodes.

The repo no longer tries to infer guide assignments from the GEX FASTQs. The
available GEX FASTQs produced very low known-guide signal, while the legacy
`BCassignment.rda` files contain the missing cell-to-guide observation layer.

## Key Inputs

FASTQs:

```bash
/groups/ac2248_gp/shares/HT29_TReK_fastq
```

Cell Ranger transcriptome reference:

```bash
/groups/ac2248_gp/shares/sequencing_alignment/genomes/refdata-gex-GRCh38-2024-A
```

Sample manifest:

```bash
preprocessing/config/samples.tsv
```

The manifest currently includes 8 GEX libraries for `1d` and 7 GEX libraries
for `4d`. `HT29_4d_AJ065G` is excluded because
`AJ065G_S10_L002_R1_001.fastq.gz` is truncated in both the shared FASTQ root and
the archive copy checked during troubleshooting.

The legacy assignment files contain original barcode suffixes `-1` through `-8`.
Because `AJ065G` is excluded, the generated `4d` aggregate has only seven GEM
groups. `preprocessing/config/legacy_gem_groups.tsv` preserves the original A-H suffix mapping
so `AJ065H` still maps to legacy suffix `-8`, not the newly generated aggregate
suffix `-7`.

Guide feature reference:

```bash
preprocessing/config/TREK_HT29_Feature_ref_xt.csv
```

Legacy per-cell guide assignments:

```bash
preprocessing/r_scripts/HT29_1d_BCassignment.rda
preprocessing/r_scripts/HT29_4d_BCassignment.rda
```

Legacy GEM-group map:

```bash
preprocessing/config/legacy_gem_groups.tsv
```

`TREK_HT29_Feature_ref_xt.csv` defines the guide library: guide IDs, guide
names, feature type, expected read pattern, and 20 bp guide sequence. It does
not say which cell received which guide.

`HT29_*_BCassignment.rda` adds the missing per-cell layer:

```text
cell barcode -> detected guide(s)
```

The mapper uses the CSV to convert legacy guide names such as `MED1-1` into
feature IDs such as `TREK_HT29_*` and silenced genes such as `MED1`.

## Validate Inputs

Validate the feature reference:

```bash
python3 preprocessing/scripts/validate_feature_reference.py preprocessing/config/TREK_HT29_Feature_ref_xt.csv
```

Optional FASTQ integrity check:

```bash
sbatch preprocessing/scripts/check_fastq_integrity.slurm
```

Optional FASTQ inventory:

```bash
bash preprocessing/scripts/run_cellranger_count.slurm inspect
```

## Run Full Preprocessing

From the repo root on the cluster:

```bash
cd /groups/ac2248_gp/pd2853/projects/HT29_TReK
bash preprocessing/scripts/submit_full_preprocessing.sh
```

This submits the Slurm dependency chain:

```text
Cell Ranger count array
  -> Cell Ranger aggr HT29_1d
      -> map HT29_1d legacy BC assignments
  -> Cell Ranger aggr HT29_4d
      -> map HT29_4d legacy BC assignments
```

Useful overrides:

```bash
OUT_DIR=/groups/ac2248_gp/pd2853/data/HT29_TReK bash preprocessing/scripts/submit_full_preprocessing.sh
CELLRANGER_RUN_ROOT=/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp bash preprocessing/scripts/submit_full_preprocessing.sh
CREATE_BAM=true bash preprocessing/scripts/submit_full_preprocessing.sh
CLEAN_LOGS=false bash preprocessing/scripts/submit_full_preprocessing.sh
PARTITION=<slurm_partition> bash preprocessing/scripts/submit_full_preprocessing.sh
ACCOUNT=<slurm_account> bash preprocessing/scripts/submit_full_preprocessing.sh
QOS=<slurm_qos> bash preprocessing/scripts/submit_full_preprocessing.sh
```

By default, `CREATE_BAM=false` and `CLEAN_LOGS=true`.

## Outputs

Per-sample Cell Ranger count outputs:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>/outs/
```

Project-side symlinks:

```bash
preprocessing/cellranger_out/<cellranger_id>
```

Aggregated gene x cell UMI matrices:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/count/filtered_feature_bc_matrix/
```

Cell Ranger 9 writes aggr matrices under `outs/count/filtered_feature_bc_matrix`.
The mapper also accepts the older `outs/filtered_feature_bc_matrix` layout.

Legacy guide assignment tables:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignments.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignments.tsv
```

Legacy guide assignment summaries:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignment_summary.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignment_summary.tsv
```

Assignment statuses:

- `SINGLET`: exactly one legacy guide assigned; `legacy_silenced_gene` is usable.
- `MULTIPLE_GUIDES`: more than one legacy guide assigned; keep the full guide
  list and avoid forcing one silenced gene.
- `UNASSIGNED`: the legacy object has the barcode but no guide assignment.
- `LEGACY_MISSING`: the Cell Ranger matrix barcode is absent from the legacy
  object.

Important summary metrics:

- `matrix_cells`: cells in the generated aggregate matrix.
- `legacy_assignment_cells`: barcodes stored in the legacy RDA.
- `matrix_cells_with_legacy_assignment`: matrix cells found in the legacy RDA.
- `mapping_mode`: `legacy_gem_map` when Cell Ranger aggregate suffixes are
  translated back to original legacy GEM groups.
- `legacy_singlet_feature_ref_missing`: legacy singlet guides not present in the
  feature-reference CSV; this should be `0`.

## Manual Commands

Run all Cell Ranger count jobs:

```bash
sbatch --array=0-14 preprocessing/scripts/run_cellranger_count.slurm
```

Aggregate one timepoint:

```bash
sbatch --export=ALL,AGGR_SET=1d preprocessing/scripts/run_cellranger_count.slurm aggr
sbatch --export=ALL,AGGR_SET=4d preprocessing/scripts/run_cellranger_count.slurm aggr
```

Map one legacy assignment file:

```bash
sbatch \
  --export=ALL,PROJECT_DIR=$PWD,TIMEPOINT=1d,OUT_DIR=/groups/ac2248_gp/pd2853/data/HT29_TReK \
  preprocessing/scripts/map_legacy_bc_assignments.slurm
```

The mapping wrapper defaults to:

```bash
preprocessing/r_scripts/HT29_1d_BCassignment.rda
preprocessing/r_scripts/HT29_4d_BCassignment.rda
```

Pass `BC_RDA=/path/to/file.rda` to override.

## BAM Files

BAM stands for Binary Alignment/Map. It is the compressed binary form of a SAM
alignment file and stores read-level alignment records: where each read mapped,
alignment quality, flags, and tags such as cell barcodes and UMIs.

BAM files are not required for the gene x cell UMI matrices, `cellranger aggr`,
or legacy guide assignment mapping. The default workflow sets:

```bash
CREATE_BAM=false
```

BAMs are useful only if read-level inspection is needed later, for example in
IGV or custom alignment debugging. They are large, so keep them off unless they
are truly needed.

## Cleaning Runs

The per-sample Cell Ranger directories under:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp
```

are still required between `cellranger count` and `cellranger aggr`, because
aggr needs each sample's `outs/molecule_info.h5`.

After failed count jobs, or after the aggregate matrices and legacy assignment
tables have been written, preview cleanup:

```bash
bash preprocessing/scripts/cleanup_failed_cellranger_runs.sh
```

Remove manifest sample folders:

```bash
bash preprocessing/scripts/cleanup_failed_cellranger_runs.sh --yes
```

## Repository Layout

```bash
HT29_TReK/
  README.md
  preprocessing/
    README.md
    config/
      samples.tsv
      TREK_HT29_Feature_ref_xt.csv
      legacy_gem_groups.tsv
    r_scripts/
      HT29_1d_BCassignment.rda
      HT29_4d_BCassignment.rda
    scripts/
      run_cellranger_count.slurm
      submit_full_preprocessing.sh
      map_legacy_bc_assignments.py
      map_legacy_bc_assignments.slurm
      validate_feature_reference.py
      check_fastq_integrity.slurm
      cleanup_failed_cellranger_runs.sh
```

## Notes

- `run_cellranger_count.slurm` defaults to Cell Ranger module
  `cellranger/9.0.0`.
- The Cell Ranger count path is Gene Expression only.
- Guide assignments come from `HT29_*_BCassignment.rda`, not from FASTQ-derived
  guide matching.
- Generated Cell Ranger symlinks, aggr CSVs, metadata, and integrity-check
  outputs are ignored by git.
