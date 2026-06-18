# HT29_TReK

This repo preprocesses the HT29 TReK FASTQs with Cell Ranger using a checked-in
CRISPR Guide Capture feature reference. The default workflow does not load
archived R objects or `.rda` files, but optional diagnostic scripts can compare
new outputs against legacy preprocessing objects when those files are available.

The default workflow is:

1. Validate the HT29 CRISPR Guide Capture feature reference CSV.
2. Run `cellranger count` for all 32 FASTQ samples in Gene Expression mode.
3. Count TREK guide UMIs directly from FASTQ read pairs using the feature-reference
   pattern, R1 cell barcodes, and R1 UMIs.
4. Run `cellranger aggr` separately for `1d` and `4d`.
5. Map per-sample guide assignments onto the aggregated Cell Ranger barcodes.

CRISPR Guide Capture counting is optional and must be enabled only when separate
CRISPR Guide Capture FASTQs, or valid prebuilt Cell Ranger Libraries CSVs, are
available.

## Metadata Assessment

The feature reference is:

```bash
config/TREK_HT29_Feature_ref_xt.csv
```

It has the columns required by Cell Ranger Feature Barcode analysis:

```text
id,name,feature_type,read,pattern,sequence
```

Validation summary:

- 3,051 CRISPR Guide Capture features.
- 1,008 target-name groups after removing the trailing guide number.
- No blank `id`, `name`, `feature_type`, `read`, `pattern`, or `sequence` values.
- Unique `id`, `name`, and `sequence` values.
- All guide sequences are 20 bp A/C/G/T/N strings.
- All rows use `read=R2`.
- All rows use `pattern=AAGCAGTGGTATCAACGCAGAGTACATGGGG(BC)GTTT`.

This CSV is sufficient to identify and count TReK guide features in a new Cell
Ranger run. The old `.rda` files also contained already-computed PolII/PolIII
count matrices and cell barcode assignments; those are analysis outputs, not
metadata. This repo now recomputes guide counts from FASTQs instead of reusing
those archived outputs.

The only additional non-RDA inputs still required for the Gene Expression matrix
are the FASTQs, transcriptome reference, and the sample layout in
`config/samples.tsv`.

The CRISPR guide metadata CSV is enough to define guide features, but it is not
enough by itself to assign silenced genes to cells. Cell-level silencing
assignments require guide observations from one of these data sources:

- TREK guide sequences embedded in the existing FASTQ read pairs. This repo tries
  this by default with `COUNT_GUIDES_FROM_FASTQS=true`.
- Separate CRISPR Guide Capture FASTQs that can be counted by Cell Ranger.
- Valid prebuilt Cell Ranger Libraries CSVs pointing to distinct GEX and CRISPR
  FASTQ entries.
- An external cell-to-guide assignment table from another trusted analysis.

## Legacy Barcode Assignment Remapping

When a legacy `HT29_*_BCassignment.rda` file is available, map its
cell-to-guide assignments onto a generated Cell Ranger matrix before deciding
whether to use those assignments downstream. For example, to compare the
`HT29_1d` legacy assignments against the smoke-test matrix and the current
FASTQ-derived assignment table:

```bash
python3 scripts/map_legacy_bc_assignments.py \
  --bc-rda r_scripts/HT29_1d_BCassignment.rda \
  --matrix-dir /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_1d/outs/count/filtered_feature_bc_matrix \
  --feature-ref config/TREK_HT29_Feature_ref_xt.csv \
  --existing-assignments /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_1d/HT29_1d_crispr_guide_assignments.tsv \
  --output /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_1d/HT29_1d_legacy_bc_assignment_map.tsv \
  --summary-output /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_1d/HT29_1d_legacy_bc_assignment_map_summary.tsv \
  --output-id HT29_1d \
  --timepoint 1d
```

The output maps every matrix barcode to one of:

- `SINGLET`: exactly one legacy guide assigned; `legacy_silenced_gene` is usable.
- `MULTIPLE_GUIDES`: more than one legacy guide detected; keep the full guide
  list and avoid forcing a single silenced gene.
- `UNASSIGNED`: the legacy object has the barcode but no detected guide.
- `LEGACY_MISSING`: the generated matrix barcode is absent from the legacy
  object.

The summary reports barcode overlap and, when `--existing-assignments` is
provided, how many cells are rescued from non-singlet current calls to legacy
singlets under `comparison_legacy_rescues_singlet`.

Direct barcode matching assumes the generated matrix barcode suffixes, such as
`-1` and `-2`, correspond to the same original library/GEM-group order as the
legacy preprocessing. Check `matrix_cells_with_legacy_assignment` before using
the remapped table as a biological assignment source.

## Inputs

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
config/samples.tsv
```

The manifest contains 32 count jobs:

- `1d`: `AJ066A-H` and `AJ066FA-FH`
- `4d`: `AJ065A-H` and `AJ065FA-FH`
- Each sample has lanes `002-004` and reads `I1/R1/R2`.

## Validate Metadata

From the repo root:

```bash
python3 scripts/validate_feature_reference.py config/TREK_HT29_Feature_ref_xt.csv
```

Expected result:

```text
OK: config/TREK_HT29_Feature_ref_xt.csv
features: 3051
target_name_groups: 1008
```

## Run The Full Workflow

From the repo root on the HPC cluster:

```bash
bash scripts/submit_full_preprocessing.sh
```

This submits the jobs with Slurm dependencies:

```text
Cell Ranger count array -> FASTQ guide count array
                        -> 1d/4d Cell Ranger aggr
                        -> FASTQ-derived guide assignment combine
```

BAM generation is off by default through `CREATE_BAM=false`, which keeps the
workflow focused on the gene x cell UMI matrix while saving substantial disk
space.

Useful overrides:

```bash
CREATE_BAM=true bash scripts/submit_full_preprocessing.sh
ENABLE_FEATURE_BARCODES=true bash scripts/submit_full_preprocessing.sh
COUNT_GUIDES_FROM_FASTQS=false bash scripts/submit_full_preprocessing.sh
CLEAN_LOGS=false bash scripts/submit_full_preprocessing.sh
OUT_DIR=/groups/ac2248_gp/pd2853/data/HT29_TReK bash scripts/submit_full_preprocessing.sh
FEATURE_REF=/path/to/feature_ref.csv bash scripts/submit_full_preprocessing.sh
MIN_CRISPR_UMIS=2 MIN_CRISPR_RATIO=1.5 bash scripts/submit_full_preprocessing.sh
PARTITION=<slurm_partition> bash scripts/submit_full_preprocessing.sh
ACCOUNT=<slurm_account> bash scripts/submit_full_preprocessing.sh
QOS=<slurm_qos> bash scripts/submit_full_preprocessing.sh
```

By default, `submit_full_preprocessing.sh` removes and recreates the project
`logs/` directory before submitting a new run. Use `CLEAN_LOGS=false` to keep
existing logs during debugging.

Use either `ENABLE_FEATURE_BARCODES=true` or `COUNT_GUIDES_FROM_FASTQS=true`,
not both, because both paths write guide assignment tables with the same final
filenames.

## Smoke Test

Before running the full dataset, run a two-sample smoke test: one `1d` sample
and one `4d` sample from `config/samples_smoke.tsv`.

```bash
bash scripts/submit_smoke_test.sh
```

The smoke test writes to separate roots so it does not collide with the full
run:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp_smoke
/groups/ac2248_gp/pd2853/data/HT29_TReK_smoke
```

Check Slurm logs:

```bash
tail -n 80 logs/*.err
tail -n 80 logs/*.out
```

Check smoke-test outputs:

```bash
ls /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_1d/outs/count/filtered_feature_bc_matrix/
ls /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_4d/outs/count/filtered_feature_bc_matrix/
cat /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_1d/HT29_1d_crispr_guide_assignment_summary.tsv
cat /groups/ac2248_gp/pd2853/data/HT29_TReK_smoke/HT29_4d/HT29_4d_crispr_guide_assignment_summary.tsv
```

If the smoke test succeeds, clean failed or no-longer-needed smoke run folders
when you are done:

```bash
CELLRANGER_RUN_ROOT=/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp_smoke bash scripts/cleanup_failed_cellranger_runs.sh --yes
```

If Slurm reports an invalid partition, list available partitions with:

```bash
sinfo -s
```

Then rerun with the correct partition:

```bash
PARTITION=<slurm_partition> bash scripts/submit_full_preprocessing.sh
```

## Manual Workflow

Count all samples:

```bash
sbatch --array=0-31 scripts/run_cellranger_count.slurm
```

When `ENABLE_FEATURE_BARCODES=true`, rows with `libraries_csv=AUTO` write
per-sample Libraries CSVs under:

```bash
config/libraries/
```

Do not enable Feature Barcode mode while `crispr_fastq_dir` and
`crispr_fastq_sample` are `SAME_AS_GEX`; Cell Ranger rejects duplicate Libraries
CSV entries with the same FASTQ path and sample name.

Aggregate each timepoint:

```bash
sbatch --export=ALL,AGGR_SET=1d scripts/run_cellranger_count.slurm aggr
sbatch --export=ALL,AGGR_SET=4d scripts/run_cellranger_count.slurm aggr
```

The aggr input CSV is generated automatically in `config/` with the Cell
Ranger 9 `sample_id,molecule_h5` header. If aggr exits with
`The column 'library_id' is deprecated`, rerun with the current scripts after
removing the failed aggr pipestance folder for that timepoint.

If Feature Barcode mode was enabled and the aggregate matrices contain CRISPR
Guide Capture features, call cell-level CRISPR guide assignments after
aggregates finish:

```bash
sbatch scripts/assign_crispr_guides.slurm
```

Run one timepoint only:

```bash
sbatch --export=ALL,TIMEPOINT=1d scripts/assign_crispr_guides.slurm
sbatch --export=ALL,TIMEPOINT=4d scripts/assign_crispr_guides.slurm
```

If using the default FASTQ-derived guide assignment path manually, run the guide
counter after `cellranger count` and combine after `cellranger aggr`:

```bash
sbatch --array=0-31 scripts/count_trek_guides_from_fastqs.slurm count
sbatch scripts/count_trek_guides_from_fastqs.slurm combine
```

## Outputs

Per-sample Cell Ranger outputs:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>/outs/
```

BAM files are present only when the workflow is run with `CREATE_BAM=true`.

Project-side symlinks:

```bash
cellranger_out/<cellranger_id> -> /groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>
```

Aggregated Cell Ranger feature-barcode matrices:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/count/filtered_feature_bc_matrix/
```

Cell Ranger 9 writes `cellranger aggr` count matrices under `outs/count/`.
The scripts also accept the older `outs/filtered_feature_bc_matrix/` layout.
Cell Ranger 9 may also omit `gem_group` from `outs/aggregation.csv`; in that
case the guide-assignment combine step maps aggregate barcode suffixes to
samples by the row order of the aggr CSV.

In the default Gene Expression-only run, these matrices contain:

```text
Gene Expression
```

When `ENABLE_FEATURE_BARCODES=true` and valid CRISPR FASTQs are configured, the
matrices contain both:

```text
Gene Expression
CRISPR Guide Capture
```

Cell-level guide assignment tables, written after either the default
FASTQ-derived guide assignment path or a successful Feature Barcode run:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_crispr_guide_assignments.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_crispr_guide_assignments.tsv
```

Guide assignment summaries, written after either guide-assignment path:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_crispr_guide_assignment_summary.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_crispr_guide_assignment_summary.tsv
```

The FASTQ-derived guide counter also writes per-sample diagnostics under:

```bash
/groups/ac2248_gp/pd2853/data/HT29_TReK/trek_guide_assignments/per_sample/
```

Files ending in `_unknown_guide_sequences.tsv` list the most common 20 bp
sequences that matched the expected guide-capture prefix/suffix but did not
match the feature-reference guide list. They also report whether the reverse
complement would match a known guide.

To compare those unknown sequences to the nearest known guide in the feature
reference:

```bash
python3 scripts/annotate_unknown_guides.py \
  --feature-ref config/TREK_HT29_Feature_ref_xt.csv \
  --unknown-guides /path/to/HT29_1d_AJ066A_unknown_guide_sequences.tsv \
  --output /path/to/HT29_1d_AJ066A_unknown_guide_sequences.annotated.tsv
```

Assignment status values:

- `SINGLET`: one dominant guide passes thresholds.
- `UNASSIGNED`: no CRISPR guide UMIs.
- `LOW_COUNT`: top guide is below `MIN_CRISPR_UMIS`.
- `MULTIPLE_TOP`: two or more guides tie for top count.
- `AMBIGUOUS`: top guide does not pass `MIN_CRISPR_RATIO` versus the runner-up.

## BAM Files

BAM stands for Binary Alignment/Map. It is the compressed binary form of a SAM
alignment file and stores read-level alignment records: where each read mapped
on the reference genome, alignment quality, flags, and tags such as cell
barcodes and UMIs.

BAM files are not required to produce the gene x cell UMI count matrix, the
Cell Ranger feature-barcode matrix, `cellranger aggr` results, or the
cell-level CRISPR guide assignment tables in this repo. Cell Ranger can compute
those outputs while `--create-bam=false`.

BAM files are useful when read-level evidence matters:

- Inspecting alignments in genome browsers such as IGV.
- Debugging mapping, intronic/exonic assignment, strand, or reference issues.
- Running custom read-level analyses outside Cell Ranger.
- Supporting downstream tools that require aligned reads rather than UMI count
  matrices.

For this project goal, BAMs are optional and usually not worth the disk cost.
If read-level inspection becomes necessary later, rerun the relevant
`cellranger count` jobs with:

```bash
CREATE_BAM=true bash scripts/submit_full_preprocessing.sh
```

## Cleaning Cell Ranger Runs

The per-sample directories under:

```bash
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp
```

are not just BAM storage. Even with `CREATE_BAM=false`, Cell Ranger writes its
per-sample pipestance and outputs there, including `molecule_info.h5`,
`filtered_feature_bc_matrix/`, `raw_feature_bc_matrix/`, logs, and run metadata.

Do not remove those folders between `cellranger count` and downstream jobs:

- `cellranger aggr` needs each sample's `outs/molecule_info.h5`.
- The FASTQ-derived guide assignment path needs each sample's
  `outs/filtered_feature_bc_matrix/barcodes.tsv.gz`.

It is safe to remove the per-sample folders after a failed preflight run, or
after the full workflow has successfully produced the aggregate matrices and
guide assignment tables in `OUT_DIR`.

Check what would be removed:

```bash
bash scripts/cleanup_failed_cellranger_runs.sh
```

Remove the manifest sample folders:

```bash
bash scripts/cleanup_failed_cellranger_runs.sh --yes
```

## Repository Layout

```bash
HT29_TReK/
  README.md
  config/
    samples.tsv
    TREK_HT29_Feature_ref_xt.csv
  scripts/
    run_cellranger_count.slurm
    submit_full_preprocessing.sh
    cleanup_failed_cellranger_runs.sh
    submit_smoke_test.sh
    assign_crispr_guides.py
    assign_crispr_guides.slurm
    map_legacy_bc_assignments.py
    validate_feature_reference.py
    check_fastq_integrity.slurm
  results/
    initial_inventory/
```

## Notes

- `run_cellranger_count.slurm` defaults to Cell Ranger module
  `cellranger/9.0.0`.
- BAM output is disabled by default with `CREATE_BAM=false`.
- Feature Barcode output is disabled by default with
  `ENABLE_FEATURE_BARCODES=false`.
- FASTQ-derived guide assignment is enabled by default with
  `COUNT_GUIDES_FROM_FASTQS=true`.
- When Feature Barcode output is enabled, the feature reference is used directly
  by Cell Ranger through `--feature-ref`.
- For GEX + CRISPR runs, Cell Ranger uses `--libraries`; this repo generates
  those files from `config/samples.tsv` when `libraries_csv=AUTO`.
- No archived `HT29_*_PreProcess.rda` or `HT29_*_BCassignment.rda` inputs are
  used by the default workflow. Use `scripts/map_legacy_bc_assignments.py` only
  when intentionally auditing or reusing legacy cell-to-guide assignments.
