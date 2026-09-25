# HT29 TReK Raw Data Preprocessing

## New: feature counting against salvaged GEX cells

The feature workflow generates **guide x cell UMI counts**, translates NXT cell
barcodes to TRU identities, and runs Fishash separately per library. It does not
rerun GEX alignment or replace legacy guide calls.
The historical GEX workflow is documented below and is not the entry point for
this feature-counting workflow.

### Storage and sample identity

Explicitly selected dataset: `HT29_TReK_AJ065G_salvaged`, because it contains
the current expression cells, including the salvaged 4d G batch.

```text
PROJECT_ROOT=/groups/ac2248_gp/pd2853/projects/HT29_TReK
DATA_ROOT=/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged
FEATURE_FASTQ_ROOT=/groups/ac2248_gp/pd2853/data/HT29_TReK_features_fastq
```

Keep the existing dataset intact. New counts go in
`DATA_ROOT/guide_assignment/feature_counts_v2_nxt_tru/<timepoint>/<feature_sample>/`.
Fishash calls use `DATA_ROOT/guide_assignment/fishash_v1/<timepoint>/<feature_sample>/`.
The earlier `feature_counts_v1` unmodified-barcode baseline is not used by Fishash. Changed counting
parameters require a new versioned output directory; existing outputs are never
overwritten. Existing expression objects and legacy assignments remain the
comparison baseline.

`config/feature_samples.tsv` describes **16 feature libraries**: FA-FH for
AJ066 (1d) and AJ065 (4d). It is separate from the historical 15-library GEX
`samples.tsv`. AJ065F pairs with AJ065FF; AJ065G pairs with AJ065FG and has GEX
provenance `AJ065G_salvaged_L002_L003_L004`. These are two sequencing libraries
from the same captured cells, not additional GEM groups.

The counter reads each existing `HT29_<timepoint>/outs/aggregation.csv` and
aggregate `filtered_feature_bc_matrix/barcodes.tsv[.gz]`, including the Cell
Ranger 9 `outs/count/` layout. It uses the actual aggregate GEM mapping, not
legacy or alphabetical suffix assumptions. Aggregate `sample_id`/`library_id`
must contain the GEX token (e.g. AJ065G), and G's entry or molecule path must
explicitly contain `salvaged`, or supply `SALVAGE_INVOCATION` pointing to the
original Cell Ranger `_invocation`. The invocation must identify the same
aggregate sample and the expected salvaged GEX FASTQ directory. Its path, SHA256
and read path are recorded in count provenance; it is parsed, never executed.
This supports archived runs that retained their original sample names.

For the verified archived AJ065G run, retry only failed counting index 14:

```bash
conda activate ht29_trek
export UMI_LENGTH=12
export SALVAGE_INVOCATION=/ifs/archive/c2b2/ac_lab/pd2853/HT29_TReK_cellranger_runs_tmp/HT29_4d_AJ065G/_invocation
FEATURE_STAGE=count FEATURE_ARRAY=14 bash preprocessing/scripts/submit_feature_preprocessing.sh
```

After that job completes successfully, run the remaining Fishash libraries
without recounting (index 8 is the completed pilot):

```bash
FEATURE_STAGE=fishash FEATURE_ARRAY=0-7,9-15 bash preprocessing/scripts/submit_feature_preprocessing.sh
```

All available AJ065FG feature lanes are checked independently. Corruption of
the original GEX lane does not imply corruption of the paired feature lane.
The scripts neither read the damaged GEX FASTQ nor recreate the salvage step.

The supplied server inventory (2026-09-25) has this nested layout:

```text
HT29_TReK_features_fastq/
  1d/AJ066FA/ ... 1d/AJ066FH/
  4d/AJ065FA/ ... 4d/AJ065FH/
```

Each sample has lanes L002, L003 and L004, with R1, R2 and I1 files per lane:
144 files total. The counter discovers **48 R1/R2 pairs (96 files)** and ignores
the 48 I1 files, which are sample-index reads from already demultiplexed libraries.
The differing `_S<number>` values do not affect sample pairing. Lane reads are
pooled within each library before UMI deduplication. This layout is covered by a
synthetic inventory test; file contents and integrity still require HPC checks.

### Counting method

1. Discover paired compressed FASTQs recursively under `1d/` and `4d/`, using
   exact sample tokens. Expected naming:
   `AJ065FA[_S<number>]_L<number>_R1_<chunk>.fastq.gz` and corresponding R2
   (`.fq.gz` also accepted). Duplicate basenames or missing mates cause failure.
2. Extract the cell barcode and UMI from R1. Defaults are barcode `[0,16)` and
   UMI start 16, but **UMI length must be supplied after chemistry verification**.
3. Match literal forward R2 flanks and guide sequences from the feature CSV
   (3,051 entries). Reject unknown guides and multiple pattern occurrences.
4. Translate R1 cell barcodes using column 1 -> column 2 of the installed
   `3M-february-2018_NXT.txt.gz` table, then retain exact paired GEX cell matches.
   Unmapped barcodes are rejected, with no identity fallback. Keep all GEX cells,
   including columns with zero guide counts, and all guide rows/control IDs.
5. Pool lanes before UMI-tools directional deduplication (distance 1), within
   each library/cell/guide. No guide-count threshold is applied. `unique` is an
   explicit sensitivity option, not the default.

**This is an exact-match extraction baseline, not a reproduction of Cell
Ranger's error correction or the original caller.** Cell-barcode and guide
mismatches are rejected, not corrected; flanking errors, truncated patterns or
reverse orientation will lower recovery. There is no quality-score correction.
UMI-tools corrects UMI errors only. Validate the pilot's recovery before scaling
or interpreting counts; low recovery requires revisiting extraction.

This processes the F libraries only. It does not establish that both historical
guide-detection channels are represented or reproduce channel consolidation.

### Chemistry and inspection

Check the original feature-library preparation record or sequencing-core sample
sheet. The paired GEX `web_summary.html` chemistry field is corroborating evidence,
not proof of a custom feature layout. Standard 3' v2 and v3 commonly use 10- and
12-base UMIs, respectively; read length alone cannot distinguish them reliably.
Inspection reports R1/R2 lengths, R2 pattern offsets, known-guide reads and GEX
barcode overlap without choosing a UMI length. It does not infer chemistry.

On the HPC, update the existing `ht29_trek` Conda environment. The root
`environment.yml` includes UMI-tools 1.1.6, R 4.5 and Fishash's R/Bioconductor
dependencies. No separate venv or R module is required. Updating may also resolve
new versions of existing unpinned packages; do not use `--prune` for this update.

```bash
cd /groups/ac2248_gp/pd2853/projects/HT29_TReK
conda env update -n ht29_trek -f environment.yml
conda activate ht29_trek
export PYTHON="$CONDA_PREFIX/bin/python"
export RSCRIPT="$CONDA_PREFIX/bin/Rscript"
"$PYTHON" -c 'from umi_tools import UMIClusterer; print("UMI-tools OK")'
"$RSCRIPT" -e 'print(getRversion())'
python preprocessing/scripts/validate_feature_reference.py preprocessing/config/TREK_HT29_Feature_ref_xt.csv
python preprocessing/scripts/count_feature_barcodes.py inspect --library AJ065FA
```

Omit `--library` to inspect all 16. Inspection samples up to 100,000 pairs per
lane/chunk pair and prints JSON with files, aggregate identity, reference hash,
parameters and QC. It writes no matrices. Full counting validates record
structure, read-ID synchronization and gzip integrity to EOF; sampled inspection
does not prove whole-file integrity.

Conda provides the compiled UMI-tools package; the pip requirements file remains
available for independently managed Python environments.

### Submit a pilot, then the remaining libraries

#### Diagnose low barcode overlap before counting

The first AJ065FA server inspection found 22.65% known-guide reads but only
0.95% exact matches between R1 bases 1-16 and the paired GEX cell barcodes.
This was resolved by barcode translation (see below), not by changing read orientation.
The following diagnostics remain available for troubleshooting other libraries.

Run the read-only diagnostic (Python standard library only, no UMI length needed):

```bash
python preprocessing/scripts/diagnose_feature_barcodes.py --library AJ065FA
```

It samples 10,000 pairs per lane/chunk and prints a compact terminal report.
Add `--json` for all library comparisons and complete per-cycle counts. Compare lanes
separately. It scans R1 and R2 barcode windows at zero-based offsets 0-40 in
forward and reverse-complement orientation against every GEX library in both
timepoints of the selected salvaged dataset. Reverse-complement offsets refer
to the window in the original read, not the start of the reversed whole read.
Use `--max-offset 134` to examine all 16-base windows in a 150-base read if the
initial scan is inconclusive. Top matches include distinct cell-barcode counts
and the number of pairs also carrying a known guide in forward R2.

The report also contains per-cycle base counts (first 60 bases), guide-pattern
checks in both reads/orientations, and baseline R1-offset-0 exact, unique
one-N/substitution candidate, ambiguous-candidate and unmatched counts per GEX
library. **Candidate recovery is not applied correction.** Barcodes shared
across libraries contribute to multiple library rows, so these are not mutually
exclusive sample assignments. Different library sizes and GEX cell selection
also affect overlap. No layout or chemistry is automatically selected.

Look for a coherent offset/orientation peak spanning many distinct cells,
concentration in the intended GEX library, reproducibility across lanes, and
joint guide/barcode evidence. A high first-cycle N frequency with unique
candidate recovery supports investigating first-cycle read quality, not simply
dropping that base. Resolving the layout does not by itself establish UMI length.
No expression matrices, FASTQs, guide reference or counting parameters are modified.

AJ065FA's follow-up diagnostic found 252 exact baseline AJ065A barcode matches
but no known-guide pairs among them, despite 6,983 guide-positive pairs across
three 10,000-pair samples. Ns were rare (0.03-0.06% of baseline barcodes).
The next check ranks layouts specifically by joint guide/barcode matches,
reports distinct cells supporting those matches, and prints two guide-positive
R1/R2 examples per lane. Run the updated script across the entire 150-base read:

```bash
python preprocessing/scripts/diagnose_feature_barcodes.py --library AJ065FA --max-offset 134
```

Both forward and reverse-complement barcode windows are tested. The joint
ranking uses known guides in forward R2; it does not change counting orientation
or infer a new library pairing. `--examples 0` suppresses sequence examples.

#### Check v3 feature-to-GEX barcode translation

Recovered 1d and 4d aggregate web summaries report Cell Ranger 9.0.0 and
`Single Cell 3' v3 (polyA)` for all eight GEX libraries at each timepoint.
This confirms GEX chemistry, not the feature-library chemistry. Cell Ranger's
[chemistry definitions](https://github.com/10XGenomics/cellranger/blob/main/lib/python/cellranger/chemistry_defs.json)
use a separate NXT barcode list with translation for v3 CS1 feature capture.
The earlier exact-match diagnostics did not account for this representation
change, so their low overlap does not establish that these libraries are unusable.

The server installation contains:

```text
/apps/ohpc/pub/apps/cellranger/9.0.0/lib/python/cellranger/barcodes/3M-february-2018_TRU.txt.gz
/apps/ohpc/pub/apps/cellranger/9.0.0/lib/python/cellranger/barcodes/translation/3M-february-2018_NXT.txt.gz
```

Run a targeted read-only comparison using these paths (default arguments):

```bash
python preprocessing/scripts/diagnose_barcode_translation.py --library AJ065FA
```

This uses the first 16 bases of forward R1 and the same first 10,000 pairs per
lane as the previous diagnostic. It compares untranslated, column-1-to-column-2,
and reverse-column mappings, independently of the guide-reference sequences.
It checks resulting sequences against the TRU whitelist and existing GEX cells
in both timepoints, retaining joint guide/cell counts and distinct matched cells.
The table is streamed once and only mappings relevant to sampled barcodes are
retained; the full whitelist is also streamed, avoiding millions of stored keys.
The diagnostic performs no fuzzy correction, reverse-complement operation, UMI inference,
or file modification. Unmapped inputs stay unmatched rather than
silently falling back to the raw sequence. Shared cell barcodes can match more
than one library; inspect the intended-library enrichment across all lanes.

`--translation-table` and `--gex-whitelist` override installation paths;
`--json` includes all library comparisons and input file hashes. Compare mapping
direction, TRU membership, and joint matches before selecting a counting method.
AJ065FA recovered 2,299/2,415, 2,255/2,334 and 2,143/2,234 guide-positive
pairs in the intended AJ065A GEX cells across L002-L004: 95.9% combined,
versus zero joint matches without translation. This supports column 1 -> column 2,
now the counter default. Validate recovery for the remaining libraries too.
`--barcode-mode identity` is only for reproducing the old baseline, not Fishash input.

#### Counting after diagnostic validation

Activate the updated `ht29_trek` environment first. The local
Mac has R 4.0.5, so full Fishash execution cannot be validated there. Install the
pinned upstream Fishash commit once in the Conda R library. Conda's YAML does not
run arbitrary R installation commands, so this one-time step is still required:

```bash
"$RSCRIPT" -e 'remotes::install_github("jackkamm/fishash@9b6eabc11632bc250a5d88f76a6e428b57793386", lib=file.path(Sys.getenv("CONDA_PREFIX"), "lib", "R", "library"), dependencies=FALSE, upgrade="never", build_vignettes=FALSE)'
"$RSCRIPT" preprocessing/scripts/run_fishash.R --check
```

The launcher checks R, dependencies and the installed Fishash commit before
submitting any jobs. `RSCRIPT` can select the HPC Rscript executable. Do not use
the old GEX submission script for this workflow.

The v3 GEX reports and translated barcode recovery support a standard v3 feature
layout: R1 bases 1-16 cell barcode, 17-28 UMI. **12-base UMI length remains an
explicit library-layout assumption**, not something established by 150-base read
length or the translation test. Confirm with the library preparation record before
treating pilot assignments as final. It is not silently selected by the code.

```bash
# Row index 8 is AJ065FA in the checked-in manifest.
export UMI_LENGTH=12
Rscript preprocessing/scripts/run_fishash.R --check
FEATURE_ARRAY=8 bash preprocessing/scripts/submit_feature_preprocessing.sh

# After validating the pilot, submit the other 15 libraries.
FEATURE_ARRAY=0-7,9-15 bash preprocessing/scripts/submit_feature_preprocessing.sh
```

Without `FEATURE_ARRAY`, all rows are submitted (currently `0-15`). Scheduler
options may be passed as arguments, e.g. `--partition=<name>`. Export overrides
only when needed: `DATA_ROOT`, `FEATURE_FASTQ_ROOT`, `FEATURE_OUTPUT_ROOT`,
`FEATURE_MANIFEST`, `BARCODE_START`, `BARCODE_LENGTH`, `UMI_START`, `UMI_METHOD`,
`BARCODE_TRANSLATION_TABLE`, `FISHASH_OUTPUT_ROOT`, `RSCRIPT`, and `PYTHON`.
The default submits a count array, then a Fishash array dependent on successful
completion of the entire count array. No GEX jobs are launched. Both job types
request one CPU, 16 GB and 24 hours; measure the pilot before scaling.
Use `FEATURE_STAGE=count` for counts only or `FEATURE_STAGE=fishash` to call
already completed counts without recounting. Failed outputs are not published;
successful outputs are never overwritten. Select only unfinished indices on retry.
If counting failed and canceled the dependent array, finish those counts with
`FEATURE_STAGE=count`, then submit `FEATURE_STAGE=fishash` for the original indices.

Each output contains `matrix.mtx.gz` (integer guide x cell counts),
`features.tsv.gz` (ID/name/type), `barcodes.tsv.gz` (existing aggregate barcodes),
and `provenance.json` (inputs, parameters, reference hash, UMI-tools version, QC).
Timepoint/library directories disambiguate cell identities. Counts are neither
normalized nor downsampled to GEX aggr depth. Temporary SQLite read counts live
under the output parent and may require substantial disk; they are removed after
successful counting. Only complete outputs are published.

Review guide/pattern recovery, barcode overlap, zero-count cells and guide depth
for every library. Fishash uses raw guide UMI counts, with explicit upstream
defaults: FDR 0.05, GS correction, minimum count 2, minimum fraction 0, up to
10 refits and exclusion of empty rows/columns from multiple-testing correction.
Zero-count GEX cells remain in the exported table as UNASSIGNED. Each library is
fit independently; no background is pooled across libraries or timepoints.
These are benchmark settings, not an established biological filtering rule.
Do not tune extraction toward a desired singlet percentage.

Each Fishash output has `assignments.tsv`, `status_counts.tsv`, and
`fishash_result.rds`. The table preserves timepoint, library, aggregate cell barcode,
guide IDs/names, total guide UMI depth and SINGLET/MULTIPLE_GUIDES/UNASSIGNED status.
MULTIPLE_GUIDES means multiple detected guides, not proof of a physical doublet.
The RDS preserves statistical assays, input hashes, count provenance, settings,
feature metadata and package/session versions. Join cells using timepoint and
aggregate barcode, never the barcode alone across timepoints.
No legacy RDA or expression object is replaced. Legacy concordance and downstream
adoption remain a subsequent analysis after pilot QC; no comparison is claimed yet.

Local synthetic checks: `python -m unittest discover -s preprocessing/tests -v`.
Export-only R check: `Rscript preprocessing/tests/test_fishash_export.R`.
The export test does not execute Fishash's statistical model. Real-data execution
and resource validation require the HPC pilot.

### Attach Fishash calls to the joined gene-count object

After all 16 Fishash libraries finish, reuse the existing joined legacy H5AD.
Do not rerun `generate_three_matrix_h5ads.py` just to attach Fishash: it only
creates legacy-labelled objects. From the repo root, on an allocated compute
node with enough RAM to load the existing object and disk for a second copy:

```bash
conda activate ht29_trek
python scripts/attach_fishash_assignments.py
```

The default dataset remains `HT29_TReK_AJ065G_salvaged`. Input and output are in
`DATA_ROOT/analysis/h5ad/`:

- Input: `HT29_TReK_AJ065G_salvaged_joined_matrix_with_legacy_assignments.h5ad`
- Output: `HT29_TReK_AJ065G_salvaged_joined_matrix_with_fishash_and_legacy_assignments.h5ad`

The script joins on `(timepoint, barcode)`, preserving the expression matrix,
cell/gene order, existing metadata and legacy calls. It adds `fishash_` columns
for library identity, assignment status, guide IDs/names, number of guides and
total guide UMIs. It does not add guide counts to gene-expression columns or
switch downstream notebooks to Fishash automatically. It records table hashes
and prints per-timepoint status counts. Missing libraries, duplicate identities,
unequal cell sets or existing output paths cause failure rather than silent
partial joins. `--input`, `--output`, `--data-root`, `--fishash-root` and
`--manifest` support explicit alternate paths. Use a new output path for a rerun.

### Cleanup and method references

The obsolete bulk-deletion helper `cleanup_failed_cellranger_runs.sh` was removed.
The historical launcher now preserves logs by default. Reusable GEX scripts,
legacy mapping, integrity checks and historical logs remain for reproducibility.
The two legacy RDA files are needed for comparison, not deprecated datasets;
no other local dataset was identified as safe to delete. No server data was
deleted. FASTQs, matrices and temporary databases belong outside Git.

Deduplication uses the public
[UMI-tools API](https://umi-tools.readthedocs.io/en/latest/API.html), based on
[Smith et al., 2017](https://doi.org/10.1101/gr.209601.116).
[Fishash](https://github.com/jackkamm/fishash) requires guide UMI counts before
assignment filtering. These references support the methods; the custom HT29
extractor still requires real-data pilot validation.

## Historical GEX-only workflow

This directory preprocesses HT29 TReK single-cell RNA-seq FASTQs into
timepoint-level gene x cell UMI matrices and attaches per-cell silenced-gene
assignments from the original legacy barcode-assignment objects.

The workflow is intentionally narrow:

1. Run `cellranger count` in Gene Expression mode for the HT29 1d and 4d GEX
   libraries listed in `preprocessing/config/samples.tsv`.
2. Run `cellranger aggr` separately for `HT29_1d` and `HT29_4d`.
3. Map legacy `HT29_*_BCassignment.rda` cell-to-guide calls onto the aggregated
   Cell Ranger barcodes.

The repo does not infer guide assignments from the GEX FASTQs. The available
GEX FASTQs produced very low known-guide signal, while the legacy
`BCassignment.rda` files contain the needed cell-to-guide observation layer.

## Key Inputs

FASTQ root:

```text
/groups/ac2248_gp/shares/HT29_TReK_fastq
```

Cell Ranger transcriptome reference:

```text
/groups/ac2248_gp/shares/sequencing_alignment/genomes/refdata-gex-GRCh38-2024-A
```

Sample manifest:

```text
preprocessing/config/samples.tsv
```

The manifest includes 8 GEX libraries for `1d` and 7 GEX libraries for `4d`.
`HT29_4d_AJ065G` is excluded because `AJ065G_S10_L002_R1_001.fastq.gz` is
truncated in both the shared FASTQ root and the archive copy checked during
troubleshooting.

Guide feature reference:

```text
preprocessing/config/TREK_HT29_Feature_ref_xt.csv
```

Legacy per-cell guide assignments:

```text
preprocessing/r_scripts/HT29_1d_BCassignment.rda
preprocessing/r_scripts/HT29_4d_BCassignment.rda
```

Legacy GEM-group map:

```text
preprocessing/config/legacy_gem_groups.tsv
```

The legacy assignment files use original barcode suffixes `-1` through `-8`.
Because `AJ065G` is excluded, the generated 4d aggregate has only seven GEM
groups. `legacy_gem_groups.tsv` preserves the original A-H suffix mapping so
`AJ065H` still maps to legacy suffix `-8`, not the newly generated aggregate
suffix `-7`.

`TREK_HT29_Feature_ref_xt.csv` defines the guide library: guide IDs, guide
names, feature type, expected read pattern, and guide sequence. It does not say
which cell received which guide. The `HT29_*_BCassignment.rda` files add that
missing layer:

```text
cell barcode -> detected guide(s)
```

The mapper uses the feature-reference CSV to convert legacy guide names such as
`MED1-1` into feature IDs and silenced-gene labels such as `MED1`.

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

Defaults:

```text
CREATE_BAM=false
CLEAN_LOGS=false
Cell Ranger module=cellranger/9.0.0
```

## Outputs

Per-sample Cell Ranger count outputs:

```text
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp/<cellranger_id>/outs/
```

Project-side symlinks:

```text
preprocessing/cellranger_out/<cellranger_id>
```

Aggregated gene x cell UMI matrices:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/outs/count/filtered_feature_bc_matrix/
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/outs/count/filtered_feature_bc_matrix/
```

Cell Ranger 9 writes aggr matrices under `outs/count/filtered_feature_bc_matrix`.
The mapper also accepts the older `outs/filtered_feature_bc_matrix` layout.

Legacy guide assignment tables:

```text
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_1d/HT29_1d_legacy_guide_assignments.tsv
/groups/ac2248_gp/pd2853/data/HT29_TReK/HT29_4d/HT29_4d_legacy_guide_assignments.tsv
```

Legacy guide assignment summaries:

```text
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

```text
preprocessing/r_scripts/HT29_1d_BCassignment.rda
preprocessing/r_scripts/HT29_4d_BCassignment.rda
```

Pass `BC_RDA=/path/to/file.rda` to override.

## BAM Files

BAM stands for Binary Alignment/Map. It is the compressed binary form of a SAM
alignment file and stores read-level alignment records: mapped positions,
alignment quality, flags, and tags such as cell barcodes and UMIs.

BAM files are not required for the gene x cell UMI matrices, `cellranger aggr`,
or legacy guide assignment mapping. The default workflow sets:

```text
CREATE_BAM=false
```

BAMs are useful only if read-level inspection is needed later, for example in
IGV or custom alignment debugging. They are large, so keep them off unless they
are truly needed.

## Cleaning Runs

The per-sample Cell Ranger directories under:

```text
/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp
```

are required between `cellranger count` and `cellranger aggr`, because aggr
needs each sample's `outs/molecule_info.h5`.

Inspect dependencies before manually retiring any server count directories.
The former bulk-deletion helper has been removed.

## Repository Layout

```text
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
    count_feature_barcodes.py
    run_feature_counts.slurm
    submit_feature_preprocessing.sh
```

## Notes

- The Cell Ranger count path is Gene Expression only.
- Guide assignments come from `HT29_*_BCassignment.rda`, not FASTQ-derived guide
  matching.
- Generated Cell Ranger symlinks, aggr CSVs, metadata, and integrity-check
  outputs are ignored by git.
