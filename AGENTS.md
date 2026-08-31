# HT29 TReK Coding Instructions

This repository supports analysis of the HT29 TReK project: a pooled CRISPRi/CROP-seq perturbational single-cell dataset used to analyze transcriptional-regulator knockdown, gene-expression signatures, VIPER protein activity, and regulatory network structure.

These instructions apply to all future code, notebooks, scripts, and documentation in this repository.

## GOLDEN RULE: Prefer simple, readable, testable code over clever abstractions. Keep the code as simple as possible

## Paths and configurations

Use the following server paths as project defaults:

```bash
PROJECT_ROOT="/groups/ac2248_gp/pd2853/projects/HT29_TReK"
DATA_BASE="/groups/ac2248_gp/pd2853/data"
PREPROCESSING_DATA_ROOT="${DATA_BASE}/HT29_TReK"
FASTQ_ROOT="/groups/ac2248_gp/shares/HT29_TReK_fastq"
CELLRANGER_RUN_ROOT="/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp"
```

The preprocessing wrappers expose `PREPROCESSING_DATA_ROOT` as `OUT_DIR` or
`PREPROCESSED_DATA_DIR`. Unless an alternate dataset is explicitly requested,
those variables should resolve to `/groups/ac2248_gp/pd2853/data/HT29_TReK`.

- Use `PROJECT_ROOT/notebooks/` for downstream analysis notebooks.
- Use `PROJECT_ROOT/scripts/` for downstream analysis utilities, ARACNe jobs, and other scripts shared by notebooks.
- Use `PROJECT_ROOT/preprocessing/scripts/` for Cell Ranger and guide-assignment preprocessing code, including its `.slurm` files.
- Use `PROJECT_ROOT/preprocessing/logs/` for preprocessing logs that should be available for local inspection by Codex.
- Use `PROJECT_ROOT/reference_data/` only for lightweight, curated external reference tables and their provenance documentation.
- Use `PROJECT_ROOT/results/` for small figures, summaries, and lightweight result tables that are appropriate for Git and local inspection.
- There are no top-level `slurms/` or `logs/` directories. Keep job files with the workflow they run and write large runtime logs beside the corresponding server-side run directory.

`DATA_ROOT` in a downstream notebook means the root of the explicitly selected dataset, normally `DATA_BASE / SOURCE_DATASET`. This repository currently uses more than one dataset root, including `HT29_TReK`, `HT29_TReK_AJ065G_salvaged`, and `HT29_TReK_xt2171`. Never switch among these roots silently. State `SOURCE_DATASET`, explain why it is selected, and preserve that choice throughout a connected notebook workflow.

The repository no longer has a top-level `analysis/` directory. Paths such as
`DATA_ROOT/analysis/...` are still valid for large server-side downstream data
and must not be confused with the repository layout.


## Biological considerations and thresholds

Treat the following values as project defaults for new analyses. Any exception must be explicitly justified using dataset QC, the biological question, and relevant literature. Report deviations in the notebook and obtain user approval before changing an established workflow. Do not silently regenerate or reinterpret historical outputs that used different settings.

- Metacells:
  - Generate at least 400 metacells for each ARACNe network context, with very
    few exceptions.
  - Require a minimum median UMI depth of 12,000.
  - Generate separate metacell sets for each condition: 1d and 4d, unless
    pooling is explicitly justified.
- ARACNe networks:
  - Generate one network per regulator class, such as `tfs`, `cotfs`, `sig`, and `surf`, and then integrate the class-specific networks into one unified network.
  - Keep regulator classes computationally non-overlapping. Preserve all biological class memberships in a separate annotation table when a gene belongs to more than one class.
- Interactomes:
  - Use 100 targets as the standard regulon size.
  - Use 100 as the standard maximum number of targets when calling `.prune()`.
- pyVIPER/VIPER:
  - Use `area` as the standard enrichment method.

## Local Codex and server workflow

This project uses a split local/server workflow.

- Codex is run locally on the user's computer.
- Codex should assume it can modify local repository files such as:
  - Python scripts
  - Jupyter notebooks
  - configuration files
  - README files
  - documentation
  - small metadata or lightweight result files
- Codex should not assume local access to raw data, large processed data, large `.h5ad` objects, Cell Ranger outputs, FASTQ files, BAM files, or server-generated analysis outputs.
- Large data files and expensive outputs are stored on the server/HPC environment, not in the local Codex workspace.
- Local changes are usually pushed to GitHub by the user.
- The user then pulls those GitHub changes on the server/HPC environment and runs the updated code against the real data.
- Outputs generated on the server may later be pushed to GitHub only when they are small, appropriate for version control, and intentionally selected by the user.
- The user may then pull those small outputs or code changes locally so Codex can inspect, refine, or extend the analysis.
- Do not generate code that assumes the full dataset is available locally unless the user explicitly says so.
- When writing code that depends on server-side data, use configurable paths such as `DATA_ROOT` and document what files are expected there.
- When a result cannot be checked locally because the required data are server-only, explain what command or notebook should be run on the server to validate it.

## General coding principles

- Prefer simple, readable code over clever abstractions.
- Keep PATHs and variables specifications minimal and only define those that are necessary for the workflow of the notebook.
- Add concise `# comment` lines throughout the code to explain the purpose of each non-trivial step, especially data filtering, transformations, matrix operations, statistical tests, and plotting decisions.
- Do not rely on markdown alone to explain the workflow. Code cells should contain enough comments to be understandable when read independently.
- Comments should explain why a step is performed or what the resulting object contains, rather than simply repeating the code.
- Use direct AnnData, pandas, numpy, scipy, scanpy, matplotlib, and seaborn-style logic only when it improves clarity.
- Keep code modular enough to rerun, but avoid over-engineering.
- Avoid broad `try/except` blocks, defensive boilerplate, and unnecessary validation unless there is a real ambiguity, known bug, or fragile input.
- Prefer explicit constants near the top of notebooks or scripts instead of hidden assumptions later in the code.
- Do not silently change biological thresholds, gene universes, filtering rules, or normalization assumptions.
- For gene-expression and protein-activity contrasts, always orient values so that reduced expression or reduced inferred activity is represented by a lower or more negative value, and increased expression or activity is represented by a higher or more positive value. This keeps numerical values, colors, and biological interpretation aligned.
- For perturbation effect sizes, knockdown signatures, and VIPER activity changes, preserve a consistent sign convention: negative values should indicate reduction after perturbation, and positive values should indicate increase after perturbation.

## Notebook style

- Keep notebooks short, focused, and easy to rerun from top to bottom.
- Each notebook should answer one main analysis question.
- Add a markdown section at the beginning of the notebook with a brief description of the notebook.
- Add a markdown section before each major analysis block with:
  - The purpose of the section.
  - The expected output.
  - How to interpret the result.
- Within each code cell, add `# comment` lines before the main logical steps so the workflow can be followed directly from the code.
- Add comments especially before filtering, grouping, normalization, feature selection, statistical analysis, matrix alignment, and figure generation.
- Split long exploratory cells into readable, rerunnable steps.
- Remove stale outputs, unused imports, duplicated plots, and abandoned
  exploratory code before considering a notebook complete.
- When modifying an existing notebook, preserve its overall structure unless the user explicitly requests a refactor.
- Move long or reused helper functions into `scripts/utils.py` instead of defining them directly in the notebook.
- KEEP THE NOTEBOOKS SIMPLE IN CODE AND EASY TO READ FOR THE HUMAN EYE, AVOID VERY LARGE BLOCKS OF CODE.

## Functions and utility code

- Keep notebooks focused on the analysis narrative rather than storing large blocks of helper code.
- Small helper functions can stay in the notebook if they are short, specific to that notebook, and easy to understand.
- If a function is longer than about 25 lines, move it to a `scripts/utils.py` file instead of keeping it inside the notebook.
- Also move a function to `scripts/utils.py` if it is reused across multiple cells, notebooks, or scripts.
- Place reusable utility functions in `scripts/utils.py` unless a more specific existing module is clearly more appropriate.
- Import utility functions into notebooks rather than redefining them.
- Keep utility functions general, readable, and documented with a short docstring when the purpose is not immediately obvious.
- Use `#comment` comments inside longer utility functions to mark the main logical steps.
- Avoid turning notebooks into source-code modules. The notebook should show the workflow, inputs, outputs, figures, and interpretation.

## Data handling

- Define `PROJECT_ROOT` and `DATA_ROOT` explicitly near the top of notebooks or scripts when file paths are needed.
- Save large data files larger than 100 MB under `DATA_ROOT`.
- Save smaller analysis outputs, figures, and lightweight result tables under the appropriate `PROJECT_ROOT/results/` subfolder.
- Do not commit or generate large raw/intermediate files unless explicitly requested.
- Avoid saving extra `.tsv`, `.txt`, `.csv`, `.h5ad`, `.rds`, `.pkl`, or intermediate outputs unless they are required for reproducibility or requested by the user.
- When outputs are saved, use clear names that include the analysis step, timepoint, matrix type, or figure purpose.
- Never overwrite important processed files without making the change explicit.
- Prefer reading from existing processed objects when available instead of regenerating expensive upstream outputs.
- Keep repository outputs and server data separate: `PROJECT_ROOT/results/`
  contains selected lightweight artifacts, while large matrices and expensive
  intermediates belong under the selected `DATA_ROOT`.

## Preprocessing workflow rules

- Treat `preprocessing/config/samples.tsv` as the source of truth for included
  Cell Ranger libraries and their timepoints.
- Preserve the exclusion of `HT29_4d_AJ065G` unless the corrupted FASTQ is
  replaced and the user explicitly approves re-inclusion.
- Preserve the original 4d A-H legacy GEM-group mapping in
  `preprocessing/config/legacy_gem_groups.tsv`; in particular, `AJ065H` maps to
  legacy GEM group 8 even though the regenerated 4d aggregate has seven
  libraries.
- Run Cell Ranger in Gene Expression mode. Do not add feature-barcode counting
  or infer guide assignments from the available GEX FASTQs without a separately
  justified and validated workflow.
- Treat `preprocessing/r_scripts/HT29_1d_BCassignment.rda` and
  `HT29_4d_BCassignment.rda` as the current source of per-cell guide calls.
- Keep assignment statuses explicit. Do not collapse `SINGLET`,
  `MULTIPLE_GUIDES`, `UNASSIGNED`, or `LEGACY_MISSING` into a single usable
  perturbation class.
- Use `preprocessing/scripts/submit_full_preprocessing.sh` as the standard
  entry point for the full dependency chain. Use the individual `.slurm` files
  only for validation, troubleshooting, or an explicitly partial rerun.
- Keep `CREATE_BAM=false` unless read-level inspection is required. BAM files
  are not needed for the UMI matrices, aggregation, or legacy assignment
  mapping.
- Never delete Cell Ranger count directories before `cellranger aggr` has
  consumed their `molecule_info.h5` files and the aggregate outputs have been
  checked.
- Before a full run, validate the feature reference and sample manifest and
  confirm the expected array size. After the run, report per-timepoint matrix
  dimensions, library counts, assignment-status counts, mapping mode, and any
  guide names absent from the feature reference.
- Do not commit FASTQs, BAMs, Cell Ranger run directories, generated aggregate
  matrices, generated configuration CSVs, or large preprocessing outputs.

## AnnData and matrix conventions

- Preserve cell barcodes, gene names, sgRNA assignments, perturbation labels, timepoint labels, and metadata columns.
- Be explicit about whether a matrix represents:
  - raw counts
  - normalized expression
  - log-normalized expression
  - pseudobulk expression
  - VIPER protein activity
  - regulon/network-derived activity
- When comparing expression matrices and VIPER protein-activity matrices, reuse the same gene or regulator universe unless the user explicitly requests otherwise.
- Before intersecting genes/regulators across matrices, report how many features are retained and how many are dropped.
- Do not mix gene symbols, Ensembl IDs, guide IDs, and regulator names without explicit mapping.

## TReK-specific analysis rules

- Preserve the distinction between the 1d/24h and 4d/96h timepoints.
- Preserve the distinction between sgRNA-level and target-gene/TR-level analyses.
- Keep non-targeting/scrambled sgRNAs clearly labeled as controls.
- When analyzing knockdown efficacy, make clear whether the analysis uses:
  - individual sgRNAs
  - the best sgRNA per target
  - all sgRNAs grouped by target
  - cells passing unique-sgRNA filters
- When analyzing perturbation signatures, make clear whether results are single-cell, pseudobulk, or aggregated by sgRNA/TR.
- For VIPER or regulon-based analyses, make clear which regulon/network is used and whether the output represents inferred protein activity rather than mRNA expression.
- Do not reinterpret VIPER activity as gene expression.

## Figures and plots

- Save generated plots as `.png` files only; do not add `.pdf` figure generation to notebooks or scripts.
- Every plot should have informative axis labels, titles, and legends.
- When plotting subsets, include the filtering criteria in the markdown text or figure caption.

## Reproducibility

- Set random seeds where sampling, permutation, downsampling, or stochastic embeddings are used.
- Keep important parameters visible near the top of the notebook or script.
- Add small sanity checks when they clarify the result, such as matrix dimensions, number of cells, number of genes, number of sgRNAs, and number of targets.
- Do not add heavy validation frameworks unless requested.
- Prefer concise printed summaries over writing extra output files.


## Git and repository hygiene

- Make minimal, targeted diffs.
- Do not reformat entire notebooks or scripts unnecessarily.
- Do not rename files, move folders, or reorganize the repository unless requested.
- Do not modify raw data, archived data, or external reference files.
- Do not commit generated large files.
- Keep README or documentation updates concise and directly tied to code changes.

## When to ask before proceeding

Ask the user before making changes that would:

- Add or remove a Cell Ranger library or timepoint.
- Change the transcriptome reference, Cell Ranger version, feature reference,
  legacy GEM-group mapping, or guide-assignment source.
- Launch or clean up a full Cell Ranger run.
- Alter biological filtering thresholds.
- Change the gene/regulator universe used for comparisons.
- Replace an existing normalization, pseudobulk, or VIPER workflow.
- Regenerate large processed objects.
- Reorganize directories.
- Delete or overwrite existing outputs.
- Modify SLURM resource requests for large jobs.

## Preferred response from Codex

When proposing or making changes, summarize:

1. What was changed.
2. Why it was changed.
3. Which files were modified.
4. How to rerun or test the updated code.
5. Any assumptions that were preserved or changed.
