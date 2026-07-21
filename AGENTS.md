# AGENTS.md

# HT29 TReK Coding Instructions

This repository supports analysis of the HT29 TReK project: a pooled CRISPRi/CROP-seq perturbational single-cell dataset used to analyze transcriptional-regulator knockdown, gene-expression signatures, VIPER protein activity, and regulatory network structure.

These instructions apply to all future code, notebooks, scripts, and documentation in this repository.

## GOLDEN RULE: Prefer simple, readable, testable code over clever abstractions. Keep the code as simple as possible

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
- KEEP THE NOTEBOOKS SIMPLE IN CODE AND EASY TO READ FOR THE HUMAN EYE, AVOID VERY LARGE BLOCKS OF CODE.

## Data handling

- Define `PROJECT_ROOT` and `DATA_ROOT` explicitly near the top of notebooks or scripts when file paths are needed.
- Save large data files larger than 100 MB under `DATA_ROOT`.
- Save smaller analysis outputs, figures, and lightweight result tables under the appropriate `PROJECT_ROOT/analysis/results/` subfolder.
- Do not commit or generate large raw/intermediate files unless explicitly requested.
- Avoid saving extra `.tsv`, `.txt`, `.csv`, `.h5ad`, `.rds`, `.pkl`, or intermediate outputs unless they are required for reproducibility or requested by the user.
- When outputs are saved, use clear names that include the analysis step, timepoint, matrix type, or figure purpose.
- Never overwrite important processed files without making the change explicit.
- Prefer reading from existing processed objects when available instead of regenerating expensive upstream outputs.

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

- Save figures only when they are useful deliverables or requested.
- Save generated plots as `.png` files only; do not add `.pdf` figure generation to notebooks or scripts.
- Use clear filenames such as:
  - `qc_umi_distribution_by_timepoint.png`
  - `knockdown_efficiency_by_sgrna.png`
  - `viper_activity_heatmap_1d_vs_4d.png`
- Every plot should have informative axis labels, titles, and legends.
- Avoid overly decorative plots. Prioritize interpretability.
- When plotting subsets, include the filtering criteria in the markdown text or figure caption.

## Reproducibility

- Set random seeds where sampling, permutation, downsampling, or stochastic embeddings are used.
- Keep important parameters visible near the top of the notebook or script.
- Add small sanity checks when they clarify the result, such as matrix dimensions, number of cells, number of genes, number of sgRNAs, and number of targets.
- Do not add heavy validation frameworks unless requested.
- Prefer concise printed summaries over writing extra output files.

## Script style

- Scripts should have a clear purpose and minimal command-line arguments.
- Use descriptive function names.
- Keep functions short and focused.
- Add docstrings for non-trivial functions.
- Avoid changing file paths, environment assumptions, SLURM settings, or resource requests unless explicitly requested.
- For HPC/SLURM scripts, preserve existing logging, job naming, resource settings, and dependency structure unless the user asks to modify them.

## Package and environment assumptions

- Do not introduce new dependencies unless there is a clear benefit.
- Prefer standard scientific Python packages already used in the repository.
- If a new dependency is necessary, document why it is needed and where it should be added.
- Do not assume internet access on compute nodes.
- Do not hard-code local absolute paths unless the repository already uses them or the user provides them.

## Git and repository hygiene

- Make minimal, targeted diffs.
- Do not reformat entire notebooks or scripts unnecessarily.
- Do not rename files, move folders, or reorganize the repository unless requested.
- Do not modify raw data, archived data, or external reference files.
- Do not commit generated large files.
- Keep README or documentation updates concise and directly tied to code changes.

## When to ask before proceeding

Ask the user before making changes that would:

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
