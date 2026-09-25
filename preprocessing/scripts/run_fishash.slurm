#!/usr/bin/env bash
#SBATCH --job-name=HT29_fishash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=preprocessing/logs/%x_%A_%a.out
#SBATCH --error=preprocessing/logs/%x_%A_%a.err

set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
DATA_ROOT="${DATA_ROOT:-/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged}"
FEATURE_MANIFEST="${FEATURE_MANIFEST:-${PROJECT_ROOT}/preprocessing/config/feature_samples.tsv}"
: "${SLURM_ARRAY_TASK_ID:?Submit through submit_feature_preprocessing.sh}"
IFS=$'\t' read -r timepoint gex library provenance < <(
    awk -F '\t' -v task_index="${SLURM_ARRAY_TASK_ID}" 'NR == task_index + 2 {print}' "${FEATURE_MANIFEST}"
)
[[ -n "${library}" ]] || { printf 'Invalid array index\n' >&2; exit 1; }
"${RSCRIPT:-Rscript}" "${PROJECT_ROOT}/preprocessing/scripts/run_fishash.R" \
    "${FEATURE_OUTPUT_ROOT:-${DATA_ROOT}/guide_assignment/feature_counts_v2_nxt_tru}/${timepoint}/${library}" \
    "${FISHASH_OUTPUT_ROOT:-${DATA_ROOT}/guide_assignment/fishash_v1}/${timepoint}/${library}"
