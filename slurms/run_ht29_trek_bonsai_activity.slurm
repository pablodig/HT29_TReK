#!/usr/bin/env bash
#SBATCH --job-name=ht29-bonsai-activity
#SBATCH --array=0-1%1
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=48:00:00
#SBATCH --output=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-bonsai-activity-%A_%a.out
#SBATCH --error=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-bonsai-activity-%A_%a.err

set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
SOURCE_DATASET="${SOURCE_DATASET:-HT29_TReK_AJ065G_salvaged}"
DATA_ROOT="${DATA_ROOT:-/groups/ac2248_gp/pd2853/data/${SOURCE_DATASET}}"
BONSAI_RUN_NAME="${BONSAI_RUN_NAME:-guide_responses_exploratory_v1}"
# Pass the notebook's input root as argument 1 so custom dataset/run choices stay explicit.
BONSAI_INPUT_ROOT="${1:-${DATA_ROOT}/bonsai/${BONSAI_RUN_NAME}}"
BONSAI_ROOT="${BONSAI_ROOT:-/groups/ac2248_gp/pd2853/software/Bonsai-data-representation}"
CONDA_ENV="${CONDA_ENV:-ht29_trek}"

case "${SLURM_ARRAY_TASK_ID:?Submit as an array: task 0=1d, task 1=4d.}" in
    0) timepoint="1d" ;;
    1) timepoint="4d" ;;
    *) echo "Invalid array index: ${SLURM_ARRAY_TASK_ID}" >&2; exit 2 ;;
esac

cd "${PROJECT_ROOT}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"

# The reviewed workflow is single-process; extra CPUs would remain idle.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg

printf 'Job %s task %s: %s activity\nInput: %s\n' \
    "${SLURM_ARRAY_JOB_ID}" "${SLURM_ARRAY_TASK_ID}" "${timepoint}" "${BONSAI_INPUT_ROOT}"
# Prepare missing input matrices before fitting; complete exports are reused.
python -u scripts/prepare_bonsai_inputs.py \
    --data-root "${DATA_ROOT}" \
    --source-dataset "${SOURCE_DATASET}" \
    --timepoint "${timepoint}" \
    --output-dir "${BONSAI_INPUT_ROOT}"

python -u scripts/run_bonsai.py \
    --bonsai-root "${BONSAI_ROOT}" \
    --input-dir "${BONSAI_INPUT_ROOT}/${timepoint}_activity" \
    --skip-completed
