#!/usr/bin/env bash
#SBATCH --job-name=ht29-control-pyviper
#SBATCH --cpus-per-task=1
#SBATCH --mem=120G
#SBATCH --time=48:00:00
#SBATCH --output=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-control-pyviper-%j.out
#SBATCH --error=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-control-pyviper-%j.err

set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
SOURCE_DATASET="${SOURCE_DATASET:-HT29_TReK_AJ065G_salvaged}"
DATA_ROOT="${DATA_ROOT:-/groups/ac2248_gp/pd2853/data/${SOURCE_DATASET}}"
CONDA_ENV="${CONDA_ENV:-ht29_trek}"
INTERACTOME_DIR="${DATA_ROOT}/analysis/04_viper_interactome_generation/interactomes"
DEFAULT_INTERACTOME_PATH="${INTERACTOME_DIR}/pyviper_interactome_HT29_TReK_1d_4d_integrated_top100.tsv"
INTERACTOME_PATH="${INTERACTOME_PATH:-${DEFAULT_INTERACTOME_PATH}}"
DEFAULT_OUTPUT_FILENAME="HT29_TReK_absolute_expression_pseudobulk_timepoint_control_referenced_integrated_interactome_pyviper_activity.h5ad"
OUTPUT_FILENAME="${OUTPUT_FILENAME:-${DEFAULT_OUTPUT_FILENAME}}"

cd "${PROJECT_ROOT}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"

# Keep numerical libraries single-threaded within the sequential pyVIPER run.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

force_arguments=()
if [[ "${FORCE:-false}" == "true" ]]; then
    force_arguments+=(--force)
fi

python scripts/run_ht29_trek_metacell_pyviper_activity.py \
    --project-root "${PROJECT_ROOT}" \
    --source-dataset "${SOURCE_DATASET}" \
    --data-root "${DATA_ROOT}" \
    --interactome-path "${INTERACTOME_PATH}" \
    --output-filename "${OUTPUT_FILENAME}" \
    --njobs "${SLURM_CPUS_PER_TASK}" \
    --batch-size 2000 \
    "${force_arguments[@]}" \
    "$@"
