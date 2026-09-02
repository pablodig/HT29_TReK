#!/usr/bin/env bash
#SBATCH --job-name=ht29-integrated-pyviper
#SBATCH --cpus-per-task=1
#SBATCH --mem=120G
#SBATCH --time=48:00:00
#SBATCH --output=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-integrated-pyviper-%j.out
#SBATCH --error=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-integrated-pyviper-%j.err

set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
SOURCE_DATASET="${SOURCE_DATASET:-HT29_TReK_AJ065G_salvaged}"
DATA_ROOT="${DATA_ROOT:-/groups/ac2248_gp/pd2853/data/${SOURCE_DATASET}}"
CONDA_ENV="${CONDA_ENV:-ht29_trek}"
DEFAULT_INTERACTOME_PATH="${DATA_ROOT}/analysis/04_viper_interactome_generation/interactomes/pyviper_interactome_HT29_TReK_1d_4d_integrated_top100.tsv"
INTERACTOME_PATH="${INTERACTOME_PATH:-${DEFAULT_INTERACTOME_PATH}}"
OUTPUT_FILENAME="${OUTPUT_FILENAME:-HT29_TReK_metacell_matched_interactome_pyviper_activity.h5ad}"

cd "${PROJECT_ROOT}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV}"

# Keep numerical libraries single-threaded within the sequential pyVIPER run.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

force_arguments=()
# Replace the earlier timepoint-matched activity matrix by default.
if [[ "${FORCE:-true}" == "true" ]]; then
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
