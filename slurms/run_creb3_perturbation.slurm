#!/usr/bin/env bash
#SBATCH --job-name=ht29-creb3
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-creb3-%j.out
#SBATCH --error=/groups/ac2248_gp/pd2853/projects/HT29_TReK/logs/ht29-creb3-%j.err

set -eo pipefail
cd "${PROJECT_ROOT:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${CONDA_ENV:-ht29_trek}"

# Both timepoints share plot scales and rankings, so run them together in one process.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec python -u scripts/creb3_perturbation.py "$@"
