#!/usr/bin/env bash
#SBATCH --job-name=HT29_h5ad_build
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --time=08:00:00
#SBATCH --output=/groups/ac2248_gp/pd2853/tmp/HT29_TReK_h5ad_generation/slurm/%x_%j.out
#SBATCH --error=/groups/ac2248_gp/pd2853/tmp/HT29_TReK_h5ad_generation/slurm/%x_%j.err

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
RUN_ROOT="${RUN_ROOT:-/groups/ac2248_gp/pd2853/tmp/HT29_TReK_h5ad_generation}"
CONDA_ENV="${CONDA_ENV:-ht29_trek}"
GENERATOR="${GENERATOR:-${PROJECT_DIR}/analysis/scripts/generate_three_matrix_h5ads.py}"

mkdir -p "${RUN_ROOT}/slurm"

cd "${PROJECT_DIR}"

if command -v module >/dev/null 2>&1; then
    module purge || true
fi

if command -v conda >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "${CONDA_ENV}"
else
    echo "ERROR: conda is not on PATH. Set up the ${CONDA_ENV} environment before running." >&2
    exit 1
fi

python - <<'PY'
import importlib.util

required = ["anndata", "numpy", "pandas", "scanpy", "scipy"]
missing = [name for name in required if importlib.util.find_spec(name) is None]
if missing:
    raise SystemExit(f"Missing Python packages in the active environment: {missing}")
PY

echo "Project: ${PROJECT_DIR}"
echo "Generator: ${GENERATOR}"
echo "Conda env: ${CONDA_ENV}"
echo "CPUs: ${SLURM_CPUS_PER_TASK:-unknown}"
echo "Memory: ${SLURM_MEM_PER_NODE:-unknown}"

python "${GENERATOR}" "$@"

echo "Finished H5AD generation."
