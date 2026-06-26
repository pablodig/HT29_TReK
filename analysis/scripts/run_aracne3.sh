#!/bin/bash
#SBATCH --job-name=ht29_aracne3
#SBATCH --time=8:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1
#SBATCH --partition=cpu
#SBATCH --output=/groups/ac2248_gp/pd2853/data/HT29_TReK/analysis/03_aracne3_network_generation/logs/aracne3_%A_%a.out
#SBATCH --error=/groups/ac2248_gp/pd2853/data/HT29_TReK/analysis/03_aracne3_network_generation/logs/aracne3_%A_%a.err

set -euo pipefail

# -----------------------------
# HT29 TReK ARACNe3 SLURM array
# -----------------------------
#
# Notebook 03 writes:
#
#   /groups/ac2248_gp/pd2853/data/HT29_TReK/analysis/03_aracne3_network_generation/
#   ├── expression/
#   ├── regulators/
#   ├── networks/
#   ├── summary/
#   └── logs/
#
# This script runs one ARACNe3 network for each expression matrix x regulator
# type. After notebook 03 has prepared inputs, submit from the repo root with:
#
#   sbatch --array=0-N analysis/scripts/run_aracne3.sh
#
# where N is printed by notebook 03.

PROJECT_DIR="${PROJECT_DIR:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
DATA_ROOT="${DATA_ROOT:-/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged}"
RUN_DIR="${RUN_DIR:-${DATA_ROOT}/analysis/03_aracne3_network_generation}"

ARACNE_BIN="${ARACNE_BIN:-/groups/ac2248_gp/pd2853/tools/ARACNe3/build/src/app/ARACNe3_app_release}"

EXPR_DIR="${RUN_DIR}/expression"
REG_DIR="${RUN_DIR}/regulators"
NETWORK_BASE_DIR="${RUN_DIR}/networks"
LOG_DIR="${RUN_DIR}/logs"
SUMMARY_DIR="${RUN_DIR}/summary"

mkdir -p "${NETWORK_BASE_DIR}"
mkdir -p "${LOG_DIR}"
mkdir -p "${SUMMARY_DIR}"

if [[ -n "${REGULATOR_TYPES_CSV:-}" ]]; then
    IFS="," read -r -a REGULATOR_TYPES <<< "${REGULATOR_TYPES_CSV}"
else
    REGULATOR_TYPES=(
        "tfs"
        "cotfs"
        "sig"
        "surf"
    )
fi

N_REGULATOR_TYPES="${#REGULATOR_TYPES[@]}"

N_SUBNETWORKS="${N_SUBNETWORKS:-100}"
THREADS="${SLURM_CPUS_PER_TASK:-${THREADS:-8}}"
SEED="${SEED:-42}"
ALPHA="${ALPHA:-0.25}"
ALPHA_LABEL="${ALPHA/./p}"

mapfile -t EXPR_FILES < <(
    find "${EXPR_DIR}" \
        -maxdepth 1 \
        -type f \
        -name "*_log1p_CP10K.tsv" \
        | sort
)

if [[ "${#EXPR_FILES[@]}" -eq 0 ]]; then
    mapfile -t EXPR_FILES < <(
        find "${EXPR_DIR}" \
            -maxdepth 1 \
            -type f \
            -name "*_logCP10K.tsv" \
            | sort
    )
fi

N_EXPR_FILES="${#EXPR_FILES[@]}"

if [[ "${N_EXPR_FILES}" -eq 0 ]]; then
    echo "ERROR: No expression matrices found."
    echo "Expression directory:"
    echo "${EXPR_DIR}"
    exit 1
fi

TOTAL_TASKS=$((N_EXPR_FILES * N_REGULATOR_TYPES))
TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"

if [[ "${TASK_ID}" -ge "${TOTAL_TASKS}" ]]; then
    echo "Task ID ${TASK_ID} is outside valid range 0-$((TOTAL_TASKS - 1)). Exiting."
    exit 0
fi

EXPR_INDEX=$((TASK_ID / N_REGULATOR_TYPES))
REG_INDEX=$((TASK_ID % N_REGULATOR_TYPES))

EXPR_MATRIX="${EXPR_FILES[${EXPR_INDEX}]}"
REGULATOR_TYPE="${REGULATOR_TYPES[${REG_INDEX}]}"

EXPR_BASENAME="$(basename "${EXPR_MATRIX}")"
RUN_LABEL="${EXPR_BASENAME}"
RUN_LABEL="${RUN_LABEL%_log1p_CP10K.tsv}"
RUN_LABEL="${RUN_LABEL%_logCP10K.tsv}"

REGULATORS="${REG_DIR}/${RUN_LABEL}_${REGULATOR_TYPE}_regulators.txt"
OUTPUT_DIR="${NETWORK_BASE_DIR}/${RUN_LABEL}/${REGULATOR_TYPE}"
RUN_ID="${RUN_LABEL}_${REGULATOR_TYPE}_x${N_SUBNETWORKS}_alpha${ALPHA_LABEL}_seed${SEED}"

mkdir -p "${OUTPUT_DIR}"

echo "Starting HT29 TReK ARACNe3 job"
echo "Date: $(date)"
echo "Hostname: $(hostname)"
echo "SLURM job ID: ${SLURM_JOB_ID:-NA}"
echo "SLURM array task ID: ${SLURM_ARRAY_TASK_ID:-NA}"
echo ""
echo "Project directory: ${PROJECT_DIR}"
echo "Data root: ${DATA_ROOT}"
echo "Run directory: ${RUN_DIR}"
echo ""
echo "Total expression matrices found: ${N_EXPR_FILES}"
echo "Total regulator types: ${N_REGULATOR_TYPES}"
echo "Total array tasks: ${TOTAL_TASKS}"
echo ""
echo "Expression index: ${EXPR_INDEX}"
echo "Regulator index: ${REG_INDEX}"
echo "Run label: ${RUN_LABEL}"
echo "Regulator type: ${REGULATOR_TYPE}"
echo ""
echo "ARACNe3 binary: ${ARACNE_BIN}"
echo "Expression matrix: ${EXPR_MATRIX}"
echo "Regulator file: ${REGULATORS}"
echo "Output directory: ${OUTPUT_DIR}"
echo "Run ID: ${RUN_ID}"
echo ""
echo "N_SUBNETWORKS: ${N_SUBNETWORKS}"
echo "THREADS: ${THREADS}"
echo "SEED: ${SEED}"
echo "ALPHA: ${ALPHA}"
echo ""

if [[ ! -x "${ARACNE_BIN}" ]]; then
    echo "ERROR: ARACNe3 binary not found or not executable:"
    echo "${ARACNE_BIN}"
    exit 1
fi

if [[ ! -d "${EXPR_DIR}" ]]; then
    echo "ERROR: Expression directory not found:"
    echo "${EXPR_DIR}"
    exit 1
fi

if [[ ! -d "${REG_DIR}" ]]; then
    echo "ERROR: Regulator directory not found:"
    echo "${REG_DIR}"
    exit 1
fi

if [[ ! -f "${EXPR_MATRIX}" ]]; then
    echo "ERROR: Expression matrix not found:"
    echo "${EXPR_MATRIX}"
    exit 1
fi

if [[ ! -f "${REGULATORS}" ]]; then
    echo "ERROR: Regulator file not found:"
    echo "${REGULATORS}"
    echo ""
    echo "Expected regulator filename:"
    echo "${RUN_LABEL}_${REGULATOR_TYPE}_regulators.txt"
    echo ""
    echo "Available regulator files for this run label:"
    ls -lh "${REG_DIR}/${RUN_LABEL}"*_regulators.txt 2>/dev/null || true
    exit 1
fi

echo "Running ARACNe3..."
echo ""

"${ARACNE_BIN}" \
    -e "${EXPR_MATRIX}" \
    -r "${REGULATORS}" \
    -o "${OUTPUT_DIR}" \
    -x "${N_SUBNETWORKS}" \
    --threads "${THREADS}" \
    --seed "${SEED}" \
    --alpha "${ALPHA}" \
    --runid "${RUN_ID}"

echo ""
echo "ARACNe3 finished"
echo "Date: $(date)"
echo ""

CONSOLIDATED_NET="${OUTPUT_DIR}/consolidated-net_${RUN_ID}.tsv"

if [[ -f "${CONSOLIDATED_NET}" ]]; then
    echo "Consolidated network found:"
    echo "${CONSOLIDATED_NET}"
    echo ""
    echo "Network line count:"
    wc -l "${CONSOLIDATED_NET}"
    echo ""
    echo "First 5 lines:"
    head -5 "${CONSOLIDATED_NET}"
else
    echo "WARNING: Consolidated network was not found at expected path:"
    echo "${CONSOLIDATED_NET}"
    echo ""
    echo "Available files in output directory:"
    ls -lh "${OUTPUT_DIR}"
fi
