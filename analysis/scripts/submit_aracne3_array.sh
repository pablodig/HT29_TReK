#!/bin/bash

set -euo pipefail

# Submit the HT29 TReK ARACNe3 SLURM array using the manifest written by
# analysis/notebooks/03_ht29_trek_aracne3_network_inputs.ipynb.

PROJECT_DIR="${PROJECT_DIR:-/groups/ac2248_gp/pd2853/projects/HT29_TReK}"
SOURCE_DATASET="${SOURCE_DATASET:-HT29_TReK_xt2171}"
PROJECT_PREFIX="${PROJECT_PREFIX:-HT29_TReK}"
DATA_ROOT="${DATA_ROOT:-/groups/ac2248_gp/pd2853/data/${SOURCE_DATASET}}"
RUN_DIR="${RUN_DIR:-${DATA_ROOT}/analysis/03_aracne3_network_generation}"
MANIFEST="${MANIFEST:-${RUN_DIR}/jobs/${PROJECT_PREFIX}_aracne3_run_manifest.tsv}"
RUN_SCRIPT="${RUN_SCRIPT:-${PROJECT_DIR}/analysis/scripts/run_aracne3.sh}"
LOG_DIR="${LOG_DIR:-${RUN_DIR}/logs}"

mkdir -p "${LOG_DIR}"

if [[ ! -f "${MANIFEST}" ]]; then
    echo "ERROR: ARACNe3 run manifest not found:"
    echo "${MANIFEST}"
    echo ""
    echo "Run analysis/notebooks/03_ht29_trek_aracne3_network_inputs.ipynb first."
    exit 1
fi

if [[ ! -f "${RUN_SCRIPT}" ]]; then
    echo "ERROR: ARACNe3 run script not found:"
    echo "${RUN_SCRIPT}"
    exit 1
fi

N_TASKS=$(( $(wc -l < "${MANIFEST}") - 1 ))

if [[ "${N_TASKS}" -le 0 ]]; then
    echo "ERROR: Manifest has no job rows:"
    echo "${MANIFEST}"
    exit 1
fi

ARRAY_MAX=$((N_TASKS - 1))

echo "Manifest: ${MANIFEST}"
echo "Source dataset: ${SOURCE_DATASET}"
echo "Data root: ${DATA_ROOT}"
echo "Jobs: ${N_TASKS}"
echo "Log directory: ${LOG_DIR}"
echo "Submitting: sbatch --array=0-${ARRAY_MAX} --output=${LOG_DIR}/aracne3_%A_%a.out --error=${LOG_DIR}/aracne3_%A_%a.err ${RUN_SCRIPT}"

export PROJECT_DIR SOURCE_DATASET DATA_ROOT RUN_DIR

sbatch \
    --array=0-"${ARRAY_MAX}" \
    --output="${LOG_DIR}/aracne3_%A_%a.out" \
    --error="${LOG_DIR}/aracne3_%A_%a.err" \
    "${RUN_SCRIPT}"
