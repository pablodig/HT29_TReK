#!/usr/bin/env bash
#SBATCH --job-name=HT29_TReK_export
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=160G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
CONFIG="${CONFIG:-${PROJECT_DIR}/config/trek_preprocessed_sources.tsv}"
OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"
TIMEPOINT="${TIMEPOINT:-all}"
GENE_SOURCE="${GENE_SOURCE:-cellranger}"
MATRIX_SUBDIR="${MATRIX_SUBDIR:-trek_feature_bc_matrix}"
WRITE_DENSE_TSV="${WRITE_DENSE_TSV:-false}"
RSCRIPT="${RSCRIPT:-Rscript}"
R_MODULE="${R_MODULE:-}"

log() {
    printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

mkdir -p "${PROJECT_DIR}/logs" "${OUT_DIR}"

if [[ -n "${R_MODULE}" ]]; then
    if command -v module >/dev/null 2>&1; then
        module load "${R_MODULE}"
    else
        die "R_MODULE=${R_MODULE}, but the module command is not available"
    fi
fi

command -v "${RSCRIPT}" >/dev/null 2>&1 || die "Rscript executable not found: ${RSCRIPT}"
[[ -f "${CONFIG}" ]] || die "Missing source config: ${CONFIG}"

log "Exporting TReK preprocessed matrices"
log "Config: ${CONFIG}"
log "Output directory: ${OUT_DIR}"
log "Timepoint: ${TIMEPOINT}"
log "Gene source: ${GENE_SOURCE}"
log "Matrix subdirectory: ${MATRIX_SUBDIR}"
log "Write dense TSV: ${WRITE_DENSE_TSV}"

"${RSCRIPT}" --vanilla "${PROJECT_DIR}/scripts/export_trek_preprocessed.R" \
    --config="${CONFIG}" \
    --out-dir="${OUT_DIR}" \
    --timepoint="${TIMEPOINT}" \
    --gene-source="${GENE_SOURCE}" \
    --matrix-subdir="${MATRIX_SUBDIR}" \
    --write-dense-tsv="${WRITE_DENSE_TSV}"

log "Done"
