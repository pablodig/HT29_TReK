#!/usr/bin/env bash

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-$(pwd)}"
COUNT_ARRAY="${COUNT_ARRAY:-0-31}"
OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"
CREATE_BAM="${CREATE_BAM:-false}"
FEATURE_REF="${FEATURE_REF:-${PROJECT_DIR}/config/TREK_HT29_Feature_ref_xt.csv}"
MIN_CRISPR_UMIS="${MIN_CRISPR_UMIS:-1}"
MIN_CRISPR_RATIO="${MIN_CRISPR_RATIO:-1}"
ENABLE_FEATURE_BARCODES="${ENABLE_FEATURE_BARCODES:-false}"
PARTITION="${PARTITION:-}"
ACCOUNT="${ACCOUNT:-}"
QOS="${QOS:-}"

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

command -v sbatch >/dev/null 2>&1 || die "sbatch is not available"
[[ -f "${PROJECT_DIR}/scripts/run_cellranger_count.slurm" ]] || die "Run from the repo root or set PROJECT_DIR"
[[ -f "${PROJECT_DIR}/scripts/assign_crispr_guides.slurm" ]] || die "Missing assign_crispr_guides.slurm"
[[ -f "${FEATURE_REF}" ]] || die "Missing feature reference: ${FEATURE_REF}"

mkdir -p "${PROJECT_DIR}/logs" "${OUT_DIR}"

sbatch_extra=()
[[ -z "${PARTITION}" ]] || sbatch_extra+=(--partition="${PARTITION}")
[[ -z "${ACCOUNT}" ]] || sbatch_extra+=(--account="${ACCOUNT}")
[[ -z "${QOS}" ]] || sbatch_extra+=(--qos="${QOS}")

count_job_raw="$(
    sbatch --parsable \
        "${sbatch_extra[@]}" \
        --array="${COUNT_ARRAY}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",CREATE_BAM="${CREATE_BAM}",PREPROCESSED_DATA_DIR="${OUT_DIR}",ENABLE_FEATURE_BARCODES="${ENABLE_FEATURE_BARCODES}" \
        "${PROJECT_DIR}/scripts/run_cellranger_count.slurm"
)"
count_job="${count_job_raw%%;*}"

aggr_1d_raw="$(
    sbatch --parsable \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${count_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",AGGR_SET=1d,PREPROCESSED_DATA_DIR="${OUT_DIR}" \
        "${PROJECT_DIR}/scripts/run_cellranger_count.slurm" aggr
)"
aggr_1d_job="${aggr_1d_raw%%;*}"

aggr_4d_raw="$(
    sbatch --parsable \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${count_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",AGGR_SET=4d,PREPROCESSED_DATA_DIR="${OUT_DIR}" \
        "${PROJECT_DIR}/scripts/run_cellranger_count.slurm" aggr
)"
aggr_4d_job="${aggr_4d_raw%%;*}"

if [[ "${ENABLE_FEATURE_BARCODES}" == "true" ]]; then
    assign_job_raw="$(
        sbatch --parsable \
            "${sbatch_extra[@]}" \
            --dependency=afterok:"${aggr_1d_job}":"${aggr_4d_job}" \
            --export=ALL,PROJECT_DIR="${PROJECT_DIR}",OUT_DIR="${OUT_DIR}",FEATURE_REF="${FEATURE_REF}",MIN_CRISPR_UMIS="${MIN_CRISPR_UMIS}",MIN_CRISPR_RATIO="${MIN_CRISPR_RATIO}" \
            "${PROJECT_DIR}/scripts/assign_crispr_guides.slurm"
    )"
    assign_job="${assign_job_raw%%;*}"
else
    assign_job="SKIPPED"
fi

printf 'Submitted Cell Ranger count array: %s\n' "${count_job}"
printf 'Submitted 1d Cell Ranger aggr: %s\n' "${aggr_1d_job}"
printf 'Submitted 4d Cell Ranger aggr: %s\n' "${aggr_4d_job}"
printf 'Submitted CRISPR guide assignment: %s\n' "${assign_job}"
