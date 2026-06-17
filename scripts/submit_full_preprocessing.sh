#!/usr/bin/env bash

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-$(pwd)}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PROJECT_DIR}/config/samples.tsv}"
OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"
CREATE_BAM="${CREATE_BAM:-false}"
FEATURE_REF="${FEATURE_REF:-${PROJECT_DIR}/config/TREK_HT29_Feature_ref_xt.csv}"
MIN_CRISPR_UMIS="${MIN_CRISPR_UMIS:-1}"
MIN_CRISPR_RATIO="${MIN_CRISPR_RATIO:-1}"
ENABLE_FEATURE_BARCODES="${ENABLE_FEATURE_BARCODES:-false}"
COUNT_GUIDES_FROM_FASTQS="${COUNT_GUIDES_FROM_FASTQS:-true}"
CLEAN_LOGS="${CLEAN_LOGS:-true}"
PARTITION="${PARTITION:-}"
ACCOUNT="${ACCOUNT:-}"
QOS="${QOS:-}"

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

manifest_row_count() {
    awk -F '\t' '
        $0 ~ /^#/ { next }
        $0 ~ /^[[:space:]]*$/ { next }
        $1 == "cellranger_id" { next }
        { n++ }
        END { print n + 0 }
    ' "${SAMPLE_MANIFEST}"
}

command -v sbatch >/dev/null 2>&1 || die "sbatch is not available"
[[ -f "${PROJECT_DIR}/scripts/run_cellranger_count.slurm" ]] || die "Run from the repo root or set PROJECT_DIR"
[[ -f "${PROJECT_DIR}/scripts/assign_crispr_guides.slurm" ]] || die "Missing assign_crispr_guides.slurm"
[[ -f "${PROJECT_DIR}/scripts/count_trek_guides_from_fastqs.slurm" ]] || die "Missing count_trek_guides_from_fastqs.slurm"
[[ -f "${SAMPLE_MANIFEST}" ]] || die "Missing sample manifest: ${SAMPLE_MANIFEST}"
[[ -f "${FEATURE_REF}" ]] || die "Missing feature reference: ${FEATURE_REF}"
[[ "${ENABLE_FEATURE_BARCODES}" == "true" || "${ENABLE_FEATURE_BARCODES}" == "false" ]] || die "ENABLE_FEATURE_BARCODES must be true or false"
[[ "${COUNT_GUIDES_FROM_FASTQS}" == "true" || "${COUNT_GUIDES_FROM_FASTQS}" == "false" ]] || die "COUNT_GUIDES_FROM_FASTQS must be true or false"
[[ "${CLEAN_LOGS}" == "true" || "${CLEAN_LOGS}" == "false" ]] || die "CLEAN_LOGS must be true or false"
if [[ "${ENABLE_FEATURE_BARCODES}" == "true" && "${COUNT_GUIDES_FROM_FASTQS}" == "true" ]]; then
    die "Choose one guide-assignment path: set either ENABLE_FEATURE_BARCODES=true or COUNT_GUIDES_FROM_FASTQS=true, not both"
fi

MANIFEST_ROWS="$(manifest_row_count)"
[[ "${MANIFEST_ROWS}" -gt 0 ]] || die "No runnable rows found in ${SAMPLE_MANIFEST}"
COUNT_ARRAY="${COUNT_ARRAY:-0-$((MANIFEST_ROWS - 1))}"

if [[ "${CLEAN_LOGS}" == "true" ]]; then
    rm -rf "${PROJECT_DIR}/logs"
fi
mkdir -p "${PROJECT_DIR}/logs" "${OUT_DIR}"

sbatch_extra=()
[[ -z "${PARTITION}" ]] || sbatch_extra+=(--partition="${PARTITION}")
[[ -z "${ACCOUNT}" ]] || sbatch_extra+=(--account="${ACCOUNT}")
[[ -z "${QOS}" ]] || sbatch_extra+=(--qos="${QOS}")

count_job_raw="$(
    sbatch --parsable \
        "${sbatch_extra[@]}" \
        --array="${COUNT_ARRAY}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",CREATE_BAM="${CREATE_BAM}",PREPROCESSED_DATA_DIR="${OUT_DIR}",ENABLE_FEATURE_BARCODES="${ENABLE_FEATURE_BARCODES}" \
        "${PROJECT_DIR}/scripts/run_cellranger_count.slurm"
)"
count_job="${count_job_raw%%;*}"

if [[ "${COUNT_GUIDES_FROM_FASTQS}" == "true" ]]; then
    guide_count_job_raw="$(
        sbatch --parsable \
            "${sbatch_extra[@]}" \
            --dependency=afterok:"${count_job}" \
            --array="${COUNT_ARRAY}" \
            --export=ALL,PROJECT_DIR="${PROJECT_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",OUT_DIR="${OUT_DIR}",FEATURE_REF="${FEATURE_REF}",MIN_CRISPR_UMIS="${MIN_CRISPR_UMIS}",MIN_CRISPR_RATIO="${MIN_CRISPR_RATIO}",CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT:-/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp}" \
            "${PROJECT_DIR}/scripts/count_trek_guides_from_fastqs.slurm" count
    )"
    guide_count_job="${guide_count_job_raw%%;*}"
else
    guide_count_job="SKIPPED"
fi

aggr_1d_raw="$(
    sbatch --parsable \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${count_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",AGGR_SET=1d,PREPROCESSED_DATA_DIR="${OUT_DIR}" \
        "${PROJECT_DIR}/scripts/run_cellranger_count.slurm" aggr
)"
aggr_1d_job="${aggr_1d_raw%%;*}"

aggr_4d_raw="$(
    sbatch --parsable \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${count_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",AGGR_SET=4d,PREPROCESSED_DATA_DIR="${OUT_DIR}" \
        "${PROJECT_DIR}/scripts/run_cellranger_count.slurm" aggr
)"
aggr_4d_job="${aggr_4d_raw%%;*}"

if [[ "${ENABLE_FEATURE_BARCODES}" == "true" ]]; then
    assign_job_raw="$(
        sbatch --parsable \
            "${sbatch_extra[@]}" \
            --dependency=afterok:"${aggr_1d_job}":"${aggr_4d_job}" \
            --export=ALL,PROJECT_DIR="${PROJECT_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",OUT_DIR="${OUT_DIR}",FEATURE_REF="${FEATURE_REF}",MIN_CRISPR_UMIS="${MIN_CRISPR_UMIS}",MIN_CRISPR_RATIO="${MIN_CRISPR_RATIO}" \
            "${PROJECT_DIR}/scripts/assign_crispr_guides.slurm"
    )"
    assign_job="${assign_job_raw%%;*}"
else
    assign_job="SKIPPED"
fi

if [[ "${COUNT_GUIDES_FROM_FASTQS}" == "true" ]]; then
    combine_dependency="${aggr_1d_job}:${aggr_4d_job}:${guide_count_job}"
    fastq_assign_job_raw="$(
        sbatch --parsable \
            "${sbatch_extra[@]}" \
            --dependency=afterok:"${combine_dependency}" \
            --export=ALL,PROJECT_DIR="${PROJECT_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",OUT_DIR="${OUT_DIR}" \
            "${PROJECT_DIR}/scripts/count_trek_guides_from_fastqs.slurm" combine
    )"
    fastq_assign_job="${fastq_assign_job_raw%%;*}"
else
    fastq_assign_job="SKIPPED"
fi

printf 'Submitted Cell Ranger count array: %s\n' "${count_job}"
printf 'Sample manifest: %s\n' "${SAMPLE_MANIFEST}"
printf 'Count array: %s\n' "${COUNT_ARRAY}"
printf 'Submitted FASTQ guide count array: %s\n' "${guide_count_job}"
printf 'Submitted 1d Cell Ranger aggr: %s\n' "${aggr_1d_job}"
printf 'Submitted 4d Cell Ranger aggr: %s\n' "${aggr_4d_job}"
printf 'Submitted Cell Ranger Feature Barcode guide assignment: %s\n' "${assign_job}"
printf 'Submitted FASTQ-derived guide assignment combine: %s\n' "${fastq_assign_job}"
