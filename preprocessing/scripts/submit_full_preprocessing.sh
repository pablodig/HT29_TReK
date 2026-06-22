#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

PROJECT_DIR="${PROJECT_DIR:-${DEFAULT_PROJECT_DIR}}"
PREPROCESSING_DIR="${PREPROCESSING_DIR:-${PROJECT_DIR}/preprocessing}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PREPROCESSING_DIR}/config/samples.tsv}"
OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"
FEATURE_REF="${FEATURE_REF:-${PREPROCESSING_DIR}/config/TREK_HT29_Feature_ref_xt.csv}"
CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT:-/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp}"
LEGACY_GEM_MAP="${LEGACY_GEM_MAP:-${PREPROCESSING_DIR}/config/legacy_gem_groups.tsv}"
LOG_DIR="${LOG_DIR:-${PREPROCESSING_DIR}/logs}"
CREATE_BAM="${CREATE_BAM:-false}"
CLEAN_LOGS="${CLEAN_LOGS:-true}"
PARTITION="${PARTITION:-}"
ACCOUNT="${ACCOUNT:-}"
QOS="${QOS:-}"

RUN_CELLRANGER_SCRIPT="${PREPROCESSING_DIR}/scripts/run_cellranger_count.slurm"
MAP_LEGACY_SCRIPT="${PREPROCESSING_DIR}/scripts/map_legacy_bc_assignments.slurm"

BC_RDA_1D="${BC_RDA_1D:-${PREPROCESSING_DIR}/r_scripts/HT29_1d_BCassignment.rda}"
BC_RDA_4D="${BC_RDA_4D:-${PREPROCESSING_DIR}/r_scripts/HT29_4d_BCassignment.rda}"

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

manifest_sample_ids() {
    awk -F '\t' '
        $0 ~ /^#/ { next }
        $0 ~ /^[[:space:]]*$/ { next }
        $1 == "cellranger_id" { next }
        { print $1 }
    ' "${SAMPLE_MANIFEST}"
}

check_for_incomplete_count_dirs() {
    local incomplete=()
    local sample_id sample_dir matrix_file

    [[ -d "${CELLRANGER_RUN_ROOT}" ]] || return 0

    while IFS= read -r sample_id; do
        [[ -n "${sample_id}" ]] || continue
        sample_dir="${CELLRANGER_RUN_ROOT}/${sample_id}"
        matrix_file="${sample_dir}/outs/filtered_feature_bc_matrix/matrix.mtx.gz"
        if [[ -e "${sample_dir}" && ! -s "${matrix_file}" ]]; then
            incomplete+=("${sample_dir}")
        fi
    done < <(manifest_sample_ids)

    if [[ "${#incomplete[@]}" -gt 0 ]]; then
        printf 'ERROR: existing incomplete Cell Ranger count directories were found:\n' >&2
        printf '  %s\n' "${incomplete[@]}" >&2
        printf '\nMove/remove them before submitting, or run:\n' >&2
        printf '  CELLRANGER_RUN_ROOT=%q bash preprocessing/scripts/cleanup_failed_cellranger_runs.sh --yes\n' "${CELLRANGER_RUN_ROOT}" >&2
        exit 1
    fi
}

command -v sbatch >/dev/null 2>&1 || die "sbatch is not available"
[[ -f "${RUN_CELLRANGER_SCRIPT}" ]] || die "Missing run_cellranger_count.slurm: ${RUN_CELLRANGER_SCRIPT}"
[[ -f "${MAP_LEGACY_SCRIPT}" ]] || die "Missing map_legacy_bc_assignments.slurm: ${MAP_LEGACY_SCRIPT}"
[[ -f "${SAMPLE_MANIFEST}" ]] || die "Missing sample manifest: ${SAMPLE_MANIFEST}"
[[ -f "${FEATURE_REF}" ]] || die "Missing feature reference: ${FEATURE_REF}"
[[ -f "${LEGACY_GEM_MAP}" ]] || die "Missing legacy GEM-group map: ${LEGACY_GEM_MAP}"
[[ -f "${BC_RDA_1D}" ]] || die "Missing 1d legacy BC assignment RDA: ${BC_RDA_1D}"
[[ -f "${BC_RDA_4D}" ]] || die "Missing 4d legacy BC assignment RDA: ${BC_RDA_4D}"
[[ "${CREATE_BAM}" == "true" || "${CREATE_BAM}" == "false" ]] || die "CREATE_BAM must be true or false"
[[ "${CLEAN_LOGS}" == "true" || "${CLEAN_LOGS}" == "false" ]] || die "CLEAN_LOGS must be true or false"
check_for_incomplete_count_dirs

MANIFEST_ROWS="$(manifest_row_count)"
[[ "${MANIFEST_ROWS}" -gt 0 ]] || die "No runnable rows found in ${SAMPLE_MANIFEST}"
COUNT_ARRAY="${COUNT_ARRAY:-0-$((MANIFEST_ROWS - 1))}"

if [[ "${CLEAN_LOGS}" == "true" ]]; then
    rm -rf "${LOG_DIR}"
fi
mkdir -p "${LOG_DIR}" "${OUT_DIR}"

sbatch_extra=()
[[ -z "${PARTITION}" ]] || sbatch_extra+=(--partition="${PARTITION}")
[[ -z "${ACCOUNT}" ]] || sbatch_extra+=(--account="${ACCOUNT}")
[[ -z "${QOS}" ]] || sbatch_extra+=(--qos="${QOS}")

count_job_raw="$(
    sbatch --parsable \
        --chdir="${PROJECT_DIR}" \
        "${sbatch_extra[@]}" \
        --array="${COUNT_ARRAY}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",PREPROCESSING_DIR="${PREPROCESSING_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",LOG_DIR="${LOG_DIR}",CREATE_BAM="${CREATE_BAM}",PREPROCESSED_DATA_DIR="${OUT_DIR}",CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT}" \
        "${RUN_CELLRANGER_SCRIPT}"
)"
count_job="${count_job_raw%%;*}"

aggr_1d_raw="$(
    sbatch --parsable \
        --chdir="${PROJECT_DIR}" \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${count_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",PREPROCESSING_DIR="${PREPROCESSING_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",LOG_DIR="${LOG_DIR}",AGGR_SET=1d,PREPROCESSED_DATA_DIR="${OUT_DIR}",CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT}" \
        "${RUN_CELLRANGER_SCRIPT}" aggr
)"
aggr_1d_job="${aggr_1d_raw%%;*}"

aggr_4d_raw="$(
    sbatch --parsable \
        --chdir="${PROJECT_DIR}" \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${count_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",PREPROCESSING_DIR="${PREPROCESSING_DIR}",SAMPLE_MANIFEST="${SAMPLE_MANIFEST}",LOG_DIR="${LOG_DIR}",AGGR_SET=4d,PREPROCESSED_DATA_DIR="${OUT_DIR}",CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT}" \
        "${RUN_CELLRANGER_SCRIPT}" aggr
)"
aggr_4d_job="${aggr_4d_raw%%;*}"

legacy_1d_raw="$(
    sbatch --parsable \
        --chdir="${PROJECT_DIR}" \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${aggr_1d_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",PREPROCESSING_DIR="${PREPROCESSING_DIR}",LOG_DIR="${LOG_DIR}",TIMEPOINT=1d,OUT_DIR="${OUT_DIR}",FEATURE_REF="${FEATURE_REF}",BC_RDA="${BC_RDA_1D}",LEGACY_GEM_MAP="${LEGACY_GEM_MAP}" \
        "${MAP_LEGACY_SCRIPT}"
)"
legacy_1d_job="${legacy_1d_raw%%;*}"

legacy_4d_raw="$(
    sbatch --parsable \
        --chdir="${PROJECT_DIR}" \
        "${sbatch_extra[@]}" \
        --dependency=afterok:"${aggr_4d_job}" \
        --export=ALL,PROJECT_DIR="${PROJECT_DIR}",PREPROCESSING_DIR="${PREPROCESSING_DIR}",LOG_DIR="${LOG_DIR}",TIMEPOINT=4d,OUT_DIR="${OUT_DIR}",FEATURE_REF="${FEATURE_REF}",BC_RDA="${BC_RDA_4D}",LEGACY_GEM_MAP="${LEGACY_GEM_MAP}" \
        "${MAP_LEGACY_SCRIPT}"
)"
legacy_4d_job="${legacy_4d_raw%%;*}"

printf 'Submitted Cell Ranger count array: %s\n' "${count_job}"
printf 'Sample manifest: %s\n' "${SAMPLE_MANIFEST}"
printf 'Count array: %s\n' "${COUNT_ARRAY}"
printf 'Submitted 1d Cell Ranger aggr: %s\n' "${aggr_1d_job}"
printf 'Submitted 4d Cell Ranger aggr: %s\n' "${aggr_4d_job}"
printf 'Submitted 1d legacy guide assignment mapping: %s\n' "${legacy_1d_job}"
printf 'Submitted 4d legacy guide assignment mapping: %s\n' "${legacy_4d_job}"
