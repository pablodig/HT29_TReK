#!/usr/bin/env bash
#SBATCH --job-name=HT29_TReK_guides
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=0-0

set -euo pipefail

MODE="${1:-count}"

PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
FASTQ_ROOT="${FASTQ_ROOT:-${FASTQ_DIR:-/groups/ac2248_gp/shares/HT29_TReK_fastq}}"
CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT:-/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp}"
OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PROJECT_DIR}/config/samples.tsv}"
FEATURE_REF="${FEATURE_REF:-${PROJECT_DIR}/config/TREK_HT29_Feature_ref_xt.csv}"
GUIDE_OUTPUT_DIR="${GUIDE_OUTPUT_DIR:-${OUT_DIR}/trek_guide_assignments}"
PYTHON="${PYTHON:-python3}"
MIN_CRISPR_UMIS="${MIN_CRISPR_UMIS:-1}"
MIN_CRISPR_RATIO="${MIN_CRISPR_RATIO:-1}"
MAX_DIAGNOSTIC_SEQUENCES="${MAX_DIAGNOSTIC_SEQUENCES:-1000}"
TIMEPOINT="${TIMEPOINT:-all}"

log() {
    printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

is_na() {
    [[ -z "${1:-}" || "${1}" == "NA" || "${1}" == "." ]]
}

manifest_rows() {
    awk -F '\t' '
        $0 ~ /^#/ { next }
        $0 ~ /^[[:space:]]*$/ { next }
        $1 == "cellranger_id" { next }
        { print }
    ' "${SAMPLE_MANIFEST}"
}

manifest_row_count() {
    manifest_rows | awk 'END { print NR + 0 }'
}

manifest_row_for_task() {
    local task_index="$1"
    manifest_rows | awk -v idx="${task_index}" 'NR - 1 == idx { print; exit }'
}

resolve_fastq_dir() {
    local timepoint="$1"
    local fastq_sample="$2"
    local fastq_dir="$3"

    if [[ "${fastq_dir}" == "AUTO" ]] || is_na "${fastq_dir}"; then
        printf '%s/%s/%s\n' "${FASTQ_ROOT}" "${timepoint}" "${fastq_sample}"
    else
        printf '%s\n' "${fastq_dir}"
    fi
}

count_one_sample() {
    [[ -f "${SAMPLE_MANIFEST}" ]] || die "Missing sample manifest: ${SAMPLE_MANIFEST}"
    [[ -f "${FEATURE_REF}" ]] || die "Missing feature reference: ${FEATURE_REF}"

    local row_count task_index row
    row_count="$(manifest_row_count)"
    task_index="${SLURM_ARRAY_TASK_ID:-0}"
    [[ "${task_index}" =~ ^[0-9]+$ ]] || die "SLURM_ARRAY_TASK_ID must be numeric: ${task_index}"
    [[ "${task_index}" -lt "${row_count}" ]] || die "SLURM_ARRAY_TASK_ID=${task_index} but manifest has ${row_count} rows"

    row="$(manifest_row_for_task "${task_index}")"
    [[ -n "${row}" ]] || die "Could not read row ${task_index} from ${SAMPLE_MANIFEST}"

    local cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored
    IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored <<< "${row}"

    local resolved_fastq_dir matrix_dir sample_out_dir
    resolved_fastq_dir="$(resolve_fastq_dir "${timepoint}" "${gex_fastq_sample}" "${fastq_dir}")"
    matrix_dir="${CELLRANGER_RUN_ROOT}/${cellranger_id}/outs/filtered_feature_bc_matrix"
    sample_out_dir="${GUIDE_OUTPUT_DIR}/per_sample"

    [[ -d "${resolved_fastq_dir}" ]] || die "FASTQ directory does not exist: ${resolved_fastq_dir}"
    [[ -d "${matrix_dir}" ]] || die "Cell Ranger filtered matrix directory does not exist: ${matrix_dir}"
    mkdir -p "${sample_out_dir}" "${PROJECT_DIR}/logs"

    local output_counts="${sample_out_dir}/${cellranger_id}_guide_counts.tsv.gz"
    local output_assignments="${sample_out_dir}/${cellranger_id}_crispr_guide_assignments.tsv"
    local summary_output="${sample_out_dir}/${cellranger_id}_guide_count_summary.tsv"
    local diagnostics_output="${sample_out_dir}/${cellranger_id}_unknown_guide_sequences.tsv"

    if [[ -s "${output_counts}" && -s "${output_assignments}" && -s "${summary_output}" && -s "${diagnostics_output}" ]]; then
        log "Guide outputs already exist for ${cellranger_id}; skipping FASTQ guide counting"
        log "Guide assignments: ${output_assignments}"
        return
    fi

    log "Counting TREK guide UMIs for ${cellranger_id}"
    "${PYTHON}" "${PROJECT_DIR}/scripts/count_trek_guides_from_fastqs.py" \
        --feature-ref="${FEATURE_REF}" \
        --fastq-dir="${resolved_fastq_dir}" \
        --fastq-sample="${gex_fastq_sample}" \
        --cellranger-matrix-dir="${matrix_dir}" \
        --output-counts="${output_counts}" \
        --output-assignments="${output_assignments}" \
        --summary-output="${summary_output}" \
        --diagnostics-output="${diagnostics_output}" \
        --max-diagnostic-sequences="${MAX_DIAGNOSTIC_SEQUENCES}" \
        --output-id="${cellranger_id}" \
        --timepoint="${timepoint}" \
        --min-count="${MIN_CRISPR_UMIS}" \
        --min-ratio="${MIN_CRISPR_RATIO}"
}

combine_one_timepoint() {
    local timepoint="$1"
    local output_id="HT29_${timepoint}"
    local aggr_outs="${OUT_DIR}/${output_id}/outs"
    local output_root="${OUT_DIR}/${output_id}"

    [[ -d "${aggr_outs}" ]] || die "Missing aggregate outs directory: ${aggr_outs}"
    mkdir -p "${output_root}" "${PROJECT_DIR}/logs"

    log "Combining FASTQ-derived guide assignments for ${output_id}"
    "${PYTHON}" "${PROJECT_DIR}/scripts/combine_fastq_guide_assignments.py" \
        --manifest="${SAMPLE_MANIFEST}" \
        --timepoint="${timepoint}" \
        --output-id="${output_id}" \
        --aggr-outs-dir="${aggr_outs}" \
        --per-sample-dir="${GUIDE_OUTPUT_DIR}/per_sample" \
        --output="${output_root}/${output_id}_crispr_guide_assignments.tsv" \
        --summary-output="${output_root}/${output_id}_crispr_guide_assignment_summary.tsv"
}

case "${MODE}" in
    count)
        count_one_sample
        ;;
    combine)
        case "${TIMEPOINT}" in
            all)
                combine_one_timepoint 1d
                combine_one_timepoint 4d
                ;;
            1d|4d)
                combine_one_timepoint "${TIMEPOINT}"
                ;;
            *)
                die "TIMEPOINT must be all, 1d, or 4d: ${TIMEPOINT}"
                ;;
        esac
        ;;
    *)
        die "Unknown mode: ${MODE}"
        ;;
esac

log "Done"
