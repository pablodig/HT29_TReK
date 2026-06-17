#!/usr/bin/env bash
#SBATCH --job-name=HT29_TReK_assign
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"
FEATURE_REF="${FEATURE_REF:-${PROJECT_DIR}/config/TREK_HT29_Feature_ref_xt.csv}"
TIMEPOINT="${TIMEPOINT:-all}"
PYTHON="${PYTHON:-python3}"
MIN_CRISPR_UMIS="${MIN_CRISPR_UMIS:-1}"
MIN_CRISPR_RATIO="${MIN_CRISPR_RATIO:-1}"

log() {
    printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

aggr_filtered_matrix_dir() {
    local out_dir="$1"
    local candidate

    for candidate in \
        "${out_dir}/filtered_feature_bc_matrix" \
        "${out_dir}/count/filtered_feature_bc_matrix"
    do
        if [[ -s "${candidate}/matrix.mtx.gz" ]]; then
            printf '%s\n' "${candidate}"
            return 0
        fi
    done

    return 1
}

run_assignment() {
    local timepoint="$1"
    local output_id="HT29_${timepoint}"
    local aggr_outs="${OUT_DIR}/${output_id}/outs"
    local matrix_dir
    local output_root="${OUT_DIR}/${output_id}"
    local output_tsv="${output_root}/${output_id}_crispr_guide_assignments.tsv"
    local summary_tsv="${output_root}/${output_id}_crispr_guide_assignment_summary.tsv"

    if ! matrix_dir="$(aggr_filtered_matrix_dir "${aggr_outs}")"; then
        die "Missing aggregate filtered matrix directory under ${aggr_outs}/filtered_feature_bc_matrix or ${aggr_outs}/count/filtered_feature_bc_matrix"
    fi
    [[ -f "${FEATURE_REF}" ]] || die "Missing feature reference: ${FEATURE_REF}"

    mkdir -p "${output_root}" "${PROJECT_DIR}/logs"
    log "Assigning CRISPR guides for ${output_id}"
    "${PYTHON}" "${PROJECT_DIR}/scripts/assign_crispr_guides.py" \
        --matrix-dir="${matrix_dir}" \
        --feature-ref="${FEATURE_REF}" \
        --output="${output_tsv}" \
        --summary-output="${summary_tsv}" \
        --output-id="${output_id}" \
        --timepoint="${timepoint}" \
        --min-count="${MIN_CRISPR_UMIS}" \
        --min-ratio="${MIN_CRISPR_RATIO}"
}

case "${TIMEPOINT}" in
    all)
        run_assignment 1d
        run_assignment 4d
        ;;
    1d|4d)
        run_assignment "${TIMEPOINT}"
        ;;
    *)
        die "TIMEPOINT must be all, 1d, or 4d: ${TIMEPOINT}"
        ;;
esac

log "Done"
