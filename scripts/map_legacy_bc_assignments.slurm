#!/usr/bin/env bash
#SBATCH --job-name=HT29_TReK_legacy
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=0-0

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"
TIMEPOINT="${TIMEPOINT:-1d}"
FEATURE_REF="${FEATURE_REF:-${PROJECT_DIR}/config/TREK_HT29_Feature_ref_xt.csv}"
LEGACY_GEM_MAP="${LEGACY_GEM_MAP:-${PROJECT_DIR}/config/legacy_gem_groups.tsv}"
PYTHON="${PYTHON:-python3}"

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

[[ "${TIMEPOINT}" == "1d" || "${TIMEPOINT}" == "4d" ]] || die "TIMEPOINT must be 1d or 4d"

OUTPUT_ID="${OUTPUT_ID:-HT29_${TIMEPOINT}}"
BC_RDA="${BC_RDA:-${PROJECT_DIR}/r_scripts/${OUTPUT_ID}_BCassignment.rda}"
AGGR_OUTS="${AGGR_OUTS:-${OUT_DIR}/${OUTPUT_ID}/outs}"
OUTPUT_TSV="${OUTPUT_TSV:-${OUT_DIR}/${OUTPUT_ID}/${OUTPUT_ID}_legacy_guide_assignments.tsv}"
SUMMARY_TSV="${SUMMARY_TSV:-${OUT_DIR}/${OUTPUT_ID}/${OUTPUT_ID}_legacy_guide_assignment_summary.tsv}"

[[ -f "${PROJECT_DIR}/scripts/map_legacy_bc_assignments.py" ]] || die "Missing mapper script"
[[ -f "${BC_RDA}" ]] || die "Missing legacy BC assignment RDA: ${BC_RDA}"
[[ -f "${FEATURE_REF}" ]] || die "Missing feature reference: ${FEATURE_REF}"
[[ -f "${LEGACY_GEM_MAP}" ]] || die "Missing legacy GEM-group map: ${LEGACY_GEM_MAP}"
[[ -d "${AGGR_OUTS}" ]] || die "Missing aggregate outs directory: ${AGGR_OUTS}"
[[ -f "${AGGR_OUTS}/aggregation.csv" ]] || die "Missing Cell Ranger aggregation CSV: ${AGGR_OUTS}/aggregation.csv"

mkdir -p "$(dirname "${OUTPUT_TSV}")" "$(dirname "${SUMMARY_TSV}")" "${PROJECT_DIR}/logs"

"${PYTHON}" "${PROJECT_DIR}/scripts/map_legacy_bc_assignments.py" \
    --bc-rda "${BC_RDA}" \
    --matrix-dir "${AGGR_OUTS}" \
    --feature-ref "${FEATURE_REF}" \
    --aggregation-csv "${AGGR_OUTS}/aggregation.csv" \
    --sample-to-legacy-gem "${LEGACY_GEM_MAP}" \
    --output "${OUTPUT_TSV}" \
    --summary-output "${SUMMARY_TSV}" \
    --output-id "${OUTPUT_ID}" \
    --timepoint "${TIMEPOINT}"
