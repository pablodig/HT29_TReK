#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

PROJECT_DIR="${PROJECT_DIR:-${DEFAULT_PROJECT_DIR}}"
PREPROCESSING_DIR="${PREPROCESSING_DIR:-${PROJECT_DIR}/preprocessing}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PREPROCESSING_DIR}/config/samples.tsv}"
CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT:-/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp}"
DRY_RUN=true

usage() {
    cat <<'USAGE'
Usage:
  bash preprocessing/scripts/cleanup_failed_cellranger_runs.sh
  bash preprocessing/scripts/cleanup_failed_cellranger_runs.sh --yes

By default this prints the Cell Ranger sample directories that would be removed.
Pass --yes to remove them.

Use this after failed preflight runs, or after a successful full workflow once
cellranger aggr and legacy guide-assignment outputs have already been written.
Do not clean this root between cellranger count and cellranger aggr.

Environment variables:
  PROJECT_DIR            Repo root. Default: inferred from this script path.
  SAMPLE_MANIFEST        Sample manifest. Default: preprocessing/config/samples.tsv.
  CELLRANGER_RUN_ROOT    Cell Ranger run root to clean.
USAGE
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

manifest_sample_ids() {
    awk -F '\t' '
        $0 ~ /^#/ { next }
        $0 ~ /^[[:space:]]*$/ { next }
        $1 == "cellranger_id" { next }
        { print $1 }
    ' "${SAMPLE_MANIFEST}"
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --yes)
            DRY_RUN=false
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            usage
            die "Unknown argument: $1"
            ;;
    esac
done

[[ -f "${SAMPLE_MANIFEST}" ]] || die "Missing sample manifest: ${SAMPLE_MANIFEST}"
[[ -d "${CELLRANGER_RUN_ROOT}" ]] || die "Cell Ranger run root does not exist: ${CELLRANGER_RUN_ROOT}"

if [[ "${DRY_RUN}" == "true" ]]; then
    printf 'Dry run. These existing sample directories would be removed:\n'
else
    printf 'WARNING: this should be run only after failed count jobs or after downstream aggr/legacy-assignment jobs are complete.\n'
    printf 'Removing existing sample directories from %s\n' "${CELLRANGER_RUN_ROOT}"
fi

found=0
while IFS= read -r sample_id; do
    [[ -n "${sample_id}" ]] || continue
    sample_dir="${CELLRANGER_RUN_ROOT}/${sample_id}"
    if [[ ! -e "${sample_dir}" ]]; then
        continue
    fi
    [[ -d "${sample_dir}" ]] || die "Refusing to remove non-directory path: ${sample_dir}"
    case "${sample_dir}" in
        "${CELLRANGER_RUN_ROOT}"/HT29_*) ;;
        *) die "Refusing to remove unexpected path: ${sample_dir}" ;;
    esac
    found=$((found + 1))
    if [[ "${DRY_RUN}" == "true" ]]; then
        printf '%s\n' "${sample_dir}"
    else
        rm -rf "${sample_dir}"
        printf 'removed %s\n' "${sample_dir}"
    fi
done < <(manifest_sample_ids)

if [[ "${found}" -eq 0 ]]; then
    printf 'No matching sample directories found under %s\n' "${CELLRANGER_RUN_ROOT}"
fi
