#!/usr/bin/env bash
# Submit feature counts followed by Fishash; existing GEX and legacy calls stay intact.
set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
export PROJECT_ROOT
FEATURE_MANIFEST="${FEATURE_MANIFEST:-${PROJECT_ROOT}/preprocessing/config/feature_samples.tsv}"
export FEATURE_MANIFEST
stage="${FEATURE_STAGE:-all}"
[[ "${stage}" == all || "${stage}" == count || "${stage}" == fishash ]] || { echo 'FEATURE_STAGE must be all, count, or fishash' >&2; exit 1; }
PYTHON="${PYTHON:-python3}"
if [[ "${stage}" != fishash ]]; then
    : "${UMI_LENGTH:?Explicitly set UMI_LENGTH; standard v3 feature layout uses 12}"
    export UMI_LENGTH
    "${PYTHON}" -c 'from umi_tools import UMIClusterer'
    table="${BARCODE_TRANSLATION_TABLE:-/apps/ohpc/pub/apps/cellranger/9.0.0/lib/python/cellranger/barcodes/translation/3M-february-2018_NXT.txt.gz}"
    [[ -r "${table}" ]] || { echo "Cannot read translation table: ${table}" >&2; exit 1; }
fi
if [[ "${stage}" != count ]]; then
    [[ "${BARCODE_MODE:-nxt-to-tru}" == nxt-to-tru ]] || { echo 'Fishash requires translated counts' >&2; exit 1; }
    "${RSCRIPT:-Rscript}" "${PROJECT_ROOT}/preprocessing/scripts/run_fishash.R" --check
fi
rows="$(awk 'NR > 1 && NF {n++} END {print n+0}' "${FEATURE_MANIFEST}")"
[[ "${rows}" -gt 0 ]] || exit 1
mkdir -p "${PROJECT_ROOT}/preprocessing/logs"
printf 'Manifest: %s; libraries: %s; array: %s\n' "${FEATURE_MANIFEST}" "${rows}" "${FEATURE_ARRAY:-0-$((rows - 1))}"
# Pass scheduler options explicitly, e.g. --partition=... --account=... .
dependency=()
if [[ "${stage}" != fishash ]]; then
    job="$(sbatch --parsable --chdir="${PROJECT_ROOT}" --export=ALL \
        --array="${FEATURE_ARRAY:-0-$((rows - 1))}" "$@" \
        "${PROJECT_ROOT}/preprocessing/scripts/run_feature_counts.slurm")"
    job="${job%%;*}"
    printf 'Feature-count array: %s\n' "${job}"
    dependency=("--dependency=afterok:${job}" "--kill-on-invalid-dep=yes")
fi
if [[ "${stage}" != count ]]; then
    sbatch --chdir="${PROJECT_ROOT}" --export=ALL "${dependency[@]}" \
        --array="${FEATURE_ARRAY:-0-$((rows - 1))}" "$@" \
        "${PROJECT_ROOT}/preprocessing/scripts/run_fishash.slurm"
fi
