#!/usr/bin/env bash
# Submit only feature counting; existing GEX outputs remain the cell reference.
set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
export PROJECT_ROOT
FEATURE_MANIFEST="${FEATURE_MANIFEST:-${PROJECT_ROOT}/preprocessing/config/feature_samples.tsv}"
export FEATURE_MANIFEST
: "${UMI_LENGTH:?Confirm chemistry, then set UMI_LENGTH (do not infer it from read length alone)}"
export UMI_LENGTH
PYTHON="${PYTHON:-python3}"
"${PYTHON}" -c 'from umi_tools import UMIClusterer'
rows="$(awk 'NR > 1 && NF {n++} END {print n+0}' "${FEATURE_MANIFEST}")"
[[ "${rows}" -gt 0 ]] || exit 1
mkdir -p "${PROJECT_ROOT}/preprocessing/logs"
printf 'Manifest: %s; libraries: %s; array: %s\n' "${FEATURE_MANIFEST}" "${rows}" "${FEATURE_ARRAY:-0-$((rows - 1))}"
# Pass scheduler options explicitly, e.g. --partition=... --account=... .
sbatch --chdir="${PROJECT_ROOT}" --export=ALL \
    --array="${FEATURE_ARRAY:-0-$((rows - 1))}" "$@" \
    "${PROJECT_ROOT}/preprocessing/scripts/run_feature_counts.slurm"
