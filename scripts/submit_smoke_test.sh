#!/usr/bin/env bash

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-$(pwd)}"
export PROJECT_DIR

export SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PROJECT_DIR}/config/samples_smoke.tsv}"
export OUT_DIR="${OUT_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK_smoke}"
export CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT:-/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp_smoke}"
export CREATE_BAM="${CREATE_BAM:-false}"
export ENABLE_FEATURE_BARCODES="${ENABLE_FEATURE_BARCODES:-false}"
export COUNT_GUIDES_FROM_FASTQS="${COUNT_GUIDES_FROM_FASTQS:-true}"

bash "${PROJECT_DIR}/scripts/submit_full_preprocessing.sh"
