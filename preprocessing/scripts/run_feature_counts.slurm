#!/usr/bin/env bash
#SBATCH --job-name=HT29_features
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=preprocessing/logs/%x_%A_%a.out
#SBATCH --error=preprocessing/logs/%x_%A_%a.err

set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
DATA_ROOT="${DATA_ROOT:-/groups/ac2248_gp/pd2853/data/HT29_TReK_AJ065G_salvaged}"
FEATURE_FASTQ_ROOT="${FEATURE_FASTQ_ROOT:-/groups/ac2248_gp/pd2853/data/HT29_TReK_features_fastq}"
FEATURE_MANIFEST="${FEATURE_MANIFEST:-${PROJECT_ROOT}/preprocessing/config/feature_samples.tsv}"
PYTHON="${PYTHON:-python3}"
: "${UMI_LENGTH:?Set UMI_LENGTH from the confirmed feature-library chemistry}"
: "${SLURM_ARRAY_TASK_ID:?Submit through submit_feature_preprocessing.sh}"
library="$(awk -F '\t' -v task_index="${SLURM_ARRAY_TASK_ID}" 'NR == task_index + 2 {print $3}' "${FEATURE_MANIFEST}")"
[[ -n "${library}" ]] || { printf 'Invalid array index\n' >&2; exit 1; }
command=("${PYTHON}" "${PROJECT_ROOT}/preprocessing/scripts/count_feature_barcodes.py" count \
    --manifest "${FEATURE_MANIFEST}" --library "${library}" \
    --data-root "${DATA_ROOT}" --fastq-root "${FEATURE_FASTQ_ROOT}" \
    --output-root "${FEATURE_OUTPUT_ROOT:-${DATA_ROOT}/guide_assignment/feature_counts_v2_nxt_tru}" \
    --barcode-mode "${BARCODE_MODE:-nxt-to-tru}" \
    --translation-table "${BARCODE_TRANSLATION_TABLE:-/apps/ohpc/pub/apps/cellranger/9.0.0/lib/python/cellranger/barcodes/translation/3M-february-2018_NXT.txt.gz}" \
    --barcode-start "${BARCODE_START:-0}" --barcode-length "${BARCODE_LENGTH:-16}" \
    --umi-start "${UMI_START:-16}" --umi-length "${UMI_LENGTH}" \
    --umi-method "${UMI_METHOD:-directional}")
if [[ -n "${SALVAGE_INVOCATION:-}" ]]; then
    command+=(--salvage-invocation "${SALVAGE_INVOCATION}")
fi
"${command[@]}"
