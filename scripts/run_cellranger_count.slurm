#!/usr/bin/env bash
#SBATCH --job-name=HT29_TReK_CR
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=72:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=0-0

set -euo pipefail

MODE="${1:-run}"

FASTQ_DIR="${FASTQ_DIR:-/groups/ac2248_gp/shares/HT29_TReK_fastq}"
PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
OUT_DIR="${OUT_DIR:-${PROJECT_DIR}/cellranger_out}"
LOG_DIR="${LOG_DIR:-${PROJECT_DIR}/logs}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PROJECT_DIR}/config/samples.tsv}"
DETECTED_SAMPLES="${DETECTED_SAMPLES:-${PROJECT_DIR}/config/detected_fastq_samples.txt}"

CELLRANGER_MODULE="${CELLRANGER_MODULE:-cellranger/9.0.0}"
TRANSCRIPTOME="${TRANSCRIPTOME:-/path/to/refdata-gex-GRCh38-2020-A}"

LOCALCORES="${LOCALCORES:-${SLURM_CPUS_PER_TASK:-16}}"
LOCALMEM="${LOCALMEM:-120}"
CREATE_BAM="${CREATE_BAM:-false}"

EXPECT_CELLS="${EXPECT_CELLS:-}"
FORCE_CELLS="${FORCE_CELLS:-}"

log() {
    printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

usage() {
    cat <<'USAGE'
Usage:
  bash scripts/run_cellranger_count.slurm inspect
  sbatch --array=0-N scripts/run_cellranger_count.slurm

Modes:
  inspect   List FASTQ sample names detected in FASTQ_DIR and write config/detected_fastq_samples.txt.
  run       Run one Cell Ranger count job selected by SLURM_ARRAY_TASK_ID from config/samples.tsv.

Important environment variables:
  FASTQ_DIR       Directory containing demultiplexed FASTQ files.
  TRANSCRIPTOME   Cell Ranger-compatible transcriptome reference directory.
  OUT_DIR         Directory where Cell Ranger output folders will be written.
  CREATE_BAM      true or false. Use true only if you need BAM files.
USAGE
}

inspect_fastqs() {
    [[ -d "${FASTQ_DIR}" ]] || die "FASTQ_DIR does not exist: ${FASTQ_DIR}"
    mkdir -p "$(dirname "${DETECTED_SAMPLES}")"

    log "Scanning FASTQ files in ${FASTQ_DIR}"
    find "${FASTQ_DIR}" -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' \) -print \
        | sed -E 's#.*/##' \
        | sed -E 's/_S[0-9]+_L[0-9]+_R[12]_001\.f(ast)?q\.gz$//' \
        | sed -E 's/_L[0-9]+_R[12]_001\.f(ast)?q\.gz$//' \
        | sed -E 's/_R[12]_001\.f(ast)?q\.gz$//' \
        | sort -u > "${DETECTED_SAMPLES}"

    [[ -s "${DETECTED_SAMPLES}" ]] || die "No FASTQ sample names were detected in ${FASTQ_DIR}"

    log "Detected FASTQ sample names:"
    cat "${DETECTED_SAMPLES}"
    log "Wrote detected sample names to ${DETECTED_SAMPLES}"
    log "Edit ${SAMPLE_MANIFEST}, then submit with: sbatch --array=0-N scripts/run_cellranger_count.slurm"
}

load_cellranger() {
    if command -v module >/dev/null 2>&1; then
        module purge
        module load "${CELLRANGER_MODULE}"
    else
        log "The 'module' command is not available; assuming cellranger is already on PATH."
    fi

    command -v cellranger >/dev/null 2>&1 || die "cellranger is not on PATH after loading ${CELLRANGER_MODULE}"
    log "Using $(cellranger count --version)"
}

manifest_row_count() {
    awk -F '\t' '
        $0 ~ /^#/ { next }
        NF == 0 { next }
        $1 == "cellranger_id" { next }
        { n++ }
        END { print n + 0 }
    ' "${SAMPLE_MANIFEST}"
}

manifest_row_for_task() {
    local task_index="$1"
    awk -F '\t' -v idx="${task_index}" '
        $0 ~ /^#/ { next }
        NF == 0 { next }
        $1 == "cellranger_id" { next }
        {
            if (n == idx) {
                print
                exit
            }
            n++
        }
    ' "${SAMPLE_MANIFEST}"
}

validate_common_inputs() {
    [[ -d "${FASTQ_DIR}" ]] || die "FASTQ_DIR does not exist: ${FASTQ_DIR}"
    [[ -f "${SAMPLE_MANIFEST}" ]] || die "Missing sample manifest: ${SAMPLE_MANIFEST}"
    [[ "${TRANSCRIPTOME}" != "/path/to/refdata-gex-GRCh38-2020-A" ]] || die "Edit TRANSCRIPTOME in this script or pass it as an environment variable."
    [[ -d "${TRANSCRIPTOME}" ]] || die "TRANSCRIPTOME directory does not exist: ${TRANSCRIPTOME}"
    [[ "${CREATE_BAM}" == "true" || "${CREATE_BAM}" == "false" ]] || die "CREATE_BAM must be true or false"
    mkdir -p "${OUT_DIR}" "${LOG_DIR}"
}

run_cellranger_for_task() {
    validate_common_inputs
    load_cellranger

    local row_count task_index row
    row_count="$(manifest_row_count)"
    [[ "${row_count}" -gt 0 ]] || die "No runnable rows found in ${SAMPLE_MANIFEST}"

    task_index="${SLURM_ARRAY_TASK_ID:-0}"
    [[ "${task_index}" -lt "${row_count}" ]] || die "SLURM_ARRAY_TASK_ID=${task_index} but manifest has ${row_count} rows"

    row="$(manifest_row_for_task "${task_index}")"
    [[ -n "${row}" ]] || die "Could not read row ${task_index} from ${SAMPLE_MANIFEST}"

    local cellranger_id gex_fastq_sample libraries_csv feature_ref ignored
    IFS=$'\t' read -r cellranger_id gex_fastq_sample libraries_csv feature_ref ignored <<< "${row}"

    libraries_csv="${libraries_csv:-NA}"
    feature_ref="${feature_ref:-NA}"

    [[ -n "${cellranger_id}" ]] || die "cellranger_id is empty in manifest row ${task_index}"

    local output_matrix="${OUT_DIR}/${cellranger_id}/outs/filtered_feature_bc_matrix/matrix.mtx.gz"
    if [[ -s "${output_matrix}" ]]; then
        log "Output already exists for ${cellranger_id}: ${output_matrix}"
        log "Skipping. Delete or move ${OUT_DIR}/${cellranger_id} if you need to rerun from scratch."
        exit 0
    fi

    cd "${OUT_DIR}"

    local -a cmd
    cmd=(
        cellranger count
        --id="${cellranger_id}"
        --transcriptome="${TRANSCRIPTOME}"
        --localcores="${LOCALCORES}"
        --localmem="${LOCALMEM}"
        --create-bam="${CREATE_BAM}"
    )

    if [[ "${libraries_csv}" != "NA" && -n "${libraries_csv}" ]]; then
        [[ -f "${libraries_csv}" ]] || die "libraries_csv does not exist: ${libraries_csv}"
        [[ "${feature_ref}" != "NA" && -n "${feature_ref}" ]] || die "feature_ref is required when libraries_csv is provided"
        [[ -f "${feature_ref}" ]] || die "feature_ref does not exist: ${feature_ref}"
        cmd+=(--libraries="${libraries_csv}" --feature-ref="${feature_ref}")
    else
        [[ -n "${gex_fastq_sample}" && "${gex_fastq_sample}" != "NA" ]] || die "gex_fastq_sample is required for gene-expression-only mode"
        cmd+=(--fastqs="${FASTQ_DIR}" --sample="${gex_fastq_sample}")
    fi

    [[ -z "${EXPECT_CELLS}" ]] || cmd+=(--expect-cells="${EXPECT_CELLS}")
    [[ -z "${FORCE_CELLS}" ]] || cmd+=(--force-cells="${FORCE_CELLS}")

    log "Running Cell Ranger for ${cellranger_id}"
    printf 'Command:'
    printf ' %q' "${cmd[@]}"
    printf '\n'

    "${cmd[@]}"

    local matrix_dir="${OUT_DIR}/${cellranger_id}/outs/filtered_feature_bc_matrix"
    [[ -s "${matrix_dir}/matrix.mtx.gz" ]] || die "Cell Ranger finished, but matrix.mtx.gz was not found in ${matrix_dir}"
    [[ -s "${matrix_dir}/features.tsv.gz" ]] || die "Cell Ranger finished, but features.tsv.gz was not found in ${matrix_dir}"
    [[ -s "${matrix_dir}/barcodes.tsv.gz" ]] || die "Cell Ranger finished, but barcodes.tsv.gz was not found in ${matrix_dir}"

    log "Cell Ranger completed successfully for ${cellranger_id}"
    log "Filtered gene x cell UMI matrix: ${matrix_dir}"
    log "Raw unfiltered matrix: ${OUT_DIR}/${cellranger_id}/outs/raw_feature_bc_matrix"
    log "Web summary: ${OUT_DIR}/${cellranger_id}/outs/web_summary.html"

    if [[ "${CREATE_BAM}" == "true" ]]; then
        log "BAM: ${OUT_DIR}/${cellranger_id}/outs/possorted_genome_bam.bam"
    fi
}

case "${MODE}" in
    inspect)
        inspect_fastqs
        ;;
    run)
        run_cellranger_for_task
        ;;
    help|-h|--help)
        usage
        ;;
    *)
        usage
        die "Unknown mode: ${MODE}"
        ;;
esac
