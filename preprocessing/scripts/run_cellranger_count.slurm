#!/usr/bin/env bash
#SBATCH --job-name=HT29_TReK_CR
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=72:00:00
#SBATCH --output=preprocessing/logs/%x_%A_%a.out
#SBATCH --error=preprocessing/logs/%x_%A_%a.err
#SBATCH --array=0-0

set -euo pipefail

MODE="${1:-run}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_PROJECT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"

PROJECT_DIR="${PROJECT_DIR:-${DEFAULT_PROJECT_DIR}}"
PREPROCESSING_DIR="${PREPROCESSING_DIR:-${PROJECT_DIR}/preprocessing}"
FASTQ_ROOT="${FASTQ_ROOT:-${FASTQ_DIR:-/groups/ac2248_gp/shares/HT29_TReK_fastq}}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PREPROCESSING_DIR}/config/samples.tsv}"

CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT:-/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp}"
PROJECT_OUTPUT_DIR="${PROJECT_OUTPUT_DIR:-${PREPROCESSING_DIR}/cellranger_out}"
PREPROCESSED_DATA_DIR="${PREPROCESSED_DATA_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"

AGGR_SET="${AGGR_SET:-1d}"
AGGR_ID="${AGGR_ID:-HT29_${AGGR_SET}}"
AGGR_RUN_ROOT="${AGGR_RUN_ROOT:-${PREPROCESSED_DATA_DIR}}"
AGGR_LINK_DIR="${AGGR_LINK_DIR:-${PREPROCESSING_DIR}/cellranger_aggr}"
AGGR_CSV_DIR="${AGGR_CSV_DIR:-${PREPROCESSING_DIR}/config}"
AGGR_NORMALIZE="${AGGR_NORMALIZE:-none}"

LOG_DIR="${LOG_DIR:-${PREPROCESSING_DIR}/logs}"
DETECTED_SAMPLES="${DETECTED_SAMPLES:-${PREPROCESSING_DIR}/config/detected_fastq_samples.tsv}"

CELLRANGER_MODULE="${CELLRANGER_MODULE:-cellranger/9.0.0}"
TRANSCRIPTOME="${TRANSCRIPTOME:-/groups/ac2248_gp/shares/sequencing_alignment/genomes/refdata-gex-GRCh38-2024-A}"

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
  bash preprocessing/scripts/run_cellranger_count.slurm inspect
  sbatch --array=0-14 preprocessing/scripts/run_cellranger_count.slurm
  sbatch --export=ALL,AGGR_SET=1d preprocessing/scripts/run_cellranger_count.slurm aggr
  sbatch --export=ALL,AGGR_SET=4d preprocessing/scripts/run_cellranger_count.slurm aggr

Modes:
  inspect  Summarize FASTQ sample directories under FASTQ_ROOT.
  run      Run one cellranger count job selected by SLURM_ARRAY_TASK_ID.
  aggr     Run cellranger aggr for AGGR_SET=1d or AGGR_SET=4d.

Important environment variables:
  FASTQ_ROOT             FASTQ root with 1d/ and 4d/ sample subdirectories.
  TRANSCRIPTOME          Cell Ranger-compatible transcriptome reference.
  CELLRANGER_RUN_ROOT    Group-share root for per-sample count outputs.
  PROJECT_OUTPUT_DIR     Project-side symlink directory for count outputs.
  PREPROCESSED_DATA_DIR  Root for final 1d/4d aggregate matrices.
  CREATE_BAM             true or false. Default: false.
  AGGR_SET               1d or 4d for aggr mode. Default: 1d.
USAGE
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
    awk -F '\t' '
        $0 ~ /^#/ { next }
        $0 ~ /^[[:space:]]*$/ { next }
        $1 == "cellranger_id" { next }
        { n++ }
        END { print n + 0 }
    ' "${SAMPLE_MANIFEST}"
}

manifest_row_for_task() {
    local task_index="$1"
    awk -F '\t' -v idx="${task_index}" '
        $0 ~ /^#/ { next }
        $0 ~ /^[[:space:]]*$/ { next }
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

validate_manifest() {
    [[ -f "${SAMPLE_MANIFEST}" ]] || die "Missing sample manifest: ${SAMPLE_MANIFEST}"
    [[ "$(manifest_row_count)" -gt 0 ]] || die "No runnable rows found in ${SAMPLE_MANIFEST}"
}

load_cellranger() {
    if command -v module >/dev/null 2>&1; then
        module purge
        module load "${CELLRANGER_MODULE}"
    else
        log "The 'module' command is not available; assuming cellranger is already on PATH."
    fi

    command -v cellranger >/dev/null 2>&1 || die "cellranger is not on PATH after loading ${CELLRANGER_MODULE}"
    local version
    version="$(cellranger --version 2>/dev/null || true)"
    [[ -n "${version}" ]] || version="$(cellranger count --version 2>/dev/null || true)"
    log "Using ${version:-cellranger on PATH}"
}

inspect_fastqs() {
    [[ -d "${FASTQ_ROOT}" ]] || die "FASTQ_ROOT does not exist: ${FASTQ_ROOT}"
    mkdir -p "$(dirname "${DETECTED_SAMPLES}")"

    log "Scanning FASTQ files in ${FASTQ_ROOT}"
    {
        printf 'timepoint\tfastq_sample\tfastq_dir\tfastq_file_count\n'
        find "${FASTQ_ROOT}" -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' \) -print \
            | awk -v OFS='\t' '
                {
                    path = $0
                    n = split(path, a, "/")
                    file = a[n]
                    fastq_dir = substr(path, 1, length(path) - length(file) - 1)
                    timepoint = a[n - 2]
                    sample = file
                    sub(/(_S[0-9]+)?_L[0-9]{3}_(R1|R2|I1|I2)_[0-9]{3}\.f(ast)?q\.gz$/, "", sample)
                    key = timepoint OFS sample OFS fastq_dir
                    count[key]++
                }
                END {
                    for (key in count) {
                        print key, count[key]
                    }
                }
            ' | sort -k1,1 -k2,2
    } > "${DETECTED_SAMPLES}"

    [[ -s "${DETECTED_SAMPLES}" ]] || die "No FASTQ sample names were detected in ${FASTQ_ROOT}"
    log "Wrote detected sample table to ${DETECTED_SAMPLES}"
    column -t -s $'\t' "${DETECTED_SAMPLES}" || cat "${DETECTED_SAMPLES}"
}

resolve_fastq_dir() {
    local timepoint="$1"
    local fastq_sample="$2"
    local fastq_dir="$3"

    if [[ -z "${fastq_dir}" || "${fastq_dir}" == "NA" || "${fastq_dir}" == "." || "${fastq_dir}" == "AUTO" ]]; then
        printf '%s/%s/%s\n' "${FASTQ_ROOT}" "${timepoint}" "${fastq_sample}"
    else
        printf '%s\n' "${fastq_dir}"
    fi
}

count_matching_fastqs() {
    local fastq_dir="$1"
    local pattern="$2"
    find "${fastq_dir}" -maxdepth 1 -type f \( -name "${pattern}.fastq.gz" -o -name "${pattern}.fq.gz" \) \
        | wc -l \
        | awk '{ print $1 }'
}

validate_gene_expression_fastqs() {
    local fastq_dir="$1"
    local fastq_sample="$2"

    [[ -d "${fastq_dir}" ]] || die "FASTQ directory does not exist: ${fastq_dir}"

    local total_count r1_count r2_count i1_count
    total_count="$(find "${fastq_dir}" -maxdepth 1 -type f \( -name '*.fastq.gz' -o -name '*.fq.gz' \) | wc -l | awk '{ print $1 }')"
    r1_count="$(count_matching_fastqs "${fastq_dir}" "${fastq_sample}*_R1_*")"
    r2_count="$(count_matching_fastqs "${fastq_dir}" "${fastq_sample}*_R2_*")"
    i1_count="$(count_matching_fastqs "${fastq_dir}" "${fastq_sample}*_I1_*")"

    [[ "${r1_count}" -gt 0 ]] || die "No R1 FASTQs found for sample ${fastq_sample} in ${fastq_dir}"
    [[ "${r2_count}" -gt 0 ]] || die "No R2 FASTQs found for sample ${fastq_sample} in ${fastq_dir}"
    log "FASTQ check for ${fastq_sample}: ${total_count} files (${r1_count} R1, ${r2_count} R2, ${i1_count} I1)"
}

link_project_output() {
    local cellranger_id="$1"
    local target="${CELLRANGER_RUN_ROOT}/${cellranger_id}"
    local link="${PROJECT_OUTPUT_DIR}/${cellranger_id}"

    mkdir -p "${PROJECT_OUTPUT_DIR}"
    if [[ -L "${link}" ]]; then
        ln -sfn "${target}" "${link}"
    elif [[ -e "${link}" ]]; then
        log "Project output path already exists and is not a symlink: ${link}"
        log "Leaving it untouched. Cell Ranger output is at ${target}"
    else
        ln -s "${target}" "${link}"
    fi
}

validate_count_inputs() {
    validate_manifest
    [[ -d "${TRANSCRIPTOME}" ]] || die "TRANSCRIPTOME directory does not exist: ${TRANSCRIPTOME}"
    [[ "${CREATE_BAM}" == "true" || "${CREATE_BAM}" == "false" ]] || die "CREATE_BAM must be true or false"
    mkdir -p "${CELLRANGER_RUN_ROOT}" "${PROJECT_OUTPUT_DIR}" "${LOG_DIR}"
}

run_cellranger_for_task() {
    validate_count_inputs
    load_cellranger

    local row_count task_index row
    row_count="$(manifest_row_count)"
    task_index="${SLURM_ARRAY_TASK_ID:-0}"
    [[ "${task_index}" =~ ^[0-9]+$ ]] || die "SLURM_ARRAY_TASK_ID must be numeric: ${task_index}"
    [[ "${task_index}" -lt "${row_count}" ]] || die "SLURM_ARRAY_TASK_ID=${task_index} but manifest has ${row_count} rows"

    row="$(manifest_row_for_task "${task_index}")"
    [[ -n "${row}" ]] || die "Could not read row ${task_index} from ${SAMPLE_MANIFEST}"

    local cellranger_id timepoint fastq_dir gex_fastq_sample ignored
    IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample ignored <<< "${row}"

    [[ -n "${cellranger_id}" ]] || die "cellranger_id is empty in manifest row ${task_index}"
    [[ -n "${timepoint}" ]] || die "timepoint is empty for ${cellranger_id}"
    [[ -n "${gex_fastq_sample}" ]] || die "gex_fastq_sample is empty for ${cellranger_id}"

    local run_output="${CELLRANGER_RUN_ROOT}/${cellranger_id}"
    local matrix_dir="${run_output}/outs/filtered_feature_bc_matrix"
    local output_matrix="${matrix_dir}/matrix.mtx.gz"
    local bam_path="${run_output}/outs/possorted_genome_bam.bam"

    if [[ -s "${output_matrix}" ]]; then
        log "Output already exists for ${cellranger_id}: ${output_matrix}"
        link_project_output "${cellranger_id}"
        if [[ "${CREATE_BAM}" == "true" && ! -s "${bam_path}" ]]; then
            die "Matrix exists but BAM is missing: ${bam_path}. Remove ${run_output} and rerun with CREATE_BAM=true if a BAM is required."
        fi
        log "Skipping completed sample ${cellranger_id}"
        exit 0
    fi

    [[ ! -e "${run_output}" ]] || die "Existing incomplete output directory found: ${run_output}. Move or remove it before rerunning."

    fastq_dir="$(resolve_fastq_dir "${timepoint}" "${gex_fastq_sample}" "${fastq_dir}")"
    validate_gene_expression_fastqs "${fastq_dir}" "${gex_fastq_sample}"

    cd "${CELLRANGER_RUN_ROOT}"

    local -a cmd
    cmd=(
        cellranger count
        --id="${cellranger_id}"
        --transcriptome="${TRANSCRIPTOME}"
        --fastqs="${fastq_dir}"
        --sample="${gex_fastq_sample}"
        --localcores="${LOCALCORES}"
        --localmem="${LOCALMEM}"
        --create-bam="${CREATE_BAM}"
    )

    [[ -z "${EXPECT_CELLS}" ]] || cmd+=(--expect-cells="${EXPECT_CELLS}")
    [[ -z "${FORCE_CELLS}" ]] || cmd+=(--force-cells="${FORCE_CELLS}")

    log "Running Cell Ranger count for ${cellranger_id}"
    printf 'Command:'
    printf ' %q' "${cmd[@]}"
    printf '\n'

    "${cmd[@]}"

    [[ -s "${matrix_dir}/matrix.mtx.gz" ]] || die "Cell Ranger finished, but matrix.mtx.gz was not found in ${matrix_dir}"
    [[ -s "${matrix_dir}/features.tsv.gz" ]] || die "Cell Ranger finished, but features.tsv.gz was not found in ${matrix_dir}"
    [[ -s "${matrix_dir}/barcodes.tsv.gz" ]] || die "Cell Ranger finished, but barcodes.tsv.gz was not found in ${matrix_dir}"

    link_project_output "${cellranger_id}"
    log "Cell Ranger completed successfully for ${cellranger_id}"
    log "Filtered gene x cell UMI matrix: ${matrix_dir}"
    log "Molecule info: ${run_output}/outs/molecule_info.h5"
    log "Web summary: ${run_output}/outs/web_summary.html"
    if [[ "${CREATE_BAM}" == "true" ]]; then
        [[ -s "${bam_path}" ]] || die "CREATE_BAM=true, but BAM was not found: ${bam_path}"
        log "BAM in group-share output: ${bam_path}"
    fi
}

write_aggr_csv() {
    mkdir -p "${AGGR_CSV_DIR}"
    [[ "${AGGR_SET}" == "1d" || "${AGGR_SET}" == "4d" ]] || die "AGGR_SET must be 1d or 4d"

    local csv_file="${AGGR_CSV_DIR}/cellranger_aggr_${AGGR_SET}.csv"
    local tmp_file="${csv_file}.tmp"
    local count=0

    printf 'sample_id,molecule_h5\n' > "${tmp_file}"
    while IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample ignored; do
        if [[ "${timepoint}" != "${AGGR_SET}" ]]; then
            continue
        fi

        local molecule_h5="${CELLRANGER_RUN_ROOT}/${cellranger_id}/outs/molecule_info.h5"
        [[ -s "${molecule_h5}" ]] || die "Missing molecule_info.h5 for aggr input ${cellranger_id}: ${molecule_h5}"
        printf '%s,%s\n' "${cellranger_id}" "${molecule_h5}" >> "${tmp_file}"
        count=$((count + 1))
    done < <(manifest_rows)

    [[ "${count}" -gt 0 ]] || die "No manifest rows matched AGGR_SET=${AGGR_SET}"
    mv "${tmp_file}" "${csv_file}"
    printf '%s\n' "${csv_file}"
}

link_aggr_output() {
    local aggr_id="$1"
    local target="${AGGR_RUN_ROOT}/${aggr_id}"
    local link="${AGGR_LINK_DIR}/${aggr_id}"

    mkdir -p "${AGGR_LINK_DIR}"
    if [[ -L "${link}" ]]; then
        ln -sfn "${target}" "${link}"
    elif [[ -e "${link}" ]]; then
        log "Aggregate output path already exists and is not a symlink: ${link}"
        log "Leaving it untouched. Cell Ranger aggr output is at ${target}"
    else
        ln -s "${target}" "${link}"
    fi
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

run_aggr() {
    validate_manifest
    [[ "${SLURM_ARRAY_TASK_ID:-0}" == "0" ]] || {
        log "aggr mode should run as a single task; exiting array task ${SLURM_ARRAY_TASK_ID}"
        exit 0
    }

    mkdir -p "${AGGR_RUN_ROOT}" "${AGGR_LINK_DIR}" "${LOG_DIR}"
    load_cellranger

    local aggr_csv out_dir matrix_dir output_matrix
    aggr_csv="$(write_aggr_csv)"
    out_dir="${AGGR_RUN_ROOT}/${AGGR_ID}/outs"

    if matrix_dir="$(aggr_filtered_matrix_dir "${out_dir}")"; then
        output_matrix="${matrix_dir}/matrix.mtx.gz"
        log "Aggregate output already exists: ${output_matrix}"
        link_aggr_output "${AGGR_ID}"
        exit 0
    fi

    [[ ! -e "${AGGR_RUN_ROOT}/${AGGR_ID}" ]] || die "Existing incomplete aggr output found: ${AGGR_RUN_ROOT}/${AGGR_ID}"

    cd "${AGGR_RUN_ROOT}"

    local -a cmd
    cmd=(
        cellranger aggr
        --id="${AGGR_ID}"
        --csv="${aggr_csv}"
        --normalize="${AGGR_NORMALIZE}"
        --localcores="${LOCALCORES}"
        --localmem="${LOCALMEM}"
    )

    log "Running Cell Ranger aggr for AGGR_SET=${AGGR_SET}"
    printf 'Command:'
    printf ' %q' "${cmd[@]}"
    printf '\n'

    "${cmd[@]}"

    if ! matrix_dir="$(aggr_filtered_matrix_dir "${out_dir}")"; then
        die "Cell Ranger aggr finished, but matrix.mtx.gz was not found under ${out_dir}/filtered_feature_bc_matrix or ${out_dir}/count/filtered_feature_bc_matrix"
    fi

    link_aggr_output "${AGGR_ID}"
    log "Cell Ranger aggr completed successfully for ${AGGR_ID}"
    log "Aggregated filtered gene x cell UMI matrix: ${matrix_dir}"
}

case "${MODE}" in
    inspect)
        inspect_fastqs
        ;;
    run)
        run_cellranger_for_task
        ;;
    aggr)
        run_aggr
        ;;
    help|-h|--help)
        usage
        ;;
    *)
        usage
        die "Unknown mode: ${MODE}"
        ;;
esac
