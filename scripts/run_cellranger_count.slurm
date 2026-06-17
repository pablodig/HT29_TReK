#!/usr/bin/env bash
#SBATCH --job-name=HT29_TReK_CR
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

FASTQ_ROOT="${FASTQ_ROOT:-${FASTQ_DIR:-/groups/ac2248_gp/shares/HT29_TReK_fastq}}"
PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"

# When CREATE_BAM=true, Cell Ranger writes large alignment BAMs inside each
# count output. To keep those large files off the project working tree, count
# jobs run under this group-share root and the project receives symlinks in
# PROJECT_OUTPUT_DIR.
CELLRANGER_RUN_ROOT="${CELLRANGER_RUN_ROOT:-/groups/ac2248_gp/shares/HT29_TReK_cellranger_runs_tmp}"
PROJECT_OUTPUT_DIR="${PROJECT_OUTPUT_DIR:-${PROJECT_DIR}/cellranger_out}"

PREPROCESSED_DATA_DIR="${PREPROCESSED_DATA_DIR:-/groups/ac2248_gp/pd2853/data/HT29_TReK}"

AGGR_SET="${AGGR_SET:-1d}"
if [[ -z "${AGGR_ID:-}" ]]; then
    AGGR_ID="HT29_${AGGR_SET}"
fi
AGGR_RUN_ROOT="${AGGR_RUN_ROOT:-${PREPROCESSED_DATA_DIR}}"
AGGR_LINK_DIR="${AGGR_LINK_DIR:-${PROJECT_DIR}/cellranger_aggr}"
AGGR_CSV_DIR="${AGGR_CSV_DIR:-${PROJECT_DIR}/config}"
AGGR_NORMALIZE="${AGGR_NORMALIZE:-none}"

LOG_DIR="${LOG_DIR:-${PROJECT_DIR}/logs}"
METADATA_DIR="${METADATA_DIR:-${PROJECT_DIR}/metadata}"
SAMPLE_MANIFEST="${SAMPLE_MANIFEST:-${PROJECT_DIR}/config/samples.tsv}"
DETECTED_SAMPLES="${DETECTED_SAMPLES:-${PROJECT_DIR}/config/detected_fastq_samples.tsv}"
FEATURE_REF_DEFAULT="${FEATURE_REF_DEFAULT:-${PROJECT_DIR}/config/TREK_HT29_Feature_ref_xt.csv}"
LIBRARY_CSV_DIR="${LIBRARY_CSV_DIR:-${PROJECT_DIR}/config/libraries}"
DEFAULT_CRISPR_FASTQ_DIR="${DEFAULT_CRISPR_FASTQ_DIR:-SAME_AS_GEX}"
DEFAULT_CRISPR_FASTQ_SAMPLE="${DEFAULT_CRISPR_FASTQ_SAMPLE:-SAME_AS_GEX}"
ENABLE_FEATURE_BARCODES="${ENABLE_FEATURE_BARCODES:-false}"

CELLRANGER_MODULE="${CELLRANGER_MODULE:-cellranger/9.0.0}"
TRANSCRIPTOME="${TRANSCRIPTOME:-/groups/ac2248_gp/shares/sequencing_alignment/genomes/refdata-gex-GRCh38-2024-A}"

LOCALCORES="${LOCALCORES:-${SLURM_CPUS_PER_TASK:-16}}"
LOCALMEM="${LOCALMEM:-120}"
CREATE_BAM="${CREATE_BAM:-false}"

EXPECT_CELLS="${EXPECT_CELLS:-}"
FORCE_CELLS="${FORCE_CELLS:-}"
WRITE_RAW_BARCODE_METADATA="${WRITE_RAW_BARCODE_METADATA:-false}"
METADATA_SCOPE="${METADATA_SCOPE:-filtered}"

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

is_auto() {
    [[ "${1:-}" == "AUTO" || "${1:-}" == "DEFAULT" ]]
}

is_same_as_gex() {
    [[ "${1:-}" == "SAME_AS_GEX" || "${1:-}" == "SAME" ]]
}

resolve_project_path() {
    local path="$1"
    if is_na "${path}"; then
        printf '%s\n' "${path}"
    elif [[ "${path}" = /* ]]; then
        printf '%s\n' "${path}"
    else
        printf '%s/%s\n' "${PROJECT_DIR}" "${path#./}"
    fi
}

resolve_feature_ref() {
    local feature_ref="$1"
    if is_na "${feature_ref}"; then
        printf 'NA\n'
    elif is_auto "${feature_ref}"; then
        resolve_project_path "${FEATURE_REF_DEFAULT}"
    else
        resolve_project_path "${feature_ref}"
    fi
}

assert_csv_value() {
    local value="$1"
    local label="$2"
    [[ "${value}" != *","* ]] || die "${label} contains a comma, which would break the generated libraries CSV: ${value}"
}

usage() {
    cat <<'USAGE'
Usage:
  bash scripts/run_cellranger_count.slurm inspect
  sbatch --array=0-31 scripts/run_cellranger_count.slurm
  sbatch --export=ALL,AGGR_SET=1d scripts/run_cellranger_count.slurm aggr
  sbatch --export=ALL,AGGR_SET=4d scripts/run_cellranger_count.slurm aggr
  bash scripts/run_cellranger_count.slurm write-metadata
  bash scripts/run_cellranger_count.slurm collect-metadata

Modes:
  inspect           Summarize FASTQ sample directories under FASTQ_ROOT.
  run               Run one cellranger count job selected by SLURM_ARRAY_TASK_ID.
  aggr              Run cellranger aggr for AGGR_SET=1d or 4d.
  write-metadata    Write per-sample barcode annotation from completed outputs.
  collect-metadata  Combine per-sample barcode annotation files.

Important environment variables:
  FASTQ_ROOT             FASTQ root with 1d/ and 4d/ sample subdirectories.
  TRANSCRIPTOME          Cell Ranger-compatible transcriptome reference.
  CELLRANGER_RUN_ROOT    Group-share root for count outputs and BAMs.
  PROJECT_OUTPUT_DIR     Project-side symlink directory for count outputs.
  CREATE_BAM             true or false. Default: false.
  PREPROCESSED_DATA_DIR  Root for final 1d/4d aggregate matrices.
  AGGR_SET               1d or 4d for aggr mode. Default: 1d.
  ENABLE_FEATURE_BARCODES
                         true only when separate CRISPR Guide Capture FASTQs are
                         available and configured. Default: false.
  FEATURE_REF_DEFAULT    Default CRISPR Guide Capture feature reference CSV.
  LIBRARY_CSV_DIR        Directory for generated per-sample libraries CSVs.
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

    local row_count
    row_count="$(manifest_row_count)"
    [[ "${row_count}" -gt 0 ]] || die "No runnable rows found in ${SAMPLE_MANIFEST}"
}

validate_count_inputs() {
    validate_manifest
    [[ -d "${TRANSCRIPTOME}" ]] || die "TRANSCRIPTOME directory does not exist: ${TRANSCRIPTOME}"
    [[ "${CREATE_BAM}" == "true" || "${CREATE_BAM}" == "false" ]] || die "CREATE_BAM must be true or false"
    [[ "${ENABLE_FEATURE_BARCODES}" == "true" || "${ENABLE_FEATURE_BARCODES}" == "false" ]] || die "ENABLE_FEATURE_BARCODES must be true or false"
    mkdir -p "${CELLRANGER_RUN_ROOT}" "${PROJECT_OUTPUT_DIR}" "${LOG_DIR}" "${METADATA_DIR}" "${LIBRARY_CSV_DIR}"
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

    if [[ "${fastq_dir}" == "AUTO" ]] || is_na "${fastq_dir}"; then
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

write_libraries_csv_for_sample() {
    local cellranger_id="$1"
    local timepoint="$2"
    local gex_fastq_dir="$3"
    local gex_fastq_sample="$4"
    local crispr_fastq_dir="$5"
    local crispr_fastq_sample="$6"

    gex_fastq_dir="$(resolve_fastq_dir "${timepoint}" "${gex_fastq_sample}" "${gex_fastq_dir}")"
    validate_gene_expression_fastqs "${gex_fastq_dir}" "${gex_fastq_sample}" >&2

    if is_na "${crispr_fastq_sample}" || is_same_as_gex "${crispr_fastq_sample}"; then
        crispr_fastq_sample="${gex_fastq_sample}"
    fi
    if is_na "${crispr_fastq_dir}" || is_same_as_gex "${crispr_fastq_dir}"; then
        crispr_fastq_dir="${gex_fastq_dir}"
    else
        crispr_fastq_dir="$(resolve_fastq_dir "${timepoint}" "${crispr_fastq_sample}" "${crispr_fastq_dir}")"
    fi

    validate_gene_expression_fastqs "${crispr_fastq_dir}" "${crispr_fastq_sample}" >&2

    if [[ "${gex_fastq_dir}" == "${crispr_fastq_dir}" && "${gex_fastq_sample}" == "${crispr_fastq_sample}" ]]; then
        die "Feature Barcode mode needs a distinct CRISPR Guide Capture FASTQ sample or FASTQ directory for ${cellranger_id}. Cell Ranger rejects duplicate Libraries CSV entries with the same fastq path and sample. Update crispr_fastq_dir/crispr_fastq_sample in ${SAMPLE_MANIFEST}, provide a prebuilt libraries_csv, or run with ENABLE_FEATURE_BARCODES=false."
    fi

    assert_csv_value "${gex_fastq_dir}" "Gene Expression FASTQ directory"
    assert_csv_value "${gex_fastq_sample}" "Gene Expression FASTQ sample"
    assert_csv_value "${crispr_fastq_dir}" "CRISPR FASTQ directory"
    assert_csv_value "${crispr_fastq_sample}" "CRISPR FASTQ sample"

    local csv_file="${LIBRARY_CSV_DIR}/${cellranger_id}.libraries.csv"
    local tmp_file="${csv_file}.tmp"
    mkdir -p "${LIBRARY_CSV_DIR}"
    {
        printf 'fastqs,sample,library_type\n'
        printf '%s,%s,Gene Expression\n' "${gex_fastq_dir}" "${gex_fastq_sample}"
        printf '%s,%s,CRISPR Guide Capture\n' "${crispr_fastq_dir}" "${crispr_fastq_sample}"
    } > "${tmp_file}"
    mv "${tmp_file}" "${csv_file}"
    printf '%s\n' "${csv_file}"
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

write_barcode_metadata() {
    local cellranger_id="$1"
    local timepoint="$2"
    local fastq_sample="$3"
    local silenced_gene="$4"
    local scope="$5"
    local matrix_subdir

    if [[ "${scope}" == "filtered" ]]; then
        matrix_subdir="filtered_feature_bc_matrix"
    elif [[ "${scope}" == "raw" ]]; then
        matrix_subdir="raw_feature_bc_matrix"
    else
        die "Unknown metadata scope: ${scope}"
    fi

    local barcodes_file="${CELLRANGER_RUN_ROOT}/${cellranger_id}/outs/${matrix_subdir}/barcodes.tsv.gz"
    local metadata_file="${METADATA_DIR}/${cellranger_id}.${scope}_barcodes.tsv"

    [[ -s "${barcodes_file}" ]] || {
        log "No ${scope} barcodes found for ${cellranger_id}: ${barcodes_file}"
        return
    }

    mkdir -p "${METADATA_DIR}"
    {
        printf 'cell_id\tbarcode\tmatrix_scope\tcellranger_id\ttimepoint\tfastq_sample\tsilenced_gene\n'
        gzip -cd "${barcodes_file}" \
            | awk -v OFS='\t' \
                -v cellranger_id="${cellranger_id}" \
                -v timepoint="${timepoint}" \
                -v fastq_sample="${fastq_sample}" \
                -v silenced_gene="${silenced_gene}" \
                -v scope="${scope}" \
                '{ print cellranger_id ":" $1, $1, scope, cellranger_id, timepoint, fastq_sample, silenced_gene }'
    } > "${metadata_file}"

    log "Wrote ${scope} barcode annotation: ${metadata_file}"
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

    local cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored
    IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored <<< "${row}"

    libraries_csv="${libraries_csv:-NA}"
    feature_ref="${feature_ref:-NA}"
    crispr_fastq_dir="${crispr_fastq_dir:-${DEFAULT_CRISPR_FASTQ_DIR}}"
    crispr_fastq_sample="${crispr_fastq_sample:-${DEFAULT_CRISPR_FASTQ_SAMPLE}}"
    fastq_dir="${fastq_dir:-AUTO}"
    gex_fastq_sample="${gex_fastq_sample:-NA}"
    silenced_gene="${silenced_gene:-UNKNOWN}"

    [[ -n "${cellranger_id}" ]] || die "cellranger_id is empty in manifest row ${task_index}"
    [[ -n "${timepoint}" ]] || die "timepoint is empty for ${cellranger_id}"

    if [[ "${ENABLE_FEATURE_BARCODES}" != "true" ]]; then
        libraries_csv="NA"
        feature_ref="NA"
        log "Feature Barcode mode is disabled; running ${cellranger_id} as Gene Expression only"
    fi

    local run_output="${CELLRANGER_RUN_ROOT}/${cellranger_id}"
    local output_matrix="${run_output}/outs/filtered_feature_bc_matrix/matrix.mtx.gz"
    local bam_path="${run_output}/outs/possorted_genome_bam.bam"

    if [[ -s "${output_matrix}" ]]; then
        log "Output already exists for ${cellranger_id}: ${output_matrix}"
        link_project_output "${cellranger_id}"
        write_barcode_metadata "${cellranger_id}" "${timepoint}" "${gex_fastq_sample}" "${silenced_gene}" "filtered"
        if [[ "${WRITE_RAW_BARCODE_METADATA}" == "true" ]]; then
            write_barcode_metadata "${cellranger_id}" "${timepoint}" "${gex_fastq_sample}" "${silenced_gene}" "raw"
        fi
        if [[ "${CREATE_BAM}" == "true" && ! -s "${bam_path}" ]]; then
            die "Matrix exists but BAM is missing: ${bam_path}. Remove ${run_output} and rerun with CREATE_BAM=true if a BAM is required."
        fi
        log "Skipping completed sample ${cellranger_id}"
        exit 0
    fi

    [[ ! -e "${run_output}" ]] || die "Existing incomplete output directory found: ${run_output}. Move or remove it before rerunning."

    cd "${CELLRANGER_RUN_ROOT}"

    local -a cmd
    cmd=(
        cellranger count
        --id="${cellranger_id}"
        --transcriptome="${TRANSCRIPTOME}"
        --localcores="${LOCALCORES}"
        --localmem="${LOCALMEM}"
        --create-bam="${CREATE_BAM}"
    )

    feature_ref="$(resolve_feature_ref "${feature_ref}")"

    if ! is_na "${feature_ref}"; then
        [[ -f "${feature_ref}" ]] || die "feature_ref does not exist: ${feature_ref}"
        if is_na "${libraries_csv}" || is_auto "${libraries_csv}"; then
            [[ -n "${gex_fastq_sample}" && "${gex_fastq_sample}" != "NA" ]] || die "gex_fastq_sample is required when generating a libraries CSV"
            libraries_csv="$(write_libraries_csv_for_sample \
                "${cellranger_id}" \
                "${timepoint}" \
                "${fastq_dir}" \
                "${gex_fastq_sample}" \
                "${crispr_fastq_dir}" \
                "${crispr_fastq_sample}")"
            log "Generated libraries CSV: ${libraries_csv}"
        else
            libraries_csv="$(resolve_project_path "${libraries_csv}")"
            [[ -f "${libraries_csv}" ]] || die "libraries_csv does not exist: ${libraries_csv}"
        fi
        cmd+=(--libraries="${libraries_csv}")
        cmd+=(--feature-ref="${feature_ref}")
    elif ! is_na "${libraries_csv}"; then
        is_auto "${libraries_csv}" && die "libraries_csv=AUTO requires a feature_ref value"
        libraries_csv="$(resolve_project_path "${libraries_csv}")"
        [[ -f "${libraries_csv}" ]] || die "libraries_csv does not exist: ${libraries_csv}"
        cmd+=(--libraries="${libraries_csv}")
    else
        [[ -n "${gex_fastq_sample}" && "${gex_fastq_sample}" != "NA" ]] || die "gex_fastq_sample is required for gene-expression mode"
        fastq_dir="$(resolve_fastq_dir "${timepoint}" "${gex_fastq_sample}" "${fastq_dir}")"
        validate_gene_expression_fastqs "${fastq_dir}" "${gex_fastq_sample}"
        cmd+=(--fastqs="${fastq_dir}" --sample="${gex_fastq_sample}")
    fi

    [[ -z "${EXPECT_CELLS}" ]] || cmd+=(--expect-cells="${EXPECT_CELLS}")
    [[ -z "${FORCE_CELLS}" ]] || cmd+=(--force-cells="${FORCE_CELLS}")

    log "Running Cell Ranger count for ${cellranger_id}"
    printf 'Command:'
    printf ' %q' "${cmd[@]}"
    printf '\n'

    "${cmd[@]}"

    local matrix_dir="${run_output}/outs/filtered_feature_bc_matrix"
    [[ -s "${matrix_dir}/matrix.mtx.gz" ]] || die "Cell Ranger finished, but matrix.mtx.gz was not found in ${matrix_dir}"
    [[ -s "${matrix_dir}/features.tsv.gz" ]] || die "Cell Ranger finished, but features.tsv.gz was not found in ${matrix_dir}"
    [[ -s "${matrix_dir}/barcodes.tsv.gz" ]] || die "Cell Ranger finished, but barcodes.tsv.gz was not found in ${matrix_dir}"

    link_project_output "${cellranger_id}"
    write_barcode_metadata "${cellranger_id}" "${timepoint}" "${gex_fastq_sample}" "${silenced_gene}" "filtered"
    if [[ "${WRITE_RAW_BARCODE_METADATA}" == "true" ]]; then
        write_barcode_metadata "${cellranger_id}" "${timepoint}" "${gex_fastq_sample}" "${silenced_gene}" "raw"
    fi

    log "Cell Ranger completed successfully for ${cellranger_id}"
    log "Filtered gene x cell UMI matrix: ${matrix_dir}"
    log "Raw unfiltered matrix: ${run_output}/outs/raw_feature_bc_matrix"
    log "Molecule info: ${run_output}/outs/molecule_info.h5"
    log "Web summary: ${run_output}/outs/web_summary.html"
    if [[ "${CREATE_BAM}" == "true" ]]; then
        [[ -s "${bam_path}" ]] || die "CREATE_BAM=true, but BAM was not found: ${bam_path}"
        log "BAM in group-share temporary output: ${bam_path}"
    fi
}

collect_metadata() {
    validate_manifest
    mkdir -p "${METADATA_DIR}"

    local scope="${METADATA_SCOPE}"
    [[ "${scope}" == "filtered" || "${scope}" == "raw" ]] || die "METADATA_SCOPE must be filtered or raw"

    local output_file
    if [[ "${scope}" == "filtered" ]]; then
        output_file="${METADATA_DIR}/filtered_cell_silencing_annotation.tsv"
    else
        output_file="${METADATA_DIR}/raw_barcode_silencing_annotation.tsv"
    fi

    {
        printf 'cell_id\tbarcode\tmatrix_scope\tcellranger_id\ttimepoint\tfastq_sample\tsilenced_gene\n'
        while IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored; do
            local file="${METADATA_DIR}/${cellranger_id}.${scope}_barcodes.tsv"
            if [[ -s "${file}" ]]; then
                awk 'NR > 1 { print }' "${file}"
            else
                log "Missing ${scope} metadata for ${cellranger_id}: ${file}" >&2
            fi
        done < <(manifest_rows)
    } > "${output_file}"

    log "Wrote combined ${scope} annotation: ${output_file}"
}

write_metadata_for_completed_outputs() {
    validate_manifest
    mkdir -p "${METADATA_DIR}"

    while IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored; do
        local output_matrix="${CELLRANGER_RUN_ROOT}/${cellranger_id}/outs/filtered_feature_bc_matrix/matrix.mtx.gz"
        if [[ ! -s "${output_matrix}" ]]; then
            log "Skipping ${cellranger_id}; completed matrix not found: ${output_matrix}"
            continue
        fi

        gex_fastq_sample="${gex_fastq_sample:-NA}"
        silenced_gene="${silenced_gene:-UNKNOWN}"
        write_barcode_metadata "${cellranger_id}" "${timepoint}" "${gex_fastq_sample}" "${silenced_gene}" "filtered"
        if [[ "${WRITE_RAW_BARCODE_METADATA}" == "true" ]]; then
            write_barcode_metadata "${cellranger_id}" "${timepoint}" "${gex_fastq_sample}" "${silenced_gene}" "raw"
        fi
    done < <(manifest_rows)
}

write_aggr_csv() {
    mkdir -p "${AGGR_CSV_DIR}"
    [[ "${AGGR_SET}" == "1d" || "${AGGR_SET}" == "4d" ]] || die "AGGR_SET must be 1d or 4d"

    local csv_file="${AGGR_CSV_DIR}/cellranger_aggr_${AGGR_SET}.csv"
    local tmp_file="${csv_file}.tmp"
    local count=0

    printf 'sample_id,molecule_h5\n' > "${tmp_file}"
    while IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored; do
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

write_aggr_metadata() {
    local aggr_id="$1"
    local out_dir="${AGGR_RUN_ROOT}/${aggr_id}/outs"
    local aggregation_csv="${out_dir}/aggregation.csv"
    local matrix_dir barcodes_file

    if ! matrix_dir="$(aggr_filtered_matrix_dir "${out_dir}")"; then
        log "Skipping aggregate metadata; missing filtered matrix under ${out_dir}"
        return
    fi

    barcodes_file="${matrix_dir}/barcodes.tsv.gz"

    if [[ ! -s "${aggregation_csv}" || ! -s "${barcodes_file}" ]]; then
        log "Skipping aggregate metadata; missing ${aggregation_csv} or ${barcodes_file}"
        return
    fi

    mkdir -p "${METADATA_DIR}"

    local sample_meta="${METADATA_DIR}/${aggr_id}.sample_annotation.tmp"
    local gem_meta="${METADATA_DIR}/${aggr_id}.gem_group_annotation.tmp"
    local output_file="${METADATA_DIR}/${aggr_id}.filtered_cell_silencing_annotation.tsv"

    while IFS=$'\t' read -r cellranger_id timepoint fastq_dir gex_fastq_sample silenced_gene libraries_csv feature_ref crispr_fastq_dir crispr_fastq_sample ignored; do
        if [[ "${timepoint}" != "${AGGR_SET}" ]]; then
            continue
        fi
        silenced_gene="${silenced_gene:-UNKNOWN}"
        printf '%s\t%s\t%s\t%s\n' "${cellranger_id}" "${timepoint}" "${gex_fastq_sample}" "${silenced_gene}"
    done < <(manifest_rows) > "${sample_meta}"

    awk -F ',' '
        BEGIN { OFS = "\t" }
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                gsub(/\r/, "", $i)
                h[$i] = i
            }
            sample_col = h["library_id"]
            if (!sample_col) {
                sample_col = h["sample_id"]
            }
            gem_col = h["gem_group"]
            if (!sample_col) {
                exit 2
            }
            next
        }
        {
            gsub(/\r/, "")
            gem = gem_col ? $gem_col : NR - 1
            print gem, $sample_col
        }
    ' "${aggregation_csv}" > "${gem_meta}" || {
        log "Could not parse Cell Ranger aggregation CSV: ${aggregation_csv}"
        rm -f "${sample_meta}" "${gem_meta}"
        return
    }

    {
        printf 'cell_id\tbarcode\tcellranger_id\ttimepoint\tfastq_sample\tsilenced_gene\n'
        gzip -cd "${barcodes_file}" \
            | awk -F '\t' -v OFS='\t' '
                FNR == NR {
                    sample_timepoint[$1] = $2
                    sample_fastq[$1] = $3
                    sample_gene[$1] = $4
                    next
                }
                FILENAME == ARGV[2] {
                    gem_sample[$1] = $2
                    next
                }
                {
                    barcode = $1
                    gem = barcode
                    sub(/^.*-/, "", gem)
                    sample = gem_sample[gem]
                    print barcode, barcode, sample, sample_timepoint[sample], sample_fastq[sample], sample_gene[sample]
                }
            ' "${sample_meta}" "${gem_meta}" -
    } > "${output_file}"

    rm -f "${sample_meta}" "${gem_meta}"
    log "Wrote aggregate filtered-cell annotation: ${output_file}"
}

run_aggr() {
    validate_manifest
    [[ "${SLURM_ARRAY_TASK_ID:-0}" == "0" ]] || {
        log "aggr mode should run as a single task; exiting array task ${SLURM_ARRAY_TASK_ID}"
        exit 0
    }

    mkdir -p "${AGGR_RUN_ROOT}" "${AGGR_LINK_DIR}" "${METADATA_DIR}" "${LOG_DIR}"
    load_cellranger

    local aggr_csv out_dir matrix_dir output_matrix
    aggr_csv="$(write_aggr_csv)"
    out_dir="${AGGR_RUN_ROOT}/${AGGR_ID}/outs"

    if matrix_dir="$(aggr_filtered_matrix_dir "${out_dir}")"; then
        output_matrix="${matrix_dir}/matrix.mtx.gz"
        log "Aggregate output already exists: ${output_matrix}"
        link_aggr_output "${AGGR_ID}"
        write_aggr_metadata "${AGGR_ID}"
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
    output_matrix="${matrix_dir}/matrix.mtx.gz"

    link_aggr_output "${AGGR_ID}"
    write_aggr_metadata "${AGGR_ID}"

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
    write-metadata)
        write_metadata_for_completed_outputs
        ;;
    collect-metadata)
        collect_metadata
        ;;
    help|-h|--help)
        usage
        ;;
    *)
        usage
        die "Unknown mode: ${MODE}"
        ;;
esac
