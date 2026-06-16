#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(name, default = NULL) {
  prefix <- paste0("--", name, "=")
  hit <- args[startsWith(args, prefix)]
  if (length(hit) == 0) return(default)
  sub(prefix, "", hit[[1]], fixed = TRUE)
}

config_file <- get_arg("config", "config/trek_preprocessed_sources.tsv")
out_dir <- get_arg("out-dir", "/groups/ac2248_gp/pd2853/data/HT29_TReK")
timepoint_filter <- get_arg("timepoint", "all")
gene_source <- get_arg("gene-source", "cellranger")
matrix_subdir <- get_arg("matrix-subdir", "trek_feature_bc_matrix")
write_dense <- tolower(get_arg("write-dense-tsv", "false")) %in% c("true", "1", "yes")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stop_if_missing <- function(path, label) {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) {
    stop(label, " does not exist: ", path, call. = FALSE)
  }
}

row_sums <- function(mat) {
  if (inherits(mat, "Matrix")) return(Matrix::rowSums(mat))
  rowSums(mat)
}

read_tsv_gz <- function(path, header = FALSE) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  read.delim(con, header = header, stringsAsFactors = FALSE, check.names = FALSE)
}

read_feature_bc_matrix <- function(matrix_dir) {
  stop_if_missing(matrix_dir, "cellranger_matrix_dir")

  matrix_path <- file.path(matrix_dir, "matrix.mtx.gz")
  features_path <- file.path(matrix_dir, "features.tsv.gz")
  barcodes_path <- file.path(matrix_dir, "barcodes.tsv.gz")

  stop_if_missing(matrix_path, "Cell Ranger matrix.mtx.gz")
  stop_if_missing(features_path, "Cell Ranger features.tsv.gz")
  stop_if_missing(barcodes_path, "Cell Ranger barcodes.tsv.gz")

  mat <- readMM(gzfile(matrix_path, open = "rt"))
  features <- read_tsv_gz(features_path, header = FALSE)
  barcodes <- read_tsv_gz(barcodes_path, header = FALSE)

  if (nrow(features) != nrow(mat)) {
    stop("Feature count does not match matrix rows in ", matrix_dir, call. = FALSE)
  }
  if (nrow(barcodes) != ncol(mat)) {
    stop("Barcode count does not match matrix columns in ", matrix_dir, call. = FALSE)
  }

  rownames(mat) <- make.unique(as.character(features[[1]]))
  colnames(mat) <- as.character(barcodes[[1]])
  Matrix(mat, sparse = TRUE)
}

clean_scalar <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0) return(character())
  unique(x)
}

collapse_values <- function(x) {
  values <- clean_scalar(x)
  if (length(values) == 0) return("UNASSIGNED")
  paste(values, collapse = ";")
}

primary_assignment <- function(x) {
  values <- clean_scalar(x)
  if (length(values) == 0) return("UNASSIGNED")
  if (length(values) == 1) return(values)
  "MULTIPLE"
}

assignment_count <- function(x) {
  length(clean_scalar(x))
}

assignment_for_cell <- function(assignments, cell) {
  if (!exists(assignments, inherits = TRUE)) return(character())
  obj <- get(assignments, inherits = TRUE)
  if (is.null(obj) || is.null(names(obj)) || !(cell %in% names(obj))) return(character())
  clean_scalar(obj[[cell]])
}

write_tsv_gz_matrix <- function(mat, path, chunk_size = 1000) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)

  header <- paste(c("feature", colnames(mat)), collapse = "\t")
  writeLines(header, con)

  row_count <- nrow(mat)
  for (start in seq.int(1, row_count, by = chunk_size)) {
    end <- min(start + chunk_size - 1, row_count)
    chunk <- as.matrix(mat[start:end, , drop = FALSE])
    chunk <- cbind(feature = rownames(mat)[start:end], chunk)
    write.table(
      chunk,
      file = con,
      quote = FALSE,
      sep = "\t",
      row.names = FALSE,
      col.names = FALSE
    )
  }
}

write_matrix_market <- function(mat, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  matrix_path <- file.path(output_dir, "matrix.mtx")
  barcodes_path <- file.path(output_dir, "barcodes.tsv.gz")
  features_path <- file.path(output_dir, "features.tsv.gz")
  feature_metadata_path <- file.path(output_dir, "feature_metadata.tsv")

  writeMM(mat, matrix_path)
  system2("gzip", c("-f", matrix_path))

  barcodes_con <- gzfile(barcodes_path, open = "wt")
  on.exit(close(barcodes_con), add = TRUE)
  writeLines(colnames(mat), barcodes_con)

  feature_type <- ifelse(
    startsWith(rownames(mat), "PolII_sgRNA_"),
    "PolII sgRNA",
    ifelse(startsWith(rownames(mat), "PolIII_sgRNA_"), "PolIII sgRNA", "Gene Expression")
  )
  source_feature <- sub("^PolII_sgRNA_", "", rownames(mat))
  source_feature <- sub("^PolIII_sgRNA_", "", source_feature)
  features <- data.frame(
    feature_id = rownames(mat),
    feature_name = rownames(mat),
    feature_type = feature_type,
    stringsAsFactors = FALSE
  )
  features_con <- gzfile(features_path, open = "wt")
  on.exit(close(features_con), add = TRUE)
  write.table(features, features_con, quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)

  feature_metadata <- data.frame(
    feature_id = rownames(mat),
    feature_name = rownames(mat),
    feature_type = feature_type,
    source_feature_id = source_feature,
    stringsAsFactors = FALSE
  )
  write.table(feature_metadata, feature_metadata_path, quote = FALSE, sep = "\t", row.names = FALSE)
}

write_cell_annotation <- function(cells, timepoint, output_id, path) {
  annotation <- data.frame(
    cell_id = paste0(output_id, ":", cells),
    barcode = cells,
    timepoint = timepoint,
    assigned_silencing_feature = vapply(cells, function(cell) primary_assignment(assignment_for_cell("BC_assigned", cell)), character(1)),
    assigned_feature_count = vapply(cells, function(cell) assignment_count(assignment_for_cell("BC_assigned", cell)), integer(1)),
    all_assigned_features = vapply(cells, function(cell) collapse_values(assignment_for_cell("BC_assigned", cell)), character(1)),
    polii_assigned_features = vapply(cells, function(cell) collapse_values(assignment_for_cell("PolII_BC_assigned", cell)), character(1)),
    poliii_assigned_features = vapply(cells, function(cell) collapse_values(assignment_for_cell("PolIII_BC_assigned", cell)), character(1)),
    stringsAsFactors = FALSE
  )
  annotation$silenced_gene <- annotation$assigned_silencing_feature
  write.table(annotation, path, quote = FALSE, sep = "\t", row.names = FALSE)
}

write_run_summary <- function(output_id, timepoint, combined, out_root, dense_path, source_summary) {
  summary <- data.frame(
    output_id = output_id,
    timepoint = timepoint,
    gene_source = source_summary$gene_source,
    cellranger_matrix_dir = source_summary$cellranger_matrix_dir,
    gene_cells_before_intersection = source_summary$gene_cells_before_intersection,
    polii_cells_before_intersection = source_summary$polii_cells_before_intersection,
    poliii_cells_before_intersection = source_summary$poliii_cells_before_intersection,
    features = nrow(combined),
    cells = ncol(combined),
    gene_expression_features = sum(!startsWith(rownames(combined), "PolII_sgRNA_") & !startsWith(rownames(combined), "PolIII_sgRNA_")),
    polii_sgrna_features = sum(startsWith(rownames(combined), "PolII_sgRNA_")),
    poliii_sgrna_features = sum(startsWith(rownames(combined), "PolIII_sgRNA_")),
    matrix_market_dir = file.path(out_root, matrix_subdir),
    cell_annotation = file.path(out_root, paste0(output_id, "_cell_silencing_annotation.tsv")),
    dense_tsv = ifelse(is.null(dense_path), "not_written", dense_path),
    stringsAsFactors = FALSE
  )
  write.table(summary, file.path(out_root, paste0(output_id, "_export_summary.tsv")), quote = FALSE, sep = "\t", row.names = FALSE)
}

config <- read.delim(config_file, stringsAsFactors = FALSE, check.names = FALSE)
required_cols <- c("timepoint", "output_id", "cellranger_matrix_dir", "preprocess_rda", "bcassignment_rda")
missing_cols <- setdiff(required_cols, colnames(config))
if (length(missing_cols) > 0) {
  stop("Config is missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
}

if (!(gene_source %in% c("cellranger", "archived"))) {
  stop("--gene-source must be 'cellranger' or 'archived'", call. = FALSE)
}

if (timepoint_filter != "all") {
  config <- config[config$timepoint == timepoint_filter, , drop = FALSE]
}
if (nrow(config) == 0) {
  stop("No rows matched timepoint filter: ", timepoint_filter, call. = FALSE)
}

for (i in seq_len(nrow(config))) {
  timepoint <- config$timepoint[[i]]
  output_id <- config$output_id[[i]]
  cellranger_matrix_dir <- config$cellranger_matrix_dir[[i]]
  preprocess_rda <- config$preprocess_rda[[i]]
  bcassignment_rda <- config$bcassignment_rda[[i]]

  stop_if_missing(preprocess_rda, "preprocess_rda")
  stop_if_missing(bcassignment_rda, "bcassignment_rda")

  message("Loading ", preprocess_rda)
  loaded_preprocess <- load(preprocess_rda)
  needed_preprocess <- c("exprs", "exprs_PolIIBC", "exprs_PolIIIBC")
  missing_preprocess <- setdiff(needed_preprocess, loaded_preprocess)
  if (length(missing_preprocess) > 0) {
    stop(preprocess_rda, " is missing objects: ", paste(missing_preprocess, collapse = ", "), call. = FALSE)
  }

  if (gene_source == "cellranger") {
    message("Loading regenerated Cell Ranger gene-expression matrix from ", cellranger_matrix_dir)
    exprs <- read_feature_bc_matrix(cellranger_matrix_dir)
  } else {
    message("Using archived gene-expression matrix from ", preprocess_rda)
    exprs <- Matrix(exprs, sparse = TRUE)
  }

  message("Loading ", bcassignment_rda)
  loaded_assignment <- load(bcassignment_rda)
  if (!("BC_assigned" %in% loaded_assignment)) {
    stop(bcassignment_rda, " is missing object: BC_assigned", call. = FALSE)
  }

  rownames(exprs_PolIIBC) <- paste0("PolII_sgRNA_", rownames(exprs_PolIIBC))
  rownames(exprs_PolIIIBC) <- paste0("PolIII_sgRNA_", rownames(exprs_PolIIIBC))

  exprs <- exprs[row_sums(exprs) > 0, , drop = FALSE]

  common_cells <- Reduce(intersect, list(colnames(exprs), colnames(exprs_PolIIBC), colnames(exprs_PolIIIBC)))
  if (length(common_cells) == 0) {
    stop(
      "No common cells across gene-expression, exprs_PolIIBC, and exprs_PolIIIBC for ",
      output_id,
      ". If Cell Ranger was rerun, check that cellranger aggr used the same sample order as the archived TReK aggregation.",
      call. = FALSE
    )
  }

  source_summary <- list(
    gene_source = gene_source,
    cellranger_matrix_dir = ifelse(gene_source == "cellranger", cellranger_matrix_dir, "not_used"),
    gene_cells_before_intersection = ncol(exprs),
    polii_cells_before_intersection = ncol(exprs_PolIIBC),
    poliii_cells_before_intersection = ncol(exprs_PolIIIBC)
  )

  exprs <- exprs[, common_cells, drop = FALSE]
  exprs_PolIIBC <- exprs_PolIIBC[, common_cells, drop = FALSE]
  exprs_PolIIIBC <- exprs_PolIIIBC[, common_cells, drop = FALSE]

  combined <- rbind(
    Matrix(exprs, sparse = TRUE),
    Matrix(exprs_PolIIBC, sparse = TRUE),
    Matrix(exprs_PolIIIBC, sparse = TRUE)
  )

  out_root <- file.path(out_dir, output_id)
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

  matrix_dir <- file.path(out_root, matrix_subdir)
  message("Writing Matrix Market output to ", matrix_dir)
  write_matrix_market(combined, matrix_dir)

  annotation_path <- file.path(out_root, paste0(output_id, "_cell_silencing_annotation.tsv"))
  message("Writing cell annotation to ", annotation_path)
  write_cell_annotation(colnames(combined), timepoint, output_id, annotation_path)

  dense_path <- NULL
  if (write_dense) {
    dense_path <- file.path(out_root, paste0(output_id, "_gene_sgrna_UMI_counts_matrix.tsv.gz"))
    message("Writing dense TSV output to ", dense_path)
    write_tsv_gz_matrix(combined, dense_path)
  }

  write_run_summary(output_id, timepoint, combined, out_root, dense_path, source_summary)

  rm(exprs, exprs_PolIIBC, exprs_PolIIIBC, combined)
  if (exists("BC_assigned", inherits = FALSE)) rm(BC_assigned)
  if (exists("PolII_BC_assigned", inherits = FALSE)) rm(PolII_BC_assigned)
  if (exists("PolIII_BC_assigned", inherits = FALSE)) rm(PolIII_BC_assigned)
  gc()
}
