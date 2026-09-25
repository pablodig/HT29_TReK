#!/usr/bin/env Rscript
# Call guides independently per capture library; never modify legacy calls.

check_fishash <- function() {
    if (getRversion() < "4.5.0") stop("Fishash requires R >= 4.5.0")
    for (package in c("fishash", "Matrix", "SummarizedExperiment", "jsonlite")) {
        if (!requireNamespace(package, quietly = TRUE)) stop("Missing R package: ", package)
    }
    expected_sha <- "9b6eabc11632bc250a5d88f76a6e428b57793386"
    description <- utils::packageDescription("fishash")
    if (!identical(description$RemoteSha, expected_sha)) {
        stop("Install the pinned Fishash commit documented in preprocessing/README.md")
    }
}

assignment_table <- function(result, counts, features, provenance) {
    # Use the sparse assignment matrix, not comma-parsing Fishash display labels.
    assigned <- Matrix::drop0(SummarizedExperiment::assay(result, "assigned"))
    stopifnot(identical(dimnames(assigned), dimnames(counts)))
    entries <- Matrix::summary(assigned)
    by_cell <- split(entries$i, entries$j)
    n_guides <- as.integer(Matrix::colSums(assigned))
    labels <- function(column) vapply(seq_len(ncol(counts)), function(j) {
        paste(features[[column]][by_cell[[as.character(j)]]], collapse = ";")
    }, character(1))
    data.frame(
        timepoint = provenance$timepoint,
        feature_sample = provenance$feature_sample,
        gex_sample = provenance$gex_sample,
        cell_barcode = colnames(counts),
        assignment_status = ifelse(n_guides == 0, "UNASSIGNED",
                                   ifelse(n_guides == 1, "SINGLET", "MULTIPLE_GUIDES")),
        n_guides = n_guides, guide_ids = labels(1), guide_names = labels(2),
        total_guide_umis = as.numeric(Matrix::colSums(counts)),
        stringsAsFactors = FALSE
    )
}

run_fishash <- function(input, output) {
    check_fishash()
    if (file.exists(output)) stop("Refusing to overwrite ", output)
    provenance <- jsonlite::read_json(file.path(input, "provenance.json"), simplifyVector = TRUE)
    if (provenance$mode != "count" || provenance$parameters$barcode_mode != "nxt-to-tru") {
        stop("Expected completed NXT-to-TRU counts, not the uncorrected baseline")
    }
    read_tsv <- function(name) {
        con <- gzfile(file.path(input, name), "rt")
        on.exit(close(con))
        read.delim(con, header = FALSE, colClasses = "character", quote = "", comment.char = "")
    }
    features <- read_tsv("features.tsv.gz")
    barcodes <- read_tsv("barcodes.tsv.gz")[[1]]
    con <- gzfile(file.path(input, "matrix.mtx.gz"), "rt")
    counts <- Matrix::readMM(con)
    close(con)
    stopifnot(nrow(counts) == nrow(features), ncol(counts) == length(barcodes),
              !anyDuplicated(features[[1]]), !anyDuplicated(barcodes),
              all(is.finite(counts@x)), all(counts@x >= 0),
              all(counts@x == floor(counts@x)), sum(counts) > 0)
    dimnames(counts) <- list(features[[1]], barcodes)

    # Explicit upstream defaults; benchmark settings, not validated biological cutoffs.
    parameters <- list(padj_cutoff = 0.05, padj_method = "GS", min_count = 2,
                       min_frac = 0, refit = 10L, exclude_empty = TRUE)
    set.seed(1)
    result <- do.call(fishash::fishash, c(list(counts = counts), parameters))
    calls <- assignment_table(result, counts, features, provenance)
    statuses <- table(factor(calls$assignment_status,
                            levels = c("SINGLET", "MULTIPLE_GUIDES", "UNASSIGNED")))
    print(statuses)

    # Publish all outputs together; partial or failed results cannot masquerade as complete.
    dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
    temporary <- tempfile(".fishash-", tmpdir = dirname(output))
    dir.create(temporary)
    on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
    write.table(calls, file.path(temporary, "assignments.tsv"), sep = "\t",
                row.names = FALSE, quote = FALSE)
    write.table(data.frame(status = names(statuses), cells = as.integer(statuses)),
                file.path(temporary, "status_counts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
    # Preserve statistical assays and feature labels; the original count matrix stays separate.
    S4Vectors::metadata(result)$ht29 <- list(
        input = normalizePath(input), count_provenance = provenance,
        input_md5 = tools::md5sum(file.path(input, c("matrix.mtx.gz", "features.tsv.gz",
                                                     "barcodes.tsv.gz", "provenance.json"))),
        parameters = parameters, features = features, seed = 1,
        fishash_description = utils::packageDescription("fishash"), session = sessionInfo())
    saveRDS(result, file.path(temporary, "fishash_result.rds"))
    if (!file.rename(temporary, output)) stop("Could not publish ", output)
    cat("Saved ", output, "\n", sep = "")
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (identical(args, "--check")) {
        check_fishash()
    } else {
        if (length(args) != 2) stop("Usage: Rscript run_fishash.R COUNTS_DIRECTORY OUTPUT_DIRECTORY")
        run_fishash(args[1], args[2])
    }
}
