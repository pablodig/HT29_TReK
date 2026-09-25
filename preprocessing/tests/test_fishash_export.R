# Run from the repository root. Tests export semantics without running Fishash.
source("preprocessing/scripts/run_fishash.R")
counts <- Matrix::sparseMatrix(i = c(1, 1, 2), j = c(1, 2, 2), x = c(10, 5, 7),
                              dims = c(2, 3), dimnames = list(c("g1", "g2"), c("AA-2", "CC-2", "GG-2")))
assigned <- counts > 0
result <- SummarizedExperiment::SummarizedExperiment(assays = list(assigned = assigned))
features <- data.frame(id = c("g1", "g2"), name = c("GENE-1", "CONTROL-1"))
calls <- assignment_table(result, counts, features,
                         list(timepoint = "4d", feature_sample = "AJ065FG", gex_sample = "AJ065G"))
stopifnot(identical(calls$assignment_status, c("SINGLET", "MULTIPLE_GUIDES", "UNASSIGNED")),
          identical(calls$guide_ids, c("g1", "g1;g2", "")),
          identical(calls$guide_names, c("GENE-1", "GENE-1;CONTROL-1", "")),
          identical(calls$cell_barcode, colnames(counts)),
          identical(calls$total_guide_umis, c(10, 12, 0)))
cat("Fishash export tests passed\n")
