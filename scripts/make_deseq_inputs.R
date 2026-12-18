#!/usr/bin/env Rscript
# Bundle the microprotein count matrix with its annotation and sample table.
#
# Saves a plain list rather than a DESeqDataSet, because the design formula
# belongs to the analysis, not to the pipeline. Build the object with:
#
#   x   <- readRDS("<cohort>.microprotein_dds_inputs.rds")
#   dds <- DESeq2::DESeqDataSetFromMatrix(x$counts, x$colData, ~ condition)
#   SummarizedExperiment::rowData(dds) <- x$rowData[rownames(x$counts), ]

suppressPackageStartupMessages({
  library(stats)
})

parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) stop(sprintf("Unexpected argument: %s", key), call. = FALSE)
    if (i == length(args)) stop(sprintf("Missing value for %s", key), call. = FALSE)
    out[[substring(key, 3)]] <- args[[i + 1]]
    i <- i + 2
  }
  out
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
for (required in c("counts", "candidates", "out_rds")) {
  if (is.null(opt[[required]])) stop(sprintf("Missing --%s", required), call. = FALSE)
}

counts_df <- read.delim(opt$counts, check.names = FALSE, stringsAsFactors = FALSE)
if (!"microprotein_id" %in% colnames(counts_df)) {
  stop("Count matrix must have a microprotein_id column", call. = FALSE)
}
ids <- counts_df$microprotein_id
counts <- as.matrix(counts_df[, setdiff(colnames(counts_df), "microprotein_id"), drop = FALSE])
storage.mode(counts) <- "integer"
rownames(counts) <- ids

candidates <- read.delim(opt$candidates, check.names = FALSE, stringsAsFactors = FALSE)
rownames(candidates) <- candidates$microprotein_id
row_data <- candidates[ids, , drop = FALSE]

samples <- colnames(counts)
col_data <- data.frame(sample = samples, row.names = samples, stringsAsFactors = FALSE)

if (!is.null(opt$metadata) && nzchar(opt$metadata) && file.exists(opt$metadata)) {
  meta <- read.csv(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE)
  key <- opt$sample_column
  if (is.null(key) || !key %in% colnames(meta)) {
    candidates_for_key <- intersect(
      c("sample", "sample_id", "PatientID", "Patient"), colnames(meta)
    )
    if (length(candidates_for_key) == 0) {
      stop(
        sprintf(
          "Sample metadata has no usable id column. Looked for '%s'; columns are: %s",
          key, paste(colnames(meta), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    key <- candidates_for_key[[1]]
    message(sprintf("Using '%s' as the sample id column", key))
  }
  rownames(meta) <- as.character(meta[[key]])
  matched <- intersect(samples, rownames(meta))
  message(sprintf("Metadata matched %d of %d samples", length(matched), length(samples)))
  if (length(matched) > 0) {
    aligned <- meta[samples, , drop = FALSE]
    rownames(aligned) <- samples
    col_data <- cbind(col_data, aligned)
  }
  if (length(matched) < length(samples)) {
    warning(
      sprintf(
        "No metadata for: %s",
        paste(setdiff(samples, matched), collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

dir.create(dirname(opt$out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(
  list(
    counts = counts,
    rowData = row_data,
    colData = col_data,
    counts_file = opt$counts,
    candidates_file = opt$candidates
  ),
  file = opt$out_rds
)

message(sprintf(
  "Wrote %s: %d microproteins x %d samples",
  opt$out_rds, nrow(counts), ncol(counts)
))
