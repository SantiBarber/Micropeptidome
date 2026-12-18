#!/usr/bin/env Rscript
# Transcript-level counts for the cohort transcriptome, via Salmon + tximport.
#
# This is context, not the microprotein matrix: it says how abundant each
# host transcript is, which is what tells you whether a candidate inside a
# coding gene is carrying its host's signal.

suppressPackageStartupMessages({
  library(tximport)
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
for (required in c("salmon_dir", "gtf", "out_rds")) {
  if (is.null(opt[[required]])) stop(sprintf("Missing --%s", required), call. = FALSE)
}

sample_dirs <- list.dirs(opt$salmon_dir, full.names = TRUE, recursive = FALSE)
files <- character()
for (sample_dir in sort(sample_dirs)) {
  quant <- file.path(sample_dir, "quant.sf")
  if (file.exists(quant)) files[[basename(sample_dir)]] <- quant
}
if (length(files) == 0) {
  stop(sprintf("No quant.sf files under %s", opt$salmon_dir), call. = FALSE)
}
message(sprintf("Found %d Salmon quantifications", length(files)))

# transcript -> gene map from the filtered transcriptome GTF.
gtf_lines <- readLines(opt$gtf)
gtf_lines <- gtf_lines[!startsWith(gtf_lines, "#")]
fields <- strsplit(gtf_lines, "\t", fixed = TRUE)
keep <- vapply(fields, function(x) length(x) >= 9 && x[[3]] == "transcript", logical(1))
attrs <- vapply(fields[keep], function(x) x[[9]], character(1))

extract <- function(text, key) {
  pattern <- sprintf('%s "([^"]*)"', key)
  match <- regmatches(text, regexpr(pattern, text))
  ifelse(
    length(match) == 0 | match == "",
    NA_character_,
    sub(pattern, "\\1", match)
  )
}

tx_ids <- vapply(attrs, extract, character(1), key = "transcript_id", USE.NAMES = FALSE)
gene_ids <- vapply(attrs, extract, character(1), key = "gene_id", USE.NAMES = FALSE)
tx2gene <- data.frame(
  TXNAME = tx_ids,
  GENEID = ifelse(is.na(gene_ids), tx_ids, gene_ids),
  stringsAsFactors = FALSE
)
tx2gene <- tx2gene[!is.na(tx2gene$TXNAME), , drop = FALSE]
message(sprintf("tx2gene entries: %d", nrow(tx2gene)))

txi_tx <- tximport(files, type = "salmon", txOut = TRUE)
txi_gene <- summarizeToGene(txi_tx, tx2gene, ignoreAfterBar = TRUE)

dir.create(dirname(opt$out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(
  list(
    transcript = txi_tx,
    gene = txi_gene,
    tx2gene = tx2gene,
    samples = names(files),
    files = files
  ),
  file = opt$out_rds
)

message(sprintf(
  "Wrote %s: %d transcripts, %d genes, %d samples",
  opt$out_rds, nrow(txi_tx$counts), nrow(txi_gene$counts), length(files)
))
