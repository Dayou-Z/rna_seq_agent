#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, required = TRUE, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) {
    if (required) stop(paste("Missing argument:", flag))
    return(default)
  }
  if (idx[length(idx)] == length(args)) stop(paste("Missing value for argument:", flag))
  args[idx[length(idx)] + 1]
}

suppressPackageStartupMessages({
  library(tximport)
})

read_sample_ids <- function(path) {
  df <- read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  if (!("id" %in% colnames(df))) {
    stop("sample_sheet must contain column 'id'")
  }
  ids <- trimws(df$id)
  ids <- ids[nzchar(ids)]
  if (length(ids) == 0) {
    stop("sample_sheet has no non-empty sample ids")
  }
  ids
}

read_tx2gene <- function(path) {
  raw <- read.delim(path, sep = "\t", header = FALSE, stringsAsFactors = FALSE, check.names = FALSE, quote = "")
  if (ncol(raw) < 2) {
    stop("tx2gene must have at least two columns")
  }

  first <- tolower(trimws(as.character(raw[1, ])))
  has_header <- any(first %in% c("transcript_id", "transcript", "tx", "tx_id", "target_id", "name")) ||
    any(first %in% c("gene_id", "gene", "gene_name"))

  if (has_header) {
    raw <- raw[-1, , drop = FALSE]
  }

  tx2gene <- data.frame(
    TXNAME = trimws(as.character(raw[[1]])),
    GENEID = trimws(as.character(raw[[2]])),
    stringsAsFactors = FALSE
  )
  tx2gene$TXNAME <- sub("\\|.*$", "", tx2gene$TXNAME)
  tx2gene$TXNAME <- sub("\\..*$", "", tx2gene$TXNAME)

  tx2gene <- tx2gene[nzchar(tx2gene$TXNAME) & nzchar(tx2gene$GENEID), , drop = FALSE]
  tx2gene <- unique(tx2gene)

  if (nrow(tx2gene) == 0) {
    stop("tx2gene has no valid transcript-gene rows")
  }

  tx2gene
}

outdir <- get_arg("--outdir")
sample_sheet <- get_arg("--sample_sheet")
tx2gene_path <- get_arg("--tx2gene")
de_method <- get_arg("--de_method", required = FALSE, default = "DESeq2")
contrast <- get_arg("--contrast", required = FALSE, default = "treated,control")
run_id <- get_arg("--run_id", required = FALSE, default = "NA")
seed <- get_arg("--seed", required = FALSE, default = "NA")
out_rds <- get_arg("--out-rds")
out_summary <- get_arg("--out-summary")

sample_ids <- read_sample_ids(sample_sheet)
quant_files <- file.path(outdir, "quant", sample_ids, "quant.sf")

missing <- quant_files[!file.exists(quant_files)]
if (length(missing) > 0) {
  stop(paste("Missing quant.sf for:", paste(missing, collapse = "; ")))
}

names(quant_files) <- sample_ids

tx2gene <- read_tx2gene(tx2gene_path)

txi <- tximport(
  files = quant_files,
  type = "salmon",
  tx2gene = tx2gene,
  ignoreTxVersion = TRUE,
  ignoreAfterBar = TRUE
)

dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_summary), recursive = TRUE, showWarnings = FALSE)

saveRDS(txi, file = out_rds)

gene_count <- if (!is.null(txi$counts)) nrow(txi$counts) else NA_integer_
tx_count <- if (!is.null(txi$abundance)) nrow(txi$abundance) else NA_integer_

summary_df <- data.frame(
  key = c("sample_count", "gene_count", "tx_count", "de_method", "contrast", "run_id", "seed"),
  value = c(length(sample_ids), gene_count, tx_count, de_method, contrast, run_id, seed),
  stringsAsFactors = FALSE
)

write.table(summary_df, file = out_summary, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("tximport complete: samples=%d genes=%s tx=%s\n", length(sample_ids), as.character(gene_count), as.character(tx_count)))
cat(sprintf("wrote: %s\n", out_rds))
cat(sprintf("wrote: %s\n", out_summary))
