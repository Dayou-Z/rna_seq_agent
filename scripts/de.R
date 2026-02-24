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
  library(DESeq2)
  library(edgeR)
  library(limma)
})

read_sample_sheet <- function(path) {
  df <- read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("id", "condition") %in% colnames(df))) {
    stop("sample_sheet must include columns: id, condition")
  }
  df$id <- trimws(df$id)
  df$condition <- trimws(df$condition)
  df <- df[nzchar(df$id) & nzchar(df$condition), , drop = FALSE]
  if (nrow(df) == 0) stop("sample_sheet has no valid rows")
  df
}

parse_contrast <- function(x) {
  parts <- strsplit(x, ",", fixed = TRUE)[[1]]
  parts <- trimws(parts)
  if (length(parts) != 2 || any(!nzchar(parts))) {
    stop("contrast must be two comma-separated groups, e.g. treated,control")
  }
  parts
}

sort_res <- function(df) {
  if (!"padj" %in% colnames(df)) return(df)
  df$abs_log2FC <- abs(df$log2FC)
  ord <- order(is.na(df$padj), df$padj, -df$abs_log2FC, na.last = TRUE)
  df <- df[ord, c("gene", "log2FC", "pvalue", "padj", "baseMean"), drop = FALSE]
  rownames(df) <- NULL
  df
}

ensure_columns <- function(df) {
  required <- c("gene", "log2FC", "pvalue", "padj", "baseMean")
  missing <- setdiff(required, colnames(df))
  for (m in missing) df[[m]] <- NA
  df <- df[, required, drop = FALSE]
  df
}

sample_sheet <- get_arg("--sample_sheet")
method_raw <- get_arg("--method")
contrast_raw <- get_arg("--contrast")
run_id <- get_arg("--run_id", required = FALSE, default = "NA")
seed <- get_arg("--seed", required = FALSE, default = "NA")
outdir <- get_arg("--outdir")
input_rds <- get_arg("--input")
out_tsv <- get_arg("--output")
out_summary <- get_arg("--summary", required = FALSE, default = file.path(dirname(out_tsv), "de_summary.tsv"))

if (!file.exists(input_rds)) stop(paste("tximport RDS not found:", input_rds))

samples <- read_sample_sheet(sample_sheet)
contrast <- parse_contrast(contrast_raw)
treated <- contrast[1]
control <- contrast[2]

conds <- samples$condition
if (!(treated %in% conds)) stop(paste("treated group not found in condition:", treated))
if (!(control %in% conds)) stop(paste("control group not found in condition:", control))
if (sum(conds == treated) < 1 || sum(conds == control) < 1) {
  stop("each contrast group must have at least one sample")
}

samples <- samples[samples$condition %in% c(treated, control), , drop = FALSE]
samples <- samples[match(unique(samples$id), samples$id), , drop = FALSE]
samples$condition <- factor(samples$condition, levels = c(control, treated))
rownames(samples) <- samples$id

txi <- readRDS(input_rds)
if (is.null(txi$counts)) stop("txi.rds does not contain counts")

counts <- txi$counts
if (is.null(colnames(counts))) stop("counts matrix has no sample names")

keep_ids <- intersect(samples$id, colnames(counts))
if (length(keep_ids) < 2) stop("need at least 2 matched samples between sample_sheet and txi counts")

samples <- samples[keep_ids, , drop = FALSE]
counts <- counts[, keep_ids, drop = FALSE]
method <- tolower(method_raw)

res_df <- NULL
filtering_note <- "none"

if (method == "deseq2") {
  txi_sub <- txi
  txi_sub$counts <- txi$counts[, keep_ids, drop = FALSE]
  if (!is.null(txi$abundance)) txi_sub$abundance <- txi$abundance[, keep_ids, drop = FALSE]
  if (!is.null(txi$length)) txi_sub$length <- txi$length[, keep_ids, drop = FALSE]

  dds <- DESeqDataSetFromTximport(txi_sub, colData = samples, design = ~condition)
  dds <- tryCatch(
    DESeq(dds, quiet = TRUE),
    error = function(e) {
      # Fallback for tiny mock datasets where dispersion trend fitting can fail.
      msg <- conditionMessage(e)
      if (grepl("estimateDispersionsFit", msg, fixed = TRUE) || grepl("standard curve fitting", msg, fixed = TRUE)) {
        dds <- estimateSizeFactors(dds)
        dds <- estimateDispersionsGeneEst(dds)
        dispersions(dds) <- mcols(dds)$dispGeneEst
        dds <- nbinomWaldTest(dds)
        return(dds)
      }
      stop(e)
    }
  )
  rr <- results(dds, contrast = c("condition", treated, control))
  out <- data.frame(
    gene = rownames(rr),
    log2FC = rr$log2FoldChange,
    pvalue = rr$pvalue,
    padj = rr$padj,
    baseMean = rr$baseMean,
    stringsAsFactors = FALSE
  )
  res_df <- out
} else if (method == "edger") {
  group <- samples$condition
  y <- DGEList(counts = counts, group = group)
  keep <- filterByExpr(y, group = group)
  filtering_note <- sprintf("filterByExpr_kept=%d_of_%d", sum(keep), length(keep))
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  design <- model.matrix(~condition, data = samples)
  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  qlf <- glmQLFTest(fit, coef = 2)
  tt <- topTags(qlf, n = Inf, sort.by = "none")$table
  out <- data.frame(
    gene = rownames(tt),
    log2FC = tt$logFC,
    pvalue = tt$PValue,
    padj = p.adjust(tt$PValue, method = "BH"),
    baseMean = NA_real_,
    stringsAsFactors = FALSE
  )
  res_df <- out
} else if (method == "limma") {
  group <- samples$condition
  dge <- DGEList(counts = counts, group = group)
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~condition, data = samples)
  v <- voom(dge, design, plot = FALSE)
  fit <- lmFit(v, design)
  fit <- eBayes(fit)
  coef_name <- colnames(design)[2]
  tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
  out <- data.frame(
    gene = rownames(tt),
    log2FC = tt$logFC,
    pvalue = tt$P.Value,
    padj = p.adjust(tt$P.Value, method = "BH"),
    baseMean = NA_real_,
    stringsAsFactors = FALSE
  )
  res_df <- out
} else {
  stop("method must be one of: DESeq2, edgeR, limma")
}

res_df <- ensure_columns(res_df)
res_df <- sort_res(res_df)

dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_summary), recursive = TRUE, showWarnings = FALSE)

write.table(res_df, file = out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

summary_df <- data.frame(
  key = c("sample_count", "method", "contrast", "run_id", "seed", "gene_count", "filtering", "baseMean_note"),
  value = c(
    nrow(samples),
    method_raw,
    contrast_raw,
    run_id,
    seed,
    nrow(res_df),
    filtering_note,
    ifelse(method == "deseq2", "baseMean from DESeq2", "baseMean set to NA for method consistency")
  ),
  stringsAsFactors = FALSE
)
write.table(summary_df, file = out_summary, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("DE complete: method=%s samples=%d genes=%d\n", method_raw, nrow(samples), nrow(res_df)))
cat(sprintf("wrote: %s\n", out_tsv))
cat(sprintf("wrote: %s\n", out_summary))
