#!/usr/bin/env Rscript
# ==============================================================================
# polyheb-audit v2.0.0 — Explicit Pair-Level Length Offsets for DESeq2 & edgeR
# Reference: Wu S (2026), Plant Methods; Zenodo doi:10.5281/zenodo.25317058
# ==============================================================================

run_deseq2_pair_offset <- function(counts_A, counts_B, len_A, len_B) {
  suppressPackageStartupMessages(library(DESeq2))
  stopifnot(all(dim(counts_A) == dim(counts_B)), all(dim(len_A) == dim(len_B)))
  m <- ncol(counts_A)
  sample_ids <- colnames(counts_A)

  count_pair <- round(cbind(counts_A, counts_B))
  len_pair   <- cbind(len_A, len_B)
  colnames(count_pair) <- c(paste0(sample_ids, "_A"), paste0(sample_ids, "_B"))
  colnames(len_pair)   <- colnames(count_pair)

  coldata <- data.frame(
    sample    = factor(rep(sample_ids, 2)),
    subgenome = factor(rep(c("A", "B"), each = m), levels = c("B", "A")),
    row.names = colnames(count_pair)
  )

  geo_row  <- exp(rowMeans(log(pmax(len_pair, 1))))
  norm_len <- len_pair / geo_row
  sf_2m    <- estimateSizeFactorsForMatrix(count_pair / norm_len)
  norm_factors <- sweep(norm_len, 2, sf_2m, `*`)
  norm_factors <- norm_factors / exp(mean(log(norm_factors)))

  dds <- DESeqDataSetFromMatrix(countData = count_pair, colData = coldata, design = ~ sample + subgenome)
  normalizationFactors(dds) <- norm_factors
  dds <- DESeq(dds, fitType = "local")
  as.data.frame(results(dds, contrast = c("subgenome", "A", "B")))
}

run_edger_pair_offset <- function(counts_A, counts_B, len_A, len_B) {
  suppressPackageStartupMessages(library(edgeR))
  m <- ncol(counts_A)
  sample_ids <- colnames(counts_A)

  count_pair <- cbind(counts_A, counts_B)
  len_pair   <- cbind(len_A, len_B)
  colnames(count_pair) <- c(paste0(sample_ids, "_A"), paste0(sample_ids, "_B"))
  colnames(len_pair)   <- colnames(count_pair)

  sample_f <- factor(rep(sample_ids, 2))
  subg_f   <- factor(rep(c("A", "B"), each = m), levels = c("B", "A"))
  design   <- model.matrix(~ sample_f + subg_f)

  y <- DGEList(counts = count_pair)
  y <- calcNormFactors(y, method = "TMM")
  eff_lib <- y$samples$lib.size * y$samples$norm.factors
  log_offset <- sweep(log(pmax(len_pair, 1)), 2, log(eff_lib), `+`)
  y <- scaleOffset(y, log_offset)

  y <- estimateDisp(y, design)
  fit <- glmQLFit(y, design)
  as.data.frame(topTags(glmQLFTest(fit, coef = "subg_fA"), n = Inf, sort.by = "none")$table)
}

if (sys.nframe() == 0) {
  cat("Loaded run_deseq2_pair_offset() and run_edger_pair_offset().\n")
}
