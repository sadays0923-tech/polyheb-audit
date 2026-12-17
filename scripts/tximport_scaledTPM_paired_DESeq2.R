#!/usr/bin/env Rscript
# ==============================================================================
# polyheb-audit Reference Bioconductor Workflow (Plant Methods)
# Demonstrates:
#   1. Exact tximport(countsFromAbundance = "scaledTPM") import for polyploid HEB
#      (avoids lengthScaledTPM gene-length re-multiplication across homoeologs)
#   2. Within-sample paired DESeq2 static HEB model (~ sample + subgenome)
#   3. Dynamic stress x subgenome interaction model (~ condition * subgenome)
#   4. Three-level cluster-robust cross-species meta-analysis (metafor + clubSandwich CR2)
# ==============================================================================

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(data.table)
})

# --- STEP 1: Import Salmon/kallisto abundances with scaledTPM (NOT lengthScaledTPM) ---
# files <- setNames(sample_meta$quant_path, sample_meta$sample_id)
# tx2gene <- fread("tx2gene.tsv") # columns: TXNAME, GENEID
# txi_heb <- tximport(files, type = "salmon", tx2gene = tx2gene,
#                     countsFromAbundance = "scaledTPM")

# --- STEP 2: Paired Within-Sample Static HEB (~ sample + subgenome) ---
run_paired_heb_deseq2 <- function(kn_scaled_counts, sample_ids) {
  # kn_scaled_counts: integer matrix of rows = homoeolog pairs,
  #                   cols = paired (Sample1_SubA, Sample1_SubB, Sample2_SubA, Sample2_SubB, ...)
  keep <- rowSums(kn_scaled_counts >= 5) >= 2
  mat  <- round(kn_scaled_counts[keep, , drop = FALSE])
  storage.mode(mat) <- "integer"

  coldata <- data.frame(
    sample    = factor(rep(sample_ids, each = 2)),
    subgenome = factor(rep(c("SubA", "SubB"), times = length(sample_ids)), levels = c("SubB", "SubA")),
    row.names = colnames(mat)
  )
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~ sample + subgenome)
  # CRITICAL: Fix unit size factors to preserve intra-sample SubA/SubB ratio
  sizeFactors(dds) <- rep(1.0, ncol(dds))
  dds <- DESeq(dds, quiet = TRUE)
  as.data.frame(results(dds, contrast = c("subgenome", "SubA", "SubB")))
}

# --- STEP 3: Dynamic Stress x Subgenome Interaction (~ condition * subgenome) ---
run_interaction_dheb_deseq2 <- function(kn_scaled_counts, sample_ids, conditions) {
  keep <- rowSums(kn_scaled_counts >= 5) >= 3
  mat  <- round(kn_scaled_counts[keep, , drop = FALSE])
  storage.mode(mat) <- "integer"

  coldata <- data.frame(
    condition = factor(rep(conditions, each = 2), levels = c("Control", "Stress")),
    subgenome = factor(rep(c("SubA", "SubB"), times = length(sample_ids)), levels = c("SubB", "SubA")),
    row.names = colnames(mat)
  )
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata,
                                design = ~ condition + subgenome + condition:subgenome)
  dds <- DESeq(dds, quiet = TRUE)
  rn <- resultsNames(dds)
  inter_nm <- rn[grepl("conditionStress.subgenomeSubA|subgenomeSubA.conditionStress", rn)][1]
  as.data.frame(results(dds, name = inter_nm))
}

# --- STEP 4: Three-Level Cluster-Robust Meta-Analysis (metafor::rma.mv + CR2) ---
run_3level_cr2_meta <- function(df_eff) {
  # df_eff: data.frame with columns: BioProject, obs_id, yi (log2FC), vi (se^2)
  suppressPackageStartupMessages({
    library(metafor)
    library(clubSandwich)
  })
  fit <- rma.mv(yi = yi, V = vi, random = ~ 1 | BioProject / obs_id,
                data = df_eff, method = "REML")
  cr2 <- coef_test(fit, vcov = "CR2", cluster = df_eff$BioProject)
  list(fit = fit, cr2 = cr2)
}

cat("polyheb-audit Bioconductor R reference functions loaded successfully.\n")
