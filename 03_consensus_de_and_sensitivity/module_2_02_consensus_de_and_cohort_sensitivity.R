#!/usr/bin/env Rscript
# ==============================================================================
# Module 2, Step 2: 6-Way SV-Adjusted Consensus DE & Control-Cohort Sensitivity
# Pipeline: ${DOCKER_IMAGE:-rnaseq/r_de:latest}
# Universe: 18,210 shared protein-coding genes
# Primary Contrast: Tumor vs Healthy_Control (reference = Healthy_Control)
# Thresholds: padj / FDR < 0.05 AND abs(log2FC) >= 1.0
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(RColorBrewer)
  library(pheatmap)
  library(dplyr)
  library(tidyr)
  library(scales)
})

set.seed(42)
options(stringsAsFactors = FALSE)

cat("==============================================================================\n")
cat("MODULE 2, STEP 2: 6-WAY SV-ADJUSTED CONSENSUS DE & COHORT SENSITIVITY\n")
cat("==============================================================================\n\n")

# --- 1. DIRECTORY CONFIGURATION ---
BASE_OUT  <- "results/module_2_02_consensus_de_and_cohort_sensitivity"
TAB_DIR   <- file.path(BASE_OUT, "tables")
PLT_DIR   <- file.path(BASE_OUT, "plots")
RDS_DIR   <- file.path(BASE_OUT, "rds")

for (d in c(TAB_DIR, PLT_DIR, RDS_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# --- 2. INPUT DATA LOADING & PREPARATION ---
cat("[1/6] Loading Verified Inputs and Universe...\n")

# Shared protein-coding genes (18,210)
shared_genes_file <- "results/module_2_01_dual_track_qc_and_sva/tables/module_2_01_protein_coding_genes_shared.txt"
stopifnot(file.exists(shared_genes_file))
shared_genes <- scan(shared_genes_file, what = "character", quiet = TRUE)
cat(sprintf("  -> Shared protein-coding universe: %d genes\n", length(shared_genes)))

# Biotypes & Gene Name Mapping
biotype_file <- "results/05_pre_de_audit/tables/gencode_v46_gene_biotypes.tsv"
if (!file.exists(biotype_file)) {
  biotype_file <- ""
}
biotypes <- read.delim(biotype_file, stringsAsFactors = FALSE)
rownames(biotypes) <- biotypes$gene_id
gene_name_map <- setNames(biotypes$gene_name, biotypes$gene_id)
# Fallback to gene_id if gene_name is missing
gene_names <- ifelse(!is.na(gene_name_map[shared_genes]) & gene_name_map[shared_genes] != "",
                     gene_name_map[shared_genes], shared_genes)
names(gene_names) <- shared_genes

# Metadata
meta_file <- "results/05_pre_de_audit/tables/sample_normalization_qc.tsv"
if (!file.exists(meta_file)) {
  meta_file <- ""
}
meta <- read.delim(meta_file, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id
samples_all <- meta$sample_id
outliers <- if (nzchar(Sys.getenv("OUTLIER_SAMPLES", ""))) strsplit(Sys.getenv("OUTLIER_SAMPLES"), ",")[[1]] else character(0)
  samples_sub <- setdiff(samples_all, outliers)
cat(sprintf("  -> Cohort metadata: %d samples (11 Tumor, 11 Healthy_Control)\n"))
cat(sprintf("  -> Sensitivity subset: %d samples (excluding outlier_sample)\n"))

# SV Tables (Step 2.01)
sv_t1_22_file <- "results/module_2_01_dual_track_qc_and_sva/tables/module_2_01_svaseq_track1_full_cohort.tsv"
sv_t2_22_file <- "results/module_2_01_dual_track_qc_and_sva/tables/module_2_01_svaseq_track2_full_cohort.tsv"
sv_t1_21_file <- "results/module_2_01_dual_track_qc_and_sva/tables/module_2_01_svaseq_track1_sensitivity_cohort.tsv"
sv_t2_21_file <- "results/module_2_01_dual_track_qc_and_sva/tables/module_2_01_svaseq_track2_sensitivity_cohort.tsv"

sv_t1_22 <- read.delim(sv_t1_22_file, stringsAsFactors = FALSE); rownames(sv_t1_22) <- sv_t1_22$sample_id
sv_t2_22 <- read.delim(sv_t2_22_file, stringsAsFactors = FALSE); rownames(sv_t2_22) <- sv_t2_22$sample_id
sv_t1_21 <- read.delim(sv_t1_21_file, stringsAsFactors = FALSE); rownames(sv_t1_21) <- sv_t1_21$sample_id
sv_t2_21 <- read.delim(sv_t2_21_file, stringsAsFactors = FALSE); rownames(sv_t2_21) <- sv_t2_21$sample_id

# Track 1 Count Matrix (StringTie)
st_count_file <- "results/04_stringtie_quant/matrices/gene_count_matrix.csv"
st_df <- read.csv(st_count_file, check.names = FALSE, stringsAsFactors = FALSE)
st_clean_ids <- sub("\\|.*$", "", st_df$gene_id)
st_mat <- as.matrix(st_df[, samples_all])
rownames(st_mat) <- st_clean_ids
if (any(duplicated(rownames(st_mat)))) {
  st_mat <- rowsum(st_mat, group = rownames(st_mat))
}
st_mat_22 <- st_mat[shared_genes, samples_all]
st_mat_21 <- st_mat[shared_genes, samples_sub]
cat(sprintf("  -> Track 1 StringTie sliced: %d genes × 22 / %d samples\n", nrow(st_mat_22)))

# Track 2 Kallisto tximport & lengthScaledTPM
kal_tx_file     <- "results/05b_kallisto_quant/matrices/kallisto_tximport_raw.rds"
kal_scaled_file <- "results/05b_kallisto_quant/matrices/kallisto_gene_counts_lengthScaledTPM.csv"

tx_raw <- readRDS(kal_tx_file)
txi_sub_22 <- list(
  abundance           = tx_raw$abundance[shared_genes, samples_all, drop = FALSE],
  counts              = tx_raw$counts[shared_genes, samples_all, drop = FALSE],
  length              = tx_raw$length[shared_genes, samples_all, drop = FALSE],
  countsFromAbundance = tx_raw$countsFromAbundance
)
txi_sub_21 <- list(
  abundance           = tx_raw$abundance[shared_genes, samples_sub, drop = FALSE],
  counts              = tx_raw$counts[shared_genes, samples_sub, drop = FALSE],
  length              = tx_raw$length[shared_genes, samples_sub, drop = FALSE],
  countsFromAbundance = tx_raw$countsFromAbundance
)

kal_scaled_df <- read.csv(kal_scaled_file, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
kal_scaled_22 <- as.matrix(kal_scaled_df[shared_genes, samples_all])
kal_scaled_21 <- as.matrix(kal_scaled_df[shared_genes, samples_sub])
cat(sprintf("  -> Track 2 Kallisto sliced: %d genes × 22 / %d samples\n\n", nrow(kal_scaled_22)))


# ==============================================================================
# PART A: PRIMARY 6-WAY SV-ADJUSTED CONSENSUS DE (FULL COHORT)
# Model: ~ SV1 + SV2 + SV3 + condition
# ==============================================================================
cat("[2/6] Part A: Running 6 Primary SV-Adjusted DE Models (Full Cohort)...\n")

# ColData setup
coldata_t1_22 <- cbind(meta[samples_all, c("sample_id", "cohort", "condition")], sv_t1_22[samples_all, c("SV1", "SV2", "SV3")])
coldata_t1_22$condition <- factor(coldata_t1_22$condition, levels = c("Healthy_Control", "Tumor"))

coldata_t2_22 <- cbind(meta[samples_all, c("sample_id", "cohort", "condition")], sv_t2_22[samples_all, c("SV1", "SV2", "SV3")])
coldata_t2_22$condition <- factor(coldata_t2_22$condition, levels = c("Healthy_Control", "Tumor"))

design_t1_22 <- model.matrix(~ SV1 + SV2 + SV3 + condition, data = coldata_t1_22)
design_t2_22 <- model.matrix(~ SV1 + SV2 + SV3 + condition, data = coldata_t2_22)

# --- 1. T1_DESeq2 ---
cat("  -> Running [1/6] T1_DESeq2 (StringTie)...\n")
dds_t1_22 <- DESeqDataSetFromMatrix(countData = round(st_mat_22), colData = coldata_t1_22, design = ~ SV1 + SV2 + SV3 + condition)
dds_t1_22 <- DESeq(dds_t1_22, quiet = TRUE)
res_t1_deseq2_raw <- results(dds_t1_22, contrast = c("condition", "Tumor", "Healthy_Control"))
res_t1_deseq2_shrunk <- lfcShrink(dds_t1_22, coef = "condition_Tumor_vs_Healthy_Control", type = "apeglm", quiet = TRUE)

df_t1_deseq2 <- data.frame(
  gene_id               = shared_genes,
  gene_name             = gene_names[shared_genes],
  baseMean              = res_t1_deseq2_raw$baseMean,
  log2FoldChange        = res_t1_deseq2_raw$log2FoldChange,
  log2FoldChange_shrunk = res_t1_deseq2_shrunk$log2FoldChange,
  lfcSE                 = res_t1_deseq2_raw$lfcSE,
  stat                  = res_t1_deseq2_raw$stat,
  pvalue                = res_t1_deseq2_raw$pvalue,
  padj                  = res_t1_deseq2_raw$padj,
  stringsAsFactors      = FALSE
)
write.table(df_t1_deseq2, file.path(TAB_DIR, "module_2_02_de_T1_DESeq2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- 2. T1_edgeR ---
cat("  -> Running [2/6] T1_edgeR (StringTie)...\n")
dge_t1_22 <- DGEList(counts = st_mat_22)
dge_t1_22 <- calcNormFactors(dge_t1_22, method = "TMM")
dge_t1_22 <- estimateDisp(dge_t1_22, design_t1_22)
fit_t1_edger <- glmQLFit(dge_t1_22, design_t1_22, robust = TRUE)
qlf_t1_edger <- glmQLFTest(fit_t1_edger, coef = "conditionTumor")
tt_t1_edger  <- topTags(qlf_t1_edger, n = Inf, sort.by = "none")$table

df_t1_edger <- data.frame(
  gene_id          = rownames(tt_t1_edger),
  gene_name        = gene_names[rownames(tt_t1_edger)],
  logFC            = tt_t1_edger$logFC,
  logCPM           = tt_t1_edger$logCPM,
  F_stat           = tt_t1_edger$F,
  PValue           = tt_t1_edger$PValue,
  FDR              = tt_t1_edger$FDR,
  stringsAsFactors = FALSE
)
write.table(df_t1_edger, file.path(TAB_DIR, "module_2_02_de_T1_edgeR.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- 3. T1_limma_voom ---
cat("  -> Running [3/6] T1_limma_voom (StringTie)...\n")
v_t1_22 <- voom(dge_t1_22, design_t1_22, plot = FALSE)
fit_t1_voom <- lmFit(v_t1_22, design_t1_22)
fit_t1_voom <- eBayes(fit_t1_voom, robust = TRUE)
tt_t1_voom  <- topTable(fit_t1_voom, coef = "conditionTumor", number = Inf, sort.by = "none")

df_t1_limma <- data.frame(
  gene_id          = rownames(tt_t1_voom),
  gene_name        = gene_names[rownames(tt_t1_voom)],
  logFC            = tt_t1_voom$logFC,
  AveExpr          = tt_t1_voom$AveExpr,
  t_stat           = tt_t1_voom$t,
  P.Value          = tt_t1_voom$P.Value,
  adj.P.Val        = tt_t1_voom$adj.P.Val,
  B                = tt_t1_voom$B,
  stringsAsFactors = FALSE
)
write.table(df_t1_limma, file.path(TAB_DIR, "module_2_02_de_T1_limma_voom.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- 4. T2_DESeq2 ---
cat("  -> Running [4/6] T2_DESeq2 (Kallisto tximport)...\n")
dds_t2_22 <- DESeqDataSetFromTximport(txi_sub_22, colData = coldata_t2_22, design = ~ SV1 + SV2 + SV3 + condition)
dds_t2_22 <- DESeq(dds_t2_22, quiet = TRUE)
res_t2_deseq2_raw <- results(dds_t2_22, contrast = c("condition", "Tumor", "Healthy_Control"))
res_t2_deseq2_shrunk <- lfcShrink(dds_t2_22, coef = "condition_Tumor_vs_Healthy_Control", type = "apeglm", quiet = TRUE)

df_t2_deseq2 <- data.frame(
  gene_id               = shared_genes,
  gene_name             = gene_names[shared_genes],
  baseMean              = res_t2_deseq2_raw$baseMean,
  log2FoldChange        = res_t2_deseq2_raw$log2FoldChange,
  log2FoldChange_shrunk = res_t2_deseq2_shrunk$log2FoldChange,
  lfcSE                 = res_t2_deseq2_raw$lfcSE,
  stat                  = res_t2_deseq2_raw$stat,
  pvalue                = res_t2_deseq2_raw$pvalue,
  padj                  = res_t2_deseq2_raw$padj,
  stringsAsFactors      = FALSE
)
write.table(df_t2_deseq2, file.path(TAB_DIR, "module_2_02_de_T2_DESeq2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- 5. T2_edgeR ---
cat("  -> Running [5/6] T2_edgeR (Kallisto lengthScaledTPM)...\n")
dge_t2_22 <- DGEList(counts = kal_scaled_22)
dge_t2_22 <- calcNormFactors(dge_t2_22, method = "TMM")
dge_t2_22 <- estimateDisp(dge_t2_22, design_t2_22)
fit_t2_edger <- glmQLFit(dge_t2_22, design_t2_22, robust = TRUE)
qlf_t2_edger <- glmQLFTest(fit_t2_edger, coef = "conditionTumor")
tt_t2_edger  <- topTags(qlf_t2_edger, n = Inf, sort.by = "none")$table

df_t2_edger <- data.frame(
  gene_id          = rownames(tt_t2_edger),
  gene_name        = gene_names[rownames(tt_t2_edger)],
  logFC            = tt_t2_edger$logFC,
  logCPM           = tt_t2_edger$logCPM,
  F_stat           = tt_t2_edger$F,
  PValue           = tt_t2_edger$PValue,
  FDR              = tt_t2_edger$FDR,
  stringsAsFactors = FALSE
)
write.table(df_t2_edger, file.path(TAB_DIR, "module_2_02_de_T2_edgeR.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- 6. T2_limma_voom ---
cat("  -> Running [6/6] T2_limma_voom (Kallisto lengthScaledTPM)...\n")
v_t2_22 <- voom(dge_t2_22, design_t2_22, plot = FALSE)
fit_t2_voom <- lmFit(v_t2_22, design_t2_22)
fit_t2_voom <- eBayes(fit_t2_voom, robust = TRUE)
tt_t2_voom  <- topTable(fit_t2_voom, coef = "conditionTumor", number = Inf, sort.by = "none")

df_t2_limma <- data.frame(
  gene_id          = rownames(tt_t2_voom),
  gene_name        = gene_names[rownames(tt_t2_voom)],
  logFC            = tt_t2_voom$logFC,
  AveExpr          = tt_t2_voom$AveExpr,
  t_stat           = tt_t2_voom$t,
  P.Value          = tt_t2_voom$P.Value,
  adj.P.Val        = tt_t2_voom$adj.P.Val,
  B                = tt_t2_voom$B,
  stringsAsFactors = FALSE
)
write.table(df_t2_limma, file.path(TAB_DIR, "module_2_02_de_T2_limma_voom.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# --- UNIFIED 6-WAY 22-SAMPLE CONSENSUS ---
cat("  -> Building Unified 6-Way 22-Sample Consensus Table...\n")

# Align all 6 results on shared_genes
rownames(df_t1_deseq2) <- df_t1_deseq2$gene_id
rownames(df_t1_edger)  <- df_t1_edger$gene_id
rownames(df_t1_limma)  <- df_t1_limma$gene_id
rownames(df_t2_deseq2) <- df_t2_deseq2$gene_id
rownames(df_t2_edger)  <- df_t2_edger$gene_id
rownames(df_t2_limma)  <- df_t2_limma$gene_id

lfc_mat_22 <- cbind(
  T1_DESeq2     = df_t1_deseq2[shared_genes, "log2FoldChange"],
  T1_edgeR      = df_t1_edger[shared_genes, "logFC"],
  T1_limma_voom = df_t1_limma[shared_genes, "logFC"],
  T2_DESeq2     = df_t2_deseq2[shared_genes, "log2FoldChange"],
  T2_edgeR      = df_t2_edger[shared_genes, "logFC"],
  T2_limma_voom = df_t2_limma[shared_genes, "logFC"]
)
rownames(lfc_mat_22) <- shared_genes

fdr_mat_22 <- cbind(
  T1_DESeq2     = ifelse(is.na(df_t1_deseq2[shared_genes, "padj"]), 1.0, df_t1_deseq2[shared_genes, "padj"]),
  T1_edgeR      = ifelse(is.na(df_t1_edger[shared_genes, "FDR"]), 1.0, df_t1_edger[shared_genes, "FDR"]),
  T1_limma_voom = ifelse(is.na(df_t1_limma[shared_genes, "adj.P.Val"]), 1.0, df_t1_limma[shared_genes, "adj.P.Val"]),
  T2_DESeq2     = ifelse(is.na(df_t2_deseq2[shared_genes, "padj"]), 1.0, df_t2_deseq2[shared_genes, "padj"]),
  T2_edgeR      = ifelse(is.na(df_t2_edger[shared_genes, "FDR"]), 1.0, df_t2_edger[shared_genes, "FDR"]),
  T2_limma_voom = ifelse(is.na(df_t2_limma[shared_genes, "adj.P.Val"]), 1.0, df_t2_limma[shared_genes, "adj.P.Val"])
)
rownames(fdr_mat_22) <- shared_genes

# Per-method DEG boolean matrices
is_deg_up_22   <- (lfc_mat_22 >= 1.0) & (fdr_mat_22 < 0.05)
is_deg_down_22 <- (lfc_mat_22 <= -1.0) & (fdr_mat_22 < 0.05)
is_deg_any_22  <- (abs(lfc_mat_22) >= 1.0) & (fdr_mat_22 < 0.05)

# 6-way consensus: 100% concordant across all 6
cons_up_22   <- rowSums(is_deg_up_22) == 6
cons_down_22 <- rowSums(is_deg_down_22) == 6
is_cons_22   <- cons_up_22 | cons_down_22

genes_cons_22 <- shared_genes[is_cons_22]
cat(sprintf("  -> 6-Way 22-Sample Consensus: %d Total DEGs (%d UP, %d DOWN)\n\n",
            length(genes_cons_22), sum(cons_up_22), sum(cons_down_22)))

df_cons_22 <- data.frame(
  gene_id            = genes_cons_22,
  gene_name          = gene_names[genes_cons_22],
  direction          = ifelse(cons_up_22[genes_cons_22], "UP", "DOWN"),
  mean_log2FC        = rowMeans(lfc_mat_22[genes_cons_22, ]),
  max_FDR            = apply(fdr_mat_22[genes_cons_22, ], 1, max),
  lfc_T1_DESeq2      = lfc_mat_22[genes_cons_22, "T1_DESeq2"],
  lfc_T1_edgeR       = lfc_mat_22[genes_cons_22, "T1_edgeR"],
  lfc_T1_limma_voom  = lfc_mat_22[genes_cons_22, "T1_limma_voom"],
  lfc_T2_DESeq2      = lfc_mat_22[genes_cons_22, "T2_DESeq2"],
  lfc_T2_edgeR       = lfc_mat_22[genes_cons_22, "T2_edgeR"],
  lfc_T2_limma_voom  = lfc_mat_22[genes_cons_22, "T2_limma_voom"],
  fdr_T1_DESeq2      = fdr_mat_22[genes_cons_22, "T1_DESeq2"],
  fdr_T1_edgeR       = fdr_mat_22[genes_cons_22, "T1_edgeR"],
  fdr_T1_limma_voom  = fdr_mat_22[genes_cons_22, "T1_limma_voom"],
  fdr_T2_DESeq2      = fdr_mat_22[genes_cons_22, "T2_DESeq2"],
  fdr_T2_edgeR       = fdr_mat_22[genes_cons_22, "T2_edgeR"],
  fdr_T2_limma_voom  = fdr_mat_22[genes_cons_22, "T2_limma_voom"],
  stringsAsFactors   = FALSE
)
# Sort by direction and abs(mean_log2FC) descending
df_cons_22 <- df_cons_22[order(-abs(df_cons_22$mean_log2FC)), ]
write.table(df_cons_22, file.path(TAB_DIR, "module_2_02_consensus_6way_full_cohort.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# ==============================================================================
# PART B: SENSITIVITY ARM 1 — 21 SAMPLES (EXCLUDING outlier_sample)
# Track 1: ~ SV1 + condition
# Track 2: ~ SV1 + SV2 + SV3 + condition
# ==============================================================================
cat("[3/6] Part B: Sensitivity Arm 1 (21 Samples)...\n")

coldata_t1_21 <- cbind(meta[samples_sub, c("sample_id", "cohort", "condition")], sv_t1_21[samples_sub, "SV1", drop = FALSE])
coldata_t1_21$condition <- factor(coldata_t1_21$condition, levels = c("Healthy_Control", "Tumor"))

coldata_t2_21 <- cbind(meta[samples_sub, c("sample_id", "cohort", "condition")], sv_t2_21[samples_sub, c("SV1", "SV2", "SV3")])
coldata_t2_21$condition <- factor(coldata_t2_21$condition, levels = c("Healthy_Control", "Tumor"))

design_t1_21 <- model.matrix(~ SV1 + condition, data = coldata_t1_21)
design_t2_21 <- model.matrix(~ SV1 + SV2 + SV3 + condition, data = coldata_t2_21)

# 1. T1_DESeq2 (21)
dds_t1_21 <- DESeqDataSetFromMatrix(countData = round(st_mat_21), colData = coldata_t1_21, design = ~ SV1 + condition)
dds_t1_21 <- DESeq(dds_t1_21, quiet = TRUE)
res_t1_21 <- results(dds_t1_21, contrast = c("condition", "Tumor", "Healthy_Control"))

# 2. T1_edgeR (21)
dge_t1_21 <- DGEList(counts = st_mat_21)
dge_t1_21 <- calcNormFactors(dge_t1_21, method = "TMM")
dge_t1_21 <- estimateDisp(dge_t1_21, design_t1_21)
fit_t1_21 <- glmQLFit(dge_t1_21, design_t1_21, robust = TRUE)
qlf_t1_21 <- glmQLFTest(fit_t1_21, coef = "conditionTumor")
tt_t1_21  <- topTags(qlf_t1_21, n = Inf, sort.by = "none")$table

# 3. T1_limma_voom (21)
v_t1_21 <- voom(dge_t1_21, design_t1_21, plot = FALSE)
fit_v_t1_21 <- lmFit(v_t1_21, design_t1_21)
fit_v_t1_21 <- eBayes(fit_v_t1_21, robust = TRUE)
tt_v_t1_21  <- topTable(fit_v_t1_21, coef = "conditionTumor", number = Inf, sort.by = "none")

# 4. T2_DESeq2 (21)
dds_t2_21 <- DESeqDataSetFromTximport(txi_sub_21, colData = coldata_t2_21, design = ~ SV1 + SV2 + SV3 + condition)
dds_t2_21 <- DESeq(dds_t2_21, quiet = TRUE)
res_t2_21 <- results(dds_t2_21, contrast = c("condition", "Tumor", "Healthy_Control"))

# 5. T2_edgeR (21)
dge_t2_21 <- DGEList(counts = kal_scaled_21)
dge_t2_21 <- calcNormFactors(dge_t2_21, method = "TMM")
dge_t2_21 <- estimateDisp(dge_t2_21, design_t2_21)
fit_t2_21 <- glmQLFit(dge_t2_21, design_t2_21, robust = TRUE)
qlf_t2_21 <- glmQLFTest(fit_t2_21, coef = "conditionTumor")
tt_t2_21  <- topTags(qlf_t2_21, n = Inf, sort.by = "none")$table

# 6. T2_limma_voom (21)
v_t2_21 <- voom(dge_t2_21, design_t2_21, plot = FALSE)
fit_v_t2_21 <- lmFit(v_t2_21, design_t2_21)
fit_v_t2_21 <- eBayes(fit_v_t2_21, robust = TRUE)
tt_v_t2_21  <- topTable(fit_v_t2_21, coef = "conditionTumor", number = Inf, sort.by = "none")

# Assemble 21-sample matrices
lfc_mat_21 <- cbind(
  T1_DESeq2     = res_t1_21[shared_genes, "log2FoldChange"],
  T1_edgeR      = tt_t1_21[shared_genes, "logFC"],
  T1_limma_voom = tt_v_t1_21[shared_genes, "logFC"],
  T2_DESeq2     = res_t2_21[shared_genes, "log2FoldChange"],
  T2_edgeR      = tt_t2_21[shared_genes, "logFC"],
  T2_limma_voom = tt_v_t2_21[shared_genes, "logFC"]
)
rownames(lfc_mat_21) <- shared_genes

fdr_mat_21 <- cbind(
  T1_DESeq2     = ifelse(is.na(res_t1_21[shared_genes, "padj"]), 1.0, res_t1_21[shared_genes, "padj"]),
  T1_edgeR      = ifelse(is.na(tt_t1_21[shared_genes, "FDR"]), 1.0, tt_t1_21[shared_genes, "FDR"]),
  T1_limma_voom = ifelse(is.na(tt_v_t1_21[shared_genes, "adj.P.Val"]), 1.0, tt_v_t1_21[shared_genes, "adj.P.Val"]),
  T2_DESeq2     = ifelse(is.na(res_t2_21[shared_genes, "padj"]), 1.0, res_t2_21[shared_genes, "padj"]),
  T2_edgeR      = ifelse(is.na(tt_t2_21[shared_genes, "FDR"]), 1.0, tt_t2_21[shared_genes, "FDR"]),
  T2_limma_voom = ifelse(is.na(tt_v_t2_21[shared_genes, "adj.P.Val"]), 1.0, tt_v_t2_21[shared_genes, "adj.P.Val"])
)
rownames(fdr_mat_21) <- shared_genes

is_deg_up_21   <- (lfc_mat_21 >= 1.0) & (fdr_mat_21 < 0.05)
is_deg_down_21 <- (lfc_mat_21 <= -1.0) & (fdr_mat_21 < 0.05)
is_deg_any_21  <- (abs(lfc_mat_21) >= 1.0) & (fdr_mat_21 < 0.05)
cons_up_21     <- rowSums(is_deg_up_21) == 6
cons_down_21   <- rowSums(is_deg_down_21) == 6
is_cons_21     <- cons_up_21 | cons_down_21
genes_cons_21  <- shared_genes[is_cons_21]

cat(sprintf("  -> 6-Way 21-Sample Consensus: %d Total DEGs (%d UP, %d DOWN)\n",
            length(genes_cons_21), sum(cons_up_21), sum(cons_down_21)))

# Overlap metrics
overlap_count <- length(intersect(genes_cons_22, genes_cons_21))
union_count   <- length(union(genes_cons_22, genes_cons_21))
jaccard_index <- overlap_count / union_count
pct_retention <- 100 * overlap_count / length(genes_cons_22)
cat(sprintf("  -> 21-Sample Sensitivity Overlap: %d / %d (%.2f%% retention, Jaccard = %.4f)\n\n",
            overlap_count, length(genes_cons_22), pct_retention, jaccard_index))

df_cons_21 <- data.frame(
  gene_id            = genes_cons_21,
  gene_name          = gene_names[genes_cons_21],
  direction          = ifelse(cons_up_21[genes_cons_21], "UP", "DOWN"),
  mean_log2FC        = rowMeans(lfc_mat_21[genes_cons_21, ]),
  max_FDR            = apply(fdr_mat_21[genes_cons_21, ], 1, max),
  lfc_T1_DESeq2      = lfc_mat_21[genes_cons_21, "T1_DESeq2"],
  lfc_T1_edgeR       = lfc_mat_21[genes_cons_21, "T1_edgeR"],
  lfc_T1_limma_voom  = lfc_mat_21[genes_cons_21, "T1_limma_voom"],
  lfc_T2_DESeq2      = lfc_mat_21[genes_cons_21, "T2_DESeq2"],
  lfc_T2_edgeR       = lfc_mat_21[genes_cons_21, "T2_edgeR"],
  lfc_T2_limma_voom  = lfc_mat_21[genes_cons_21, "T2_limma_voom"],
  fdr_T1_DESeq2      = fdr_mat_21[genes_cons_21, "T1_DESeq2"],
  fdr_T1_edgeR       = fdr_mat_21[genes_cons_21, "T1_edgeR"],
  fdr_T1_limma_voom  = fdr_mat_21[genes_cons_21, "T1_limma_voom"],
  fdr_T2_DESeq2      = fdr_mat_21[genes_cons_21, "T2_DESeq2"],
  fdr_T2_edgeR       = fdr_mat_21[genes_cons_21, "T2_edgeR"],
  fdr_T2_limma_voom  = fdr_mat_21[genes_cons_21, "T2_limma_voom"],
  stringsAsFactors   = FALSE
)
df_cons_21 <- df_cons_21[order(-abs(df_cons_21$mean_log2FC)), ]
write.table(df_cons_21, file.path(TAB_DIR, "module_2_02_consensus_6way_sensitivity_cohort.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# ==============================================================================
# PART C: SENSITIVITY ARM 2 — PER-COHORT CONTROL CONSISTENCY CHECK
# Contrast: Case_Cohort (Tumor) vs each control cohort individually
# Model: ~ condition (no SVs)
# ==============================================================================
cat("[4/6] Part C: Sensitivity Arm 2 (Per-Cohort Control Consistency)...\n")

tumor_samples <- rownames(meta)[meta$condition == "Tumor" & meta$cohort == "Case_Cohort"]
control_cohorts <- c("Control_Cohort", "Control_Cohort", "Control_Cohort")

pairwise_results <- list()

for (coh in control_cohorts) {
  ctrl_samples <- rownames(meta)[meta$condition == "Healthy_Control" & meta$cohort == coh]
  pair_samples <- c(ctrl_samples, tumor_samples)
  cat(sprintf("  -> Testing Case_Cohort (n=%d) vs %s (n=%d)...\n",
              length(tumor_samples), coh, length(ctrl_samples)))
  
  txi_pair <- list(
    abundance           = tx_raw$abundance[shared_genes, pair_samples, drop = FALSE],
    counts              = tx_raw$counts[shared_genes, pair_samples, drop = FALSE],
    length              = tx_raw$length[shared_genes, pair_samples, drop = FALSE],
    countsFromAbundance = tx_raw$countsFromAbundance
  )
  coldata_pair <- meta[pair_samples, c("sample_id", "cohort", "condition")]
  coldata_pair$condition <- factor(coldata_pair$condition, levels = c("Healthy_Control", "Tumor"))
  
  dds_pair <- DESeqDataSetFromTximport(txi_pair, colData = coldata_pair, design = ~ condition)
  dds_pair <- DESeq(dds_pair, quiet = TRUE)
  res_pair <- results(dds_pair, contrast = c("condition", "Tumor", "Healthy_Control"))
  
  pairwise_results[[coh]] <- list(
    dds  = dds_pair,
    lfc  = setNames(res_pair$log2FoldChange, shared_genes),
    fdr  = setNames(ifelse(is.na(res_pair$padj), 1.0, res_pair$padj), shared_genes)
  )
}

# Annotate every gene in 6-way 22-sample consensus
cat("  -> Annotating Master Tiered Consensus Table...\n")
df_master <- df_cons_22

df_master$lfc_vs_Control_Cohort <- pairwise_results[["Control_Cohort"]]$lfc[df_master$gene_id]
df_master$fdr_vs_Control_Cohort <- pairwise_results[["Control_Cohort"]]$fdr[df_master$gene_id]

df_master$lfc_vs_Control_Cohort <- pairwise_results[["Control_Cohort"]]$lfc[df_master$gene_id]
df_master$fdr_vs_Control_Cohort <- pairwise_results[["Control_Cohort"]]$fdr[df_master$gene_id]

df_master$lfc_vs_Control_Cohort <- pairwise_results[["Control_Cohort"]]$lfc[df_master$gene_id]
df_master$fdr_vs_Control_Cohort <- pairwise_results[["Control_Cohort"]]$fdr[df_master$gene_id]

# Direction concordant (same sign as primary mean_log2FC)
prim_sign <- sign(df_master$mean_log2FC)
dir_c1 <- sign(df_master$lfc_vs_Control_Cohort) == prim_sign
dir_c2 <- sign(df_master$lfc_vs_Control_Cohort) == prim_sign
dir_c3 <- sign(df_master$lfc_vs_Control_Cohort) == prim_sign
df_master$n_cohorts_dir_concordant <- as.integer(dir_c1) + as.integer(dir_c2) + as.integer(dir_c3)

# Significance concordant (direction concordant AND fdr < 0.05)
sig_c1 <- dir_c1 & (df_master$fdr_vs_Control_Cohort < 0.05)
sig_c2 <- dir_c2 & (df_master$fdr_vs_Control_Cohort < 0.05)
sig_c3 <- dir_c3 & (df_master$fdr_vs_Control_Cohort < 0.05)
df_master$n_cohorts_sig_concordant <- as.integer(sig_c1) + as.integer(sig_c2) + as.integer(sig_c3)

# In 21-sample consensus
df_master$in_21sample_consensus <- df_master$gene_id %in% genes_cons_21

# Tiers assignment:
# Tier1_Gold: in 6-way 22-sample AND 21-sample consensus AND n_cohorts_sig_concordant == 3
# Tier2_High: in 6-way 22-sample AND n_cohorts_dir_concordant == 3 AND n_cohorts_sig_concordant >= 2 (not Tier1)
# Tier3_Standard: remaining 6-way 22-sample consensus DEGs
df_master$Tier <- "Tier3_Standard"
is_tier1 <- df_master$in_21sample_consensus & (df_master$n_cohorts_sig_concordant == 3)
is_tier2 <- !is_tier1 & (df_master$n_cohorts_dir_concordant == 3) & (df_master$n_cohorts_sig_concordant >= 2)

df_master$Tier[is_tier1] <- "Tier1_Gold"
df_master$Tier[is_tier2] <- "Tier2_High"

# Order: Tier1_Gold -> Tier2_High -> Tier3_Standard, then by abs(mean_log2FC) desc
tier_factor <- factor(df_master$Tier, levels = c("Tier1_Gold", "Tier2_High", "Tier3_Standard"))
df_master <- df_master[order(tier_factor, -abs(df_master$mean_log2FC)), ]
write.table(df_master, file.path(TAB_DIR, "module_2_02_master_consensus_degs_tiered.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

n_t1 <- sum(df_master$Tier == "Tier1_Gold")
n_t2 <- sum(df_master$Tier == "Tier2_High")
n_t3 <- sum(df_master$Tier == "Tier3_Standard")
cat(sprintf("  -> Master Consensus Tiers: %d Tier1_Gold, %d Tier2_High, %d Tier3_Standard\n\n",
            n_t1, n_t2, n_t3))

# --- SUMMARY TABLE ---
summary_rows <- list(
  # 22-sample individual methods
  c(Category = "Primary_full_cohort", Method = "T1_DESeq2",
    Total_DEGs = sum(is_deg_any_22[, "T1_DESeq2"]), UP = sum(is_deg_up_22[, "T1_DESeq2"]), DOWN = sum(is_deg_down_22[, "T1_DESeq2"])),
  c(Category = "Primary_full_cohort", Method = "T1_edgeR",
    Total_DEGs = sum(is_deg_any_22[, "T1_edgeR"]), UP = sum(is_deg_up_22[, "T1_edgeR"]), DOWN = sum(is_deg_down_22[, "T1_edgeR"])),
  c(Category = "Primary_full_cohort", Method = "T1_limma_voom",
    Total_DEGs = sum(is_deg_any_22[, "T1_limma_voom"]), UP = sum(is_deg_up_22[, "T1_limma_voom"]), DOWN = sum(is_deg_down_22[, "T1_limma_voom"])),
  c(Category = "Primary_full_cohort", Method = "T2_DESeq2",
    Total_DEGs = sum(is_deg_any_22[, "T2_DESeq2"]), UP = sum(is_deg_up_22[, "T2_DESeq2"]), DOWN = sum(is_deg_down_22[, "T2_DESeq2"])),
  c(Category = "Primary_full_cohort", Method = "T2_edgeR",
    Total_DEGs = sum(is_deg_any_22[, "T2_edgeR"]), UP = sum(is_deg_up_22[, "T2_edgeR"]), DOWN = sum(is_deg_down_22[, "T2_edgeR"])),
  c(Category = "Primary_full_cohort", Method = "T2_limma_voom",
    Total_DEGs = sum(is_deg_any_22[, "T2_limma_voom"]), UP = sum(is_deg_up_22[, "T2_limma_voom"]), DOWN = sum(is_deg_down_22[, "T2_limma_voom"])),
  # 22-sample 6-way consensus
  c(Category = "Consensus_full_cohort", Method = "6way_Consensus_full_cohort",
    Total_DEGs = nrow(df_cons_22), UP = sum(df_cons_22$direction == "UP"), DOWN = sum(df_cons_22$direction == "DOWN")),
  # 21-sample individual methods
  c(Category = "Sensitivity_sensitivity_cohort", Method = "T1_DESeq2_21",
    Total_DEGs = sum(is_deg_any_21[, "T1_DESeq2"]), UP = sum(is_deg_up_21[, "T1_DESeq2"]), DOWN = sum(is_deg_down_21[, "T1_DESeq2"])),
  c(Category = "Sensitivity_sensitivity_cohort", Method = "T1_edgeR_21",
    Total_DEGs = sum(is_deg_any_21[, "T1_edgeR"]), UP = sum(is_deg_up_21[, "T1_edgeR"]), DOWN = sum(is_deg_down_21[, "T1_edgeR"])),
  c(Category = "Sensitivity_sensitivity_cohort", Method = "T1_limma_voom_21",
    Total_DEGs = sum(is_deg_any_21[, "T1_limma_voom"]), UP = sum(is_deg_up_21[, "T1_limma_voom"]), DOWN = sum(is_deg_down_21[, "T1_limma_voom"])),
  c(Category = "Sensitivity_sensitivity_cohort", Method = "T2_DESeq2_21",
    Total_DEGs = sum(is_deg_any_21[, "T2_DESeq2"]), UP = sum(is_deg_up_21[, "T2_DESeq2"]), DOWN = sum(is_deg_down_21[, "T2_DESeq2"])),
  c(Category = "Sensitivity_sensitivity_cohort", Method = "T2_edgeR_21",
    Total_DEGs = sum(is_deg_any_21[, "T2_edgeR"]), UP = sum(is_deg_up_21[, "T2_edgeR"]), DOWN = sum(is_deg_down_21[, "T2_edgeR"])),
  c(Category = "Sensitivity_sensitivity_cohort", Method = "T2_limma_voom_21",
    Total_DEGs = sum(is_deg_any_21[, "T2_limma_voom"]), UP = sum(is_deg_up_21[, "T2_limma_voom"]), DOWN = sum(is_deg_down_21[, "T2_limma_voom"])),
  # 21-sample 6-way consensus
  c(Category = "Consensus_sensitivity_cohort", Method = "6way_Consensus_sensitivity_cohort",
    Total_DEGs = nrow(df_cons_21), UP = sum(df_cons_21$direction == "UP"), DOWN = sum(df_cons_21$direction == "DOWN")),
  # Tiers
  c(Category = "Consensus_Tiers", Method = "Tier1_Gold",
    Total_DEGs = n_t1, UP = sum(df_master$Tier == "Tier1_Gold" & df_master$direction == "UP"), DOWN = sum(df_master$Tier == "Tier1_Gold" & df_master$direction == "DOWN")),
  c(Category = "Consensus_Tiers", Method = "Tier2_High",
    Total_DEGs = n_t2, UP = sum(df_master$Tier == "Tier2_High" & df_master$direction == "UP"), DOWN = sum(df_master$Tier == "Tier2_High" & df_master$direction == "DOWN")),
  c(Category = "Consensus_Tiers", Method = "Tier3_Standard",
    Total_DEGs = n_t3, UP = sum(df_master$Tier == "Tier3_Standard" & df_master$direction == "UP"), DOWN = sum(df_master$Tier == "Tier3_Standard" & df_master$direction == "DOWN"))
)
df_summary <- as.data.frame(do.call(rbind, summary_rows), stringsAsFactors = FALSE)
df_summary$Total_DEGs <- as.integer(df_summary$Total_DEGs)
df_summary$UP         <- as.integer(df_summary$UP)
df_summary$DOWN       <- as.integer(df_summary$DOWN)
write.table(df_summary, file.path(TAB_DIR, "module_2_02_de_method_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# ==============================================================================
# PART D: PUBLICATION-GRADE PLOTS (PDF + 300 DPI PNG)
# ==============================================================================
cat("[5/6] Part D: Generating Publication-Grade Visualizations...\n")

# --- PLOT 1: 6-Way Overlap / UpSet Barplot ---
cat("  -> Plot 1: 6-Way Overlap Barplot (module_2_02_upset_6way_consensus)...\n")
# We calculate set intersections across the 6 methods
methods_order <- c("T1_DESeq2", "T1_edgeR", "T1_limma_voom", "T2_DESeq2", "T2_edgeR", "T2_limma_voom")
method_labels <- c("Track 1: DESeq2", "Track 1: edgeR", "Track 1: limma-voom",
                   "Track 2: DESeq2", "Track 2: edgeR", "Track 2: limma-voom")
names(method_labels) <- methods_order

# Build intersection pattern binary strings for every gene
pattern_mat <- is_deg_any_22[, methods_order]
pattern_strings <- apply(pattern_mat, 1, function(r) paste0(as.integer(r), collapse = ""))

# Filter only genes that are DEG in at least 1 method
pattern_strings <- pattern_strings[rowSums(pattern_mat) > 0]
pattern_counts  <- sort(table(pattern_strings), decreasing = TRUE)

# Select top 15 patterns
top_patterns <- names(head(pattern_counts, 15))
df_patterns <- data.frame(
  pattern = factor(top_patterns, levels = top_patterns),
  count   = as.numeric(pattern_counts[top_patterns]),
  is_6way = top_patterns == "111111"
)

p1_top <- ggplot(df_patterns, aes(x = pattern, y = count, fill = is_6way)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = comma(count)), vjust = -0.4, size = 3.5, fontface = "bold") +
  scale_fill_manual(values = c("FALSE" = "#4393C3", "TRUE" = "#D6604D"), guide = "none") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.15))) +
  labs(title = sprintf("6-Way SV-Adjusted DE Consensus Overlap Across %d Samples", nrow(meta)),
       subtitle = sprintf("6-Way 100%% Concordant Consensus: %d genes (highlighted in red)", length(genes_cons_22)),
       x = NULL, y = "Gene Count") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 11, color = "grey30"))

# Matrix grid
grid_df <- expand.grid(pattern = top_patterns, method = methods_order)
grid_df$method <- factor(grid_df$method, levels = rev(methods_order))
grid_df$pattern <- factor(grid_df$pattern, levels = top_patterns)
grid_df$present <- mapply(function(p, m) {
  idx <- which(methods_order == m)
  substr(p, idx, idx) == "1"
}, grid_df$pattern, grid_df$method)

p1_bottom <- ggplot(grid_df, aes(x = pattern, y = method)) +
  geom_point(aes(color = present), size = 4.5) +
  scale_color_manual(values = c("FALSE" = "grey85", "TRUE" = "black"), guide = "none") +
  scale_y_discrete(labels = method_labels) +
  labs(x = "Intersection Combinations (Top 15 Patterns)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(face = "bold", color = "black"))

# Combine using base grid layout
library(grid)
pdf(file.path(PLT_DIR, "module_2_02_upset_6way_consensus.pdf"), width = 11, height = 7)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(2.2, 1.2), "null"))))
print(p1_top, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p1_bottom, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()

png(file.path(PLT_DIR, "module_2_02_upset_6way_consensus.png"), width = 3300, height = 2100, res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(2.2, 1.2), "null"))))
print(p1_top, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p1_bottom, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()


# --- PLOT 2: Volcano Plot (Track 2 DESeq2 with Tier Highlighting) ---
cat("  -> Plot 2: Volcano Plot (module_2_02_volcano_track2_deseq2_tiered)...\n")

volcano_df <- df_t2_deseq2
volcano_df$Tier <- "Non_Significant"
volcano_df$padj_clean <- ifelse(is.na(volcano_df$padj), 1.0, volcano_df$padj)
volcano_df$neg_log10_padj <- -log10(pmax(volcano_df$padj_clean, 1e-50))

# Annotate tiers on volcano
rownames(volcano_df) <- volcano_df$gene_id
volcano_df[df_master$gene_id, "Tier"] <- df_master$Tier

volcano_df$Status <- "Not Significant"
volcano_df$Status[volcano_df$Tier == "Tier1_Gold" & volcano_df$log2FoldChange > 0] <- "Tier 1 Gold (UP)"
volcano_df$Status[volcano_df$Tier == "Tier1_Gold" & volcano_df$log2FoldChange < 0] <- "Tier 1 Gold (DOWN)"
volcano_df$Status[volcano_df$Tier %in% c("Tier2_High", "Tier3_Standard") & volcano_df$log2FoldChange > 0] <- "Tier 2/3 (UP)"
volcano_df$Status[volcano_df$Tier %in% c("Tier2_High", "Tier3_Standard") & volcano_df$log2FoldChange < 0] <- "Tier 2/3 (DOWN)"

status_colors <- c(
  "Tier 1 Gold (UP)"   = "#B2182B",
  "Tier 1 Gold (DOWN)" = "#2166AC",
  "Tier 2/3 (UP)"      = "#F4A582",
  "Tier 2/3 (DOWN)"    = "#92C5DE",
  "Not Significant"    = "grey80"
)

# Canonical target condition markers to label
canonical_genes <- c("MKI67", "TOP2A", "CDK1", "BIRC5", "MMP1", "MMP10", "CXCL8",
                     "MAL", "CRISP3", "KRT4", "KRT13", "SPRR1A", "SPRR1B", "CLCA4", "SCGB2A2")

# Identify top hits to label: canonicals in Tier1, plus top 10 UP and top 10 DOWN by padj
tier1_df <- volcano_df[volcano_df$Tier == "Tier1_Gold", ]
canonical_hits <- tier1_df$gene_id[tier1_df$gene_name %in% canonical_genes]
top_up_hits    <- head(tier1_df$gene_id[order(tier1_df$padj_clean, -tier1_df$log2FoldChange) & tier1_df$log2FoldChange > 0], 15)
top_down_hits  <- head(tier1_df$gene_id[order(tier1_df$padj_clean, tier1_df$log2FoldChange) & tier1_df$log2FoldChange < 0], 15)

genes_to_label <- unique(c(canonical_hits, top_up_hits, top_down_hits))
label_df <- volcano_df[genes_to_label, ]

p2 <- ggplot(volcano_df, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(color = Status), alpha = 0.65, size = 1.3) +
  scale_color_manual(values = status_colors) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_vline(xintercept = c(-1.0, 1.0), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_text_repel(data = label_df, aes(label = gene_name),
                  size = 3.2, fontface = "bold", max.overlaps = 30,
                  box.padding = 0.4, point.padding = 0.2, segment.color = "grey30") +
  scale_x_continuous(limits = c(-10, 12), breaks = seq(-10, 12, by = 2)) +
  labs(title = "Volcano Plot: Track 2 Kallisto DESeq2 (Tiered Consensus Overlay)",
       subtitle = sprintf("Highlighted: %d Tier 1 Gold DEGs (padj < 0.05, |log2FC| >= 1.0, 3/3 Cohort Validated)", n_t1),
       x = expression(Log[2]~Fold~Change~(Tumor~vs~Healthy~Control)),
       y = expression(-Log[10]~(Adjusted~P-value))) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10.5, color = "grey30"),
        legend.position = "right",
        legend.title = element_text(face = "bold"))

ggsave(file.path(PLT_DIR, "module_2_02_volcano_track2_deseq2_tiered.pdf"), p2, width = 10, height = 7)
ggsave(file.path(PLT_DIR, "module_2_02_volcano_track2_deseq2_tiered.png"), p2, width = 10, height = 7, dpi = 300)


# --- PLOT 3: Track 1 vs Track 2 LFC Concordance Scatter Plot ---
cat("  -> Plot 3: Track 1 vs Track 2 LFC Concordance (module_2_02_lfc_concordance_track1_vs_track2)...\n")

lfc_comp_df <- data.frame(
  gene_id   = shared_genes,
  gene_name = gene_names[shared_genes],
  lfc_t1    = df_t1_deseq2[shared_genes, "log2FoldChange"],
  lfc_t2    = df_t2_deseq2[shared_genes, "log2FoldChange"],
  Tier      = "Non_Consensus",
  stringsAsFactors = FALSE
)
rownames(lfc_comp_df) <- lfc_comp_df$gene_id
lfc_comp_df[df_master$gene_id, "Tier"] <- df_master$Tier

# Filter finite LFCs for correlation
valid_lfc <- is.finite(lfc_comp_df$lfc_t1) & is.finite(lfc_comp_df$lfc_t2)
pearson_r  <- cor(lfc_comp_df$lfc_t1[valid_lfc], lfc_comp_df$lfc_t2[valid_lfc], method = "pearson")
spearman_rho <- cor(lfc_comp_df$lfc_t1[valid_lfc], lfc_comp_df$lfc_t2[valid_lfc], method = "spearman")
cat(sprintf("  -> LFC Concordance across %d shared genes: Pearson r = %.4f, Spearman rho = %.4f\n",
            sum(valid_lfc), pearson_r, spearman_rho))

p3 <- ggplot(lfc_comp_df, aes(x = lfc_t1, y = lfc_t2)) +
  geom_point(data = subset(lfc_comp_df, Tier == "Non_Consensus"),
             color = "grey75", alpha = 0.4, size = 1.0) +
  geom_point(data = subset(lfc_comp_df, Tier %in% c("Tier2_High", "Tier3_Standard")),
             aes(color = Tier), alpha = 0.6, size = 1.3) +
  geom_point(data = subset(lfc_comp_df, Tier == "Tier1_Gold"),
             aes(color = Tier), alpha = 0.8, size = 1.8) +
  scale_color_manual(values = c("Tier1_Gold" = "#B2182B", "Tier2_High" = "#D6604D", "Tier3_Standard" = "#4393C3")) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey30", linewidth = 0.7) +
  geom_smooth(method = "lm", color = "black", linewidth = 0.7, se = FALSE) +
  annotate("label", x = -6, y = 8,
           label = sprintf("Pearson r = %.4f\nSpearman \u03c1 = %.4f\nN = %s genes",
                           pearson_r, spearman_rho, comma(sum(valid_lfc))),
           fill = "white", size = 4.2, fontface = "bold", label.size = 0.3) +
  scale_x_continuous(limits = c(-10, 12), breaks = seq(-10, 12, by = 2)) +
  scale_y_continuous(limits = c(-10, 12), breaks = seq(-10, 12, by = 2)) +
  labs(title = "Dual-Track Effect Size Concordance (DESeq2 log2FC)",
       subtitle = "Track 1 (StringTie) vs Track 2 (Kallisto tximport) across 18,210 Shared Protein-Coding Genes",
       x = expression(Track~1~StringTie~Log[2]~Fold~Change),
       y = expression(Track~2~Kallisto~tximport~Log[2]~Fold~Change)) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10.5, color = "grey30"),
        legend.position = "right",
        legend.title = element_text(face = "bold"))

ggsave(file.path(PLT_DIR, "module_2_02_lfc_concordance_track1_vs_track2.pdf"), p3, width = 8, height = 7)
ggsave(file.path(PLT_DIR, "module_2_02_lfc_concordance_track1_vs_track2.png"), p3, width = 8, height = 7, dpi = 300)


# --- PLOT 4: Top 50 Tier 1 Z-Scored Heatmap on SV-Corrected VST ---
cat("  -> Plot 4: Top 50 Tier 1 Heatmap (module_2_02_top50_tier1_heatmap_sv_corrected)...\n")

# Compute VST and SV-correction on Track 2 (Kallisto) %d samples
vst_t2 <- vst(dds_t2_22, blind = FALSE)
vst_mat <- assay(vst_t2)

# SV-corrected VST matrix using limma::removeBatchEffect
sv_covar <- as.matrix(sv_t2_22[samples_all, c("SV1", "SV2", "SV3")])
vst_sv_corrected <- removeBatchEffect(vst_mat, covariates = sv_covar, design = model.matrix(~ condition, data = coldata_t2_22))

# Select top 25 UP and top 25 DOWN Tier 1 Gold genes (ordered by abs(mean_log2FC))
tier1_master <- df_master[df_master$Tier == "Tier1_Gold", ]
top25_up   <- head(tier1_master$gene_id[tier1_master$direction == "UP"], 25)
top25_down <- head(tier1_master$gene_id[tier1_master$direction == "DOWN"], 25)
top50_genes <- c(top25_up, top25_down)

heatmap_mat <- vst_sv_corrected[top50_genes, samples_all]
# Z-score row-wise
heatmap_z <- t(scale(t(heatmap_mat)))
rownames(heatmap_z) <- gene_names[top50_genes]

# Column annotation dataframe
col_ann <- data.frame(
  Condition = coldata_t2_22[samples_all, "condition"],
  Cohort    = coldata_t2_22[samples_all, "cohort"]
)
rownames(col_ann) <- samples_all

ann_colors <- list(
  Condition = c("Healthy_Control" = "#2166AC", "Tumor" = "#B2182B"),
  Cohort    = setNames(colorRampPalette(RColorBrewer::brewer.pal(max(3, min(8, length(unique(meta$cohort)))), "Dark2"))(length(unique(meta$cohort))), unique(meta$cohort))
)

# Heatmap color scale (divergent blue-white-red)
heat_colors <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)

pdf(file.path(PLT_DIR, "module_2_02_top50_tier1_heatmap_sv_corrected.pdf"), width = 9, height = 11)
pheatmap(
  heatmap_z,
  color             = heat_colors,
  annotation_col    = col_ann,
  annotation_colors = ann_colors,
  scale             = "none",
  cluster_rows      = TRUE,
  cluster_cols      = TRUE,
  show_colnames     = TRUE,
  show_rownames     = TRUE,
  fontsize          = 9,
  fontsize_row      = 8,
  fontsize_col      = 8,
  main              = "Top 50 Tier 1 Gold Consensus DEGs (SV-Corrected VST Expression)"
)
dev.off()

png(file.path(PLT_DIR, "module_2_02_top50_tier1_heatmap_sv_corrected.png"), width = 2700, height = 3300, res = 300)
pheatmap(
  heatmap_z,
  color             = heat_colors,
  annotation_col    = col_ann,
  annotation_colors = ann_colors,
  scale             = "none",
  cluster_rows      = TRUE,
  cluster_cols      = TRUE,
  show_colnames     = TRUE,
  show_rownames     = TRUE,
  fontsize          = 9,
  fontsize_row      = 8,
  fontsize_col      = 8,
  main              = "Top 50 Tier 1 Gold Consensus DEGs (SV-Corrected VST Expression)"
)
dev.off()
cat("  -> Saved all 4 publication-grade figures (PDF + 300 DPI PNG)\n\n")


# ==============================================================================
# PART E: SAVE RDS OBJECTS & METRICS
# ==============================================================================
cat("[6/6] Part E: Saving Complete R Data Objects...\n")

de_objects <- list(
  meta              = meta,
  meta_all          = meta,
  meta_22           = meta,
  shared_genes      = shared_genes,
  gene_names        = gene_names,
  # 22-sample models
  primary_22 = list(
    dds_t1_22       = dds_t1_22,
    fit_t1_edger    = fit_t1_edger,
    fit_t1_voom     = fit_t1_voom,
    dds_t2_22       = dds_t2_22,
    fit_t2_edger    = fit_t2_edger,
    fit_t2_voom     = fit_t2_voom,
    lfc_mat_22      = lfc_mat_22,
    fdr_mat_22      = fdr_mat_22,
    df_cons_22      = df_cons_22
  ),
  # 21-sample models
  sensitivity_21 = list(
    dds_t1_21       = dds_t1_21,
    fit_t1_21       = fit_t1_21,
    fit_v_t1_21     = fit_v_t1_21,
    dds_t2_21       = dds_t2_21,
    fit_t2_21       = fit_t2_21,
    fit_v_t2_21     = fit_v_t2_21,
    lfc_mat_21      = lfc_mat_21,
    fdr_mat_21      = fdr_mat_21,
    df_cons_21      = df_cons_21,
    overlap_count   = overlap_count,
    jaccard_index   = jaccard_index,
    pct_retention   = pct_retention
  ),
  # Pairwise cohort sensitivity
  pairwise_cohorts  = pairwise_results,
  # Master tiered consensus
  df_master         = df_master,
  df_summary        = df_summary,
  # Concordance stats
  lfc_concordance   = list(pearson_r = pearson_r, spearman_rho = spearman_rho)
)

rds_file <- file.path(RDS_DIR, "module_2_02_de_results_objects.rds")
saveRDS(de_objects, rds_file)
cat(sprintf("  -> Saved master RDS object: %s (%.2f MB)\n", rds_file, file.info(rds_file)$size / 1e6))

cat("\n==============================================================================\n")
cat("MODULE 2, STEP 2 COMPLETED SUCCESSFULLY!\n")
cat("==============================================================================\n")
