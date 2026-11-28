suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(pheatmap)
  library(ggplot2)
  library(ggrepel)
  library(RColorBrewer)
  library(dplyr)
  library(tidyr)
  library(matrixStats)
})

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", "./data")
OUT_DIR     <- Sys.getenv("OUT_DIR", "./results")
SAMPLESHEET <- Sys.getenv("SAMPLESHEET", file.path(PROJECT_DIR, "samplesheet.csv"))

count_file <- file.path(OUT_DIR, "stringtie_quant/matrices/gene_count_matrix.csv")
meta_file  <- SAMPLESHEET
bio_file   <- file.path(OUT_DIR, "pre_de_audit/tables/gencode_v46_gene_biotypes.tsv")
bio_cnt_f  <- file.path(OUT_DIR, "pre_de_audit/tables/biotype_raw_counts_summary.tsv")
bio_tpm_f  <- file.path(OUT_DIR, "pre_de_audit/tables/biotype_tpm_ge1_summary.tsv")
out_plots  <- file.path(OUT_DIR, "pre_de_audit/plots")
out_tables <- file.path(OUT_DIR, "pre_de_audit/tables")

dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

meta <- read.csv(meta_file, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id

raw_df <- read.csv(count_file, check.names = FALSE, stringsAsFactors = FALSE)
clean_ids <- sub("\\|.*$", "", raw_df$gene_id)
mat <- as.matrix(raw_df[, meta$sample_id])
mode(mat) <- "integer"
rownames(mat) <- clean_ids
if (any(duplicated(rownames(mat)))) {
  mat <- rowsum(mat, group = rownames(mat))
}

biotypes <- read.delim(bio_file, stringsAsFactors = FALSE)
pc_ids   <- biotypes$gene_id[biotypes$biotype_group == "protein_coding"]

# Filter expressed genes (count >= 10 in >= 3 samples)
keep_all <- rowSums(mat >= 10) >= 3
mat_filt <- mat[keep_all, ]

keep_pc  <- keep_all & (rownames(mat) %in% pc_ids)
mat_pc   <- mat[keep_pc, ]

# --- 1. DESeq2 VST (All expressed genes) ---
dds <- DESeqDataSetFromMatrix(countData = mat_filt, colData = meta, design = ~ 1)
dds <- estimateSizeFactors(dds)
vsd <- vst(dds, blind = TRUE)
vst_mat <- assay(vsd)

# --- 2. DESeq2 VST (Protein-coding only) ---
dds_pc <- DESeqDataSetFromMatrix(countData = mat_pc, colData = meta, design = ~ 1)
dds_pc <- estimateSizeFactors(dds_pc)
vsd_pc <- vst(dds_pc, blind = TRUE)
vst_pc_mat <- assay(vsd_pc)

# --- 3. edgeR TMM log-CPM ---
dge <- DGEList(counts = mat_filt, samples = meta)
dge <- calcNormFactors(dge, method = "TMM")
logcpm_mat <- cpm(dge, log = TRUE, prior.count = 1)

# Export sample-level normalization & QC metrics
qc_df <- data.frame(
  sample_id        = meta$sample_id,
  cohort           = meta$cohort,
  condition        = meta$condition,
  strandedness     = meta$strandedness,
  lib_size_raw     = colSums(mat),
  zero_gene_pct    = round(100 * colMeans(mat == 0), 2),
  deseq2_size_fac  = round(sizeFactors(dds), 4),
  edger_tmm_norm   = round(dge$samples$norm.factors, 4)
)
write.table(qc_df, file.path(out_tables, "sample_normalization_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Helper: PCA plot on top 1000 variable genes
plot_pca_custom <- function(expr_mat, title_txt, file_prefix, top_n = 1000) {
  rv <- rowVars(expr_mat)
  sel <- order(rv, decreasing = TRUE)[seq_len(min(top_n, length(rv)))]
  pca <- prcomp(t(expr_mat[sel, ]), center = TRUE, scale. = FALSE)
  pct <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
  df  <- data.frame(
    sample_id    = rownames(pca$x),
    PC1          = pca$x[, 1],
    PC2          = pca$x[, 2],
    PC3          = pca$x[, 3],
    cohort       = meta[rownames(pca$x), "cohort"],
    condition    = meta[rownames(pca$x), "condition"],
    strandedness = meta[rownames(pca$x), "strandedness"]
  )
  write.table(df, file.path(out_tables, paste0(file_prefix, "_coords.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  p <- ggplot(df, aes(x = PC1, y = PC2, color = cohort, shape = condition)) +
    geom_point(size = 4, alpha = 0.9) +
    geom_text_repel(aes(label = sample_id), size = 3, max.overlaps = 30, show.legend = FALSE) +
    labs(
      title = title_txt,
      subtitle = sprintf("Top %d variable genes | n = %d samples", length(sel), nrow(meta)),
      x = paste0("PC1 (", pct[1], "% variance)"),
      y = paste0("PC2 (", pct[2], "% variance)")
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "right")

  ggsave(file.path(out_plots, paste0(file_prefix, ".png")), p, width = 9, height = 6.5, dpi = 300)
  ggsave(file.path(out_plots, paste0(file_prefix, ".pdf")), p, width = 9, height = 6.5)
  invisible(list(df = df, pct = pct))
}

res_vst    <- plot_pca_custom(vst_mat,    "PCA — DESeq2 VST (All Expressed Genes)",    "01_pca_vst_all_genes")
res_vst_pc <- plot_pca_custom(vst_pc_mat, "PCA — DESeq2 VST (Protein-Coding Only)",    "02_pca_vst_protein_coding")
res_logcpm <- plot_pca_custom(logcpm_mat, "PCA — edgeR TMM log2-CPM (All Expressed)",  "03_pca_edger_logcpm")

# --- 4. Sample-to-Sample Correlation Heatmaps (Pearson & Spearman on VST) ---
ann_col <- meta[, c("cohort", "condition", "strandedness")]
cor_pearson  <- cor(vst_mat, method = "pearson")
cor_spearman <- cor(vst_mat, method = "spearman")

write.table(round(cor_pearson, 4),  file.path(out_tables, "sample_cor_pearson_vst.tsv"),  sep = "\t", quote = FALSE, col.names = NA)
write.table(round(cor_spearman, 4), file.path(out_tables, "sample_cor_spearman_vst.tsv"), sep = "\t", quote = FALSE, col.names = NA)

save_heatmap <- function(cmat, title_txt, fname) {
  png(file.path(out_plots, paste0(fname, ".png")), width = 2600, height = 2200, res = 300)
  pheatmap(cmat, annotation_col = ann_col, annotation_row = ann_col,
           main = title_txt, display_numbers = TRUE, number_format = "%.2f", fontsize_number = 6.5,
           color = colorRampPalette(rev(brewer.pal(9, "RdYlBu")))(100))
  dev.off()

  pdf(file.path(out_plots, paste0(fname, ".pdf")), width = 10, height = 8.5)
  pheatmap(cmat, annotation_col = ann_col, annotation_row = ann_col,
           main = title_txt, display_numbers = TRUE, number_format = "%.2f", fontsize_number = 6.5,
           color = colorRampPalette(rev(brewer.pal(9, "RdYlBu")))(100))
  dev.off()
}

save_heatmap(cor_pearson,  "Sample-to-Sample Pearson Correlation (DESeq2 VST)",  "04_heatmap_pearson_vst")
save_heatmap(cor_spearman, "Sample-to-Sample Spearman Correlation (DESeq2 VST)", "05_heatmap_spearman_vst")

# --- 5. Biotype Breakdown Plots ---
bc <- read.delim(bio_cnt_f, stringsAsFactors = FALSE)
bc_long <- bc %>%
  pivot_longer(cols = starts_with("pct_"), names_to = "biotype", values_to = "pct_counts") %>%
  mutate(biotype = sub("^pct_", "", biotype),
         sample_id = factor(sample_id, levels = meta$sample_id))

p_bc <- ggplot(bc_long, aes(x = sample_id, y = pct_counts, fill = biotype)) +
  geom_col() +
  facet_grid(~ cohort, scales = "free_x", space = "free_x") +
  labs(title = "Raw Read Count Allocation by Gene Biotype (GENCODE v46)",
       x = NULL, y = "% of Total Gene Counts", fill = "Biotype") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1))

ggsave(file.path(out_plots, "06_biotype_pct_raw_counts.png"), p_bc, width = 11, height = 5.5, dpi = 300)
ggsave(file.path(out_plots, "06_biotype_pct_raw_counts.pdf"), p_bc, width = 11, height = 5.5)

bt <- read.delim(bio_tpm_f, stringsAsFactors = FALSE)
bt_long <- bt %>%
  pivot_longer(cols = c("protein_coding", "lncRNA", "pseudogene", "small_ncRNA", "IG_TR_gene", "other"),
               names_to = "biotype", values_to = "n_genes") %>%
  mutate(sample_id = factor(sample_id, levels = meta$sample_id))

p_bt <- ggplot(bt_long, aes(x = sample_id, y = n_genes, fill = biotype)) +
  geom_col() +
  facet_grid(~ cohort, scales = "free_x", space = "free_x") +
  labs(title = "Expressed Genes (TPM >= 1) by Gene Biotype (GENCODE v46)",
       x = NULL, y = "Number of Genes (TPM >= 1)", fill = "Biotype") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1))

ggsave(file.path(out_plots, "07_biotype_expressed_tpm_ge1.png"), p_bt, width = 11, height = 5.5, dpi = 300)
ggsave(file.path(out_plots, "07_biotype_expressed_tpm_ge1.pdf"), p_bt, width = 11, height = 5.5)

cat(sprintf("PRE_DE_AUDIT_R_PASS: Filtered=%d all genes, %d protein-coding genes | VST PC1=%.1f%% PC2=%.1f%% | PC-only PC1=%.1f%% PC2=%.1f%%\n",
            nrow(mat_filt), nrow(mat_pc), res_vst$pct[1], res_vst$pct[2], res_vst_pc$pct[1], res_vst_pc$pct[2]))
