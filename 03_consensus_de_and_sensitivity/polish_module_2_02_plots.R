#!/usr/bin/env Rscript
# ==============================================================================
# Polish Module 2.02 Plots: Volcano Plot Labels & Top 50 Heatmap (Non-Artifact)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(RColorBrewer)
  library(pheatmap)
  library(dplyr)
  library(scales)
})

set.seed(42)

BASE_DIR <- Sys.getenv("OUT_DIR", "./results/module_2_02_consensus_de_and_cohort_sensitivity")
TAB_DIR  <- file.path(BASE_DIR, "tables")
PLT_DIR  <- file.path(BASE_DIR, "plots")
RDS_DIR  <- file.path(BASE_DIR, "rds")

cat("Loading Module 2.02 tables & RDS objects...\n")
df_t2_deseq2 <- read.delim(file.path(TAB_DIR, "module_2_02_de_T2_DESeq2.tsv"), stringsAsFactors = FALSE)
df_master    <- read.delim(file.path(TAB_DIR, "module_2_02_master_consensus_degs_tiered.tsv"), stringsAsFactors = FALSE)
de_obj       <- readRDS(file.path(RDS_DIR, "module_2_02_de_results_objects.rds"))

meta       <- de_obj[[1]]
samples_all <- meta$sample_id

polyA_artifact_pat <- "^(H1-[0-9]|H2AC|H2BC|H3C|H4C|HIST[1-4]|OR[0-9]+[A-Z]|TAS2R)"

# ------------------------------------------------------------------------------
# 1. Polish Volcano Plot (Track 2 DESeq2 with Tiered Consensus Overlay)
# ------------------------------------------------------------------------------
cat("[1/2] Regenerating Volcano Plot (module_2_02_volcano_track2_deseq2_tiered)...\n")

volcano_df <- df_t2_deseq2
volcano_df$Tier <- "Non_Significant"
volcano_df$padj_clean <- ifelse(is.na(volcano_df$padj), 1.0, volcano_df$padj)
volcano_df$neg_log10_padj <- -log10(pmax(volcano_df$padj_clean, 1e-50))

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

# Select labels strictly from Tier1_Gold genes excluding polyA_artifact_pat
is_artifact <- grepl(polyA_artifact_pat, df_master$gene_name)
tier1_clean <- df_master[df_master$Tier == "Tier1_Gold" & !is_artifact, ]

user_highlight <- Sys.getenv("HIGHLIGHT_GENES", "")
HIGHLIGHT_GENES <- if (nzchar(user_highlight)) strsplit(user_highlight, ",")[[1]] else character(0)

if (length(HIGHLIGHT_GENES) > 0) {
  canonical_hits <- tier1_clean[tier1_clean$gene_name %in% HIGHLIGHT_GENES, ]
  cat(sprintf("  -> Highlighted marker genes in Tier 1 Gold: %d genes (%s)\n",
              nrow(canonical_hits), paste(canonical_hits$gene_name, collapse = ", ")))
} else {
  canonical_hits <- tier1_clean[0, ]
}

# Fill up to Top 12 UP and Top 12 DOWN Tier1_Gold non-artifact genes sorted by abs(log2FoldChange) with padj < 1e-4
tier1_clean_up   <- tier1_clean[tier1_clean$direction == "UP" & tier1_clean$max_FDR < 1e-4, ]
tier1_clean_up   <- tier1_clean_up[order(-abs(tier1_clean_up$mean_log2FC)), ]
top12_up_ids     <- head(setdiff(tier1_clean_up$gene_id, canonical_hits$gene_id), 12)

tier1_clean_down <- tier1_clean[tier1_clean$direction == "DOWN" & tier1_clean$max_FDR < 1e-4, ]
tier1_clean_down <- tier1_clean_down[order(-abs(tier1_clean_down$mean_log2FC)), ]
top12_down_ids   <- head(setdiff(tier1_clean_down$gene_id, canonical_hits$gene_id), 12)

genes_to_label_ids <- unique(c(canonical_hits$gene_id, top12_up_ids, top12_down_ids))
label_df <- volcano_df[genes_to_label_ids, ]
cat(sprintf("  -> Total labeled genes on Volcano plot: %d\n", nrow(label_df)))

p_volcano <- ggplot(volcano_df, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(color = Status), alpha = 0.65, size = 1.3) +
  scale_color_manual(values = status_colors) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_vline(xintercept = c(-1.0, 1.0), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_text_repel(data = label_df, aes(label = gene_name),
                  size = 3.0, fontface = "bold", max.overlaps = 30,
                  box.padding = 0.4, point.padding = 0.2, segment.color = "grey30") +
  scale_x_continuous(limits = c(-10, 12), breaks = seq(-10, 12, by = 2)) +
  labs(
    title = "Volcano Plot: Track 2 Kallisto DESeq2 (Tiered Consensus Overlay)",
    subtitle = sprintf("Highlighted: %s Tier 1 Gold DEGs (padj < 0.05, |log2FC| >= 1.0, consensus validated); labels exclude artifacts", scales::comma(sum(df_master$Tier == "Tier1_Gold"))),
    x = expression(Log[2]~Fold~Change~(Tumor~vs~Healthy~Control)),
    y = expression(-Log[10]~(Adjusted~P-value))
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9.8, color = "grey30"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

ggsave(file.path(PLT_DIR, "module_2_02_volcano_track2_deseq2_tiered.pdf"), p_volcano, width = 10.5, height = 7.2)
ggsave(file.path(PLT_DIR, "module_2_02_volcano_track2_deseq2_tiered.png"), p_volcano, width = 10.5, height = 7.2, dpi = 300)
cat("  -> Overwrote plots/module_2_02_volcano_track2_deseq2_tiered.{pdf,png}\n")


# ------------------------------------------------------------------------------
# 2. Polish Top 50 Tier 1 Heatmap (Excluding Poly(A) Artifacts & Spacing)
# ------------------------------------------------------------------------------
cat("[2/2] Regenerating Top 50 Tier 1 Heatmap (Excluding Poly(A) Artifacts)...\n")

# Extract VST and SV-correction on Track 2 (Kallisto)
dds_t2_22 <- de_obj$primary_22$dds_t2_22
vst_t2 <- vst(dds_t2_22, blind = FALSE)
vst_mat <- assay(vst_t2)

sv_t2_22_file <- Sys.getenv("SV_FILE", file.path(Sys.getenv("OUT_DIR", "./results"), "module_2_01_dual_track_qc_and_sva/tables/module_2_01_svaseq_track2_full_cohort.tsv"))
sv_t2_22 <- read.delim(sv_t2_22_file, stringsAsFactors = FALSE)
rownames(sv_t2_22) <- sv_t2_22$sample_id

sv_covar <- as.matrix(sv_t2_22[samples_all, c("SV1", "SV2", "SV3")])
coldata_t2 <- colData(dds_t2_22)
vst_sv_corrected <- limma::removeBatchEffect(vst_mat, covariates = sv_covar,
                                             design = model.matrix(~ condition, data = coldata_t2))

# Select Top 25 UP and Top 25 DOWN Tier 1 Gold genes excluding polyA_artifact_pat
tier1_non_artifact <- df_master[df_master$Tier == "Tier1_Gold" & !is_artifact, ]
top25_clean_up   <- head(tier1_non_artifact$gene_id[tier1_non_artifact$direction == "UP"], 25)
top25_clean_down <- head(tier1_non_artifact$gene_id[tier1_non_artifact$direction == "DOWN"], 25)
top50_clean_genes <- c(top25_clean_up, top25_clean_down)

cat(sprintf("  -> Top 25 UP non-artifact genes: %s\n",
            paste(head(df_master$gene_name[match(top25_clean_up, df_master$gene_id)], 5), collapse = ", ")))
cat(sprintf("  -> Top 25 DOWN non-artifact genes: %s\n",
            paste(head(df_master$gene_name[match(top25_clean_down, df_master$gene_id)], 5), collapse = ", ")))

heatmap_mat <- vst_sv_corrected[top50_clean_genes, samples_all]
# Z-score row-wise
heatmap_z <- t(scale(t(heatmap_mat)))
rownames(heatmap_z) <- df_master$gene_name[match(top50_clean_genes, df_master$gene_id)]

# Column annotations
col_ann <- data.frame(
  Condition = as.character(coldata_t2[samples_all, "condition"]),
  Cohort    = as.character(coldata_t2[samples_all, "cohort"])
)
rownames(col_ann) <- samples_all

ann_colors <- list(
  Condition = c("Healthy_Control" = "#2166AC", "Tumor" = "#B2182B"),
  Cohort    = setNames(colorRampPalette(RColorBrewer::brewer.pal(max(3, min(8, length(unique(meta$cohort)))), "Dark2"))(length(unique(meta$cohort))), unique(meta$cohort))
)

heat_colors <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)

title_text <- "Top 50 Tier 1 Gold Consensus DEGs (SV-Corrected VST, excl. non-poly(A) histones & OR/TAS2R)"

# Width 11.5, height 12.0 provides ample legend clearance on the right side
pdf(file.path(PLT_DIR, "module_2_02_top50_tier1_heatmap_sv_corrected.pdf"), width = 11.5, height = 12)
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
  main              = title_text
)
dev.off()

png(file.path(PLT_DIR, "module_2_02_top50_tier1_heatmap_sv_corrected.png"), width = 3450, height = 3600, res = 300)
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
  main              = title_text
)
dev.off()
cat("  -> Overwrote plots/module_2_02_top50_tier1_heatmap_sv_corrected.{pdf,png}\n")

cat("Module 2.02 Plot Polishing Complete!\n")
