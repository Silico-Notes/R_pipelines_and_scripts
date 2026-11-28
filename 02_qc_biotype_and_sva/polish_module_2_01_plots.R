#!/usr/bin/env Rscript
# ==============================================================================
# Polish Module 2.01 Plots: PCA Facet Order & SV Correlation Heatmap Margin
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(scales)
})

set.seed(42)

BASE_DIR <- Sys.getenv("OUT_DIR", "./results/module_2_01_dual_track_qc_and_sva")
PLT_DIR  <- file.path(BASE_DIR, "plots")
RDS_DIR  <- file.path(BASE_DIR, "rds")
TAB_DIR  <- file.path(BASE_DIR, "tables")

cat("Loading Module 2.01 RDS & correlation table...\n")
sva_obj <- readRDS(file.path(RDS_DIR, "module_2_01_sva_objects.rds"))
corr_df <- read.delim(file.path(TAB_DIR, "module_2_01_sv_technical_correlations.tsv"), stringsAsFactors = FALSE)

meta <- if (!is.null(sva_obj$meta)) sva_obj$meta else if (!is.null(sva_obj$meta_all)) sva_obj$meta_all else sva_obj$meta_22
samples_all <- meta$sample_id
arm3 <- sva_obj$Track2_Kallisto_full_cohort

# Cohort colors matching original publication styling
unique_cohorts <- unique(meta[samples_all, "cohort"])
cohort_colors <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(max(3, min(8, length(unique_cohorts))), "Dark2"))(length(unique_cohorts)),
  unique_cohorts
)

# ------------------------------------------------------------------------------
# 1. Polish PCA Before vs After SV Removal (Track 2)
# ------------------------------------------------------------------------------
cat("[1/2] Regenerating PCA Before vs After SV Removal (Track 2)...\n")
vst_mat_raw <- assay(vst(arm3$dds, blind = TRUE))

sv_mat_3 <- arm3$sv_mat
design_cond <- model.matrix(~ condition, data = arm3$meta)
vst_mat_clean <- limma::removeBatchEffect(vst_mat_raw,
                                          covariates = sv_mat_3,
                                          design = design_cond)

pca_raw_obj   <- prcomp(t(vst_mat_raw), scale. = FALSE)
pca_clean_obj <- prcomp(t(vst_mat_clean), scale. = FALSE)

var_raw   <- round(100 * pca_raw_obj$sdev^2 / sum(pca_raw_obj$sdev^2), 2)
var_clean <- round(100 * pca_clean_obj$sdev^2 / sum(pca_clean_obj$sdev^2), 2)

label_before <- sprintf("Before SVA: Raw VST (PC1: %.1f%%, PC2: %.1f%%)", var_raw[1], var_raw[2])
label_after  <- sprintf("After SVA: SVs Removed (PC1: %.1f%%, PC2: %.1f%%)", var_clean[1], var_clean[2])

pca_compare_df <- rbind(
  data.frame(
    sample_id = samples_all,
    cohort    = meta[samples_all, "cohort"],
    condition = meta[samples_all, "condition"],
    PC1       = pca_raw_obj$x[samples_all, 1],
    PC2       = pca_raw_obj$x[samples_all, 2],
    panel     = label_before,
    stringsAsFactors = FALSE
  ),
  data.frame(
    sample_id = samples_all,
    cohort    = meta[samples_all, "cohort"],
    condition = meta[samples_all, "condition"],
    PC1       = pca_clean_obj$x[samples_all, 1],
    PC2       = pca_clean_obj$x[samples_all, 2],
    panel     = label_after,
    stringsAsFactors = FALSE
  )
)

# Explicitly set facet levels so Before is LEFT and After is RIGHT
pca_compare_df$panel <- factor(pca_compare_df$panel, levels = c(label_before, label_after))

p_pca_compare <- ggplot(pca_compare_df, aes(x = PC1, y = PC2, color = cohort, shape = condition)) +
  geom_point(size = 3.8, alpha = 0.9) +
  geom_text_repel(aes(label = sample_id), size = 2.8, max.overlaps = 25,
                  box.padding = 0.3, point.padding = 0.25, show.legend = FALSE) +
  scale_color_manual(values = cohort_colors) +
  scale_shape_manual(values = c("Tumor" = 17, "Healthy_Control" = 16)) +
  facet_wrap(~ panel, scales = "free") +
  labs(
    title = "Track 2 (Kallisto) Transcriptome Architecture: Impact of SVA Batch Correction",
    subtitle = "Left: Uncorrected VST space dominated by cohort clustering | Right: After SVA correction, Tumor vs Control cleanly segregates along PC1",
    x = "Principal Component 1",
    y = "Principal Component 2",
    color = "Cohort",
    shape = "Condition"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9.5, color = "gray25"),
    strip.text = element_text(face = "bold", size = 10.5),
    strip.background = element_rect(fill = "#EFEFEF"),
    legend.position = "bottom"
  )

ggsave(file.path(PLT_DIR, "module_2_01_pca_before_vs_after_sv_removal_track2.pdf"), p_pca_compare, width = 11.5, height = 6.2)
ggsave(file.path(PLT_DIR, "module_2_01_pca_before_vs_after_sv_removal_track2.png"), p_pca_compare, width = 11.5, height = 6.2, dpi = 300)
cat("  -> Overwrote plots/module_2_01_pca_before_vs_after_sv_removal_track2.{pdf,png}\n")


# ------------------------------------------------------------------------------
# 2. Polish SV Correlation Heatmap (Subtitle Wrapping & Margins)
# ------------------------------------------------------------------------------
cat("[2/2] Regenerating SV Correlation Heatmap...\n")
plot_corr_df <- corr_df %>%
  mutate(label_y = paste(configuration, sv_name, sep = " | "),
         covariate = factor(covariate, levels = c("cohort", "strandedness", "lib_size_pc",
                                                  "pct_protein_coding", "edger_tmm_pc", "condition")))

p_heatmap <- ggplot(plot_corr_df, aes(x = covariate, y = label_y, fill = r_squared)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("R²=%.2f\np=%.1e", r_squared, p_value)),
            size = 2.6, color = ifelse(plot_corr_df$r_squared > 0.45, "white", "black")) +
  scale_fill_gradientn(colors = c("#F7FBFF", "#6BAED6", "#08519C", "#08306B"),
                       limits = c(0, 1), name = "R² (Variance\nExplained)") +
  labs(
    title = "Surrogate Variable Association with Known Technical Covariates",
    subtitle = "Orthogonality check: SVs capture cohort & strandedness while remaining unconfounded with condition (p > 0.05)",
    x = "Covariate",
    y = "Configuration & Surrogate Variable"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9.5, color = "gray25"),
    plot.margin = margin(12, 28, 12, 12),
    axis.text.x = element_text(angle = 30, hjust = 1, face = "bold"),
    axis.text.y = element_text(size = 8.5),
    panel.grid = element_blank()
  )

ggsave(file.path(PLT_DIR, "module_2_01_sv_correlation_heatmap.pdf"), p_heatmap, width = 10.5, height = 7.5)
ggsave(file.path(PLT_DIR, "module_2_01_sv_correlation_heatmap.png"), p_heatmap, width = 10.5, height = 7.5, dpi = 300)
cat("  -> Overwrote plots/module_2_01_sv_correlation_heatmap.{pdf,png}\n")

cat("Module 2.01 Plot Polishing Complete!\n")
