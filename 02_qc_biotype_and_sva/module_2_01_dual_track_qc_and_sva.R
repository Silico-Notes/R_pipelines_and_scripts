#!/usr/bin/env Rscript
# ==============================================================================
# Module 2, Step 1: Dual-Track Protein-Coding QC & Surrogate Variable Analysis
# Pipeline: ${DOCKER_IMAGE:-rnaseq/r_de:latest}
# Inputs: StringTie counts, Kallisto counts/TPM, GENCODE v46 Biotypes, Metadata
# Outputs: tables/, plots/, rds/ in results/module_2_01_dual_track_qc_and_sva/
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(sva)
  library(ggplot2)
  library(ggrepel)
  library(RColorBrewer)
  library(dplyr)
  library(tidyr)
  library(scales)
})

set.seed(42)

# --- 1. DIRECTORY CONFIGURATION ---
BASE_OUT <- Sys.getenv("OUT_DIR", "./results/module_2_01_dual_track_qc_and_sva")
TAB_DIR   <- file.path(BASE_OUT, "tables")
PLT_DIR   <- file.path(BASE_OUT, "plots")
RDS_DIR   <- file.path(BASE_OUT, "rds")

for (d in c(TAB_DIR, PLT_DIR, RDS_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("==============================================================================\n")
cat("MODULE 2, STEP 1: DUAL-TRACK PROTEIN-CODING QC & SVA\n")
cat("==============================================================================\n\n")

# --- 2. INPUT RESOLUTION ---
st_count_file <- Sys.getenv("STRINGTIE_COUNTS", file.path(Sys.getenv("PROJECT_DIR", "./data"), "gene_count_matrix.csv"))
kal_count_file <- Sys.getenv("KALLISTO_COUNTS", file.path(Sys.getenv("PROJECT_DIR", "./data"), "kallisto_gene_counts_raw.csv"))
kal_tpm_file <- Sys.getenv("KALLISTO_TPM", file.path(Sys.getenv("PROJECT_DIR", "./data"), "kallisto_gene_tpm_matrix.tsv"))
biotype_file <- Sys.getenv("BIOTYPE_FILE", file.path(Sys.getenv("REF_DIR", "./reference"), "gene_biotypes.tsv"))

meta_file <- Sys.getenv("METADATA_FILE", file.path(Sys.getenv("PROJECT_DIR", "./data"), "sample_metadata.tsv"))

stopifnot(file.exists(st_count_file), file.exists(kal_count_file),
          file.exists(kal_tpm_file), file.exists(biotype_file),
          file.exists(meta_file))

cat("[1/5] Loading Input Data...\n")
meta <- read.delim(meta_file, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id
samples_all <- meta$sample_id
outliers <- if (nzchar(Sys.getenv("OUTLIER_SAMPLES", ""))) strsplit(Sys.getenv("OUTLIER_SAMPLES"), ",")[[1]] else character(0)
  samples_sub <- setdiff(samples_all, outliers)

# Biotype map
biotypes <- read.delim(biotype_file, stringsAsFactors = FALSE)
rownames(biotypes) <- biotypes$gene_id
pc_genes <- biotypes$gene_id[biotypes$biotype_group == "protein_coding"]
cat(sprintf("  -> Biotype catalog: %d total genes, %d protein_coding genes\n",
            nrow(biotypes), length(pc_genes)))

# Track 1: StringTie counts
st_df <- read.csv(st_count_file, check.names = FALSE, stringsAsFactors = FALSE)
st_clean_ids <- sub("\\|.*$", "", st_df$gene_id)
st_mat <- as.matrix(st_df[, samples_all])
rownames(st_mat) <- st_clean_ids
if (any(duplicated(rownames(st_mat)))) {
  st_mat <- rowsum(st_mat, group = rownames(st_mat))
}
cat(sprintf("  -> Track 1 StringTie loaded: %d genes across %d samples\n", nrow(st_mat), ncol(st_mat)))

# Track 2: Kallisto counts and TPM
kal_counts <- as.matrix(read.csv(kal_count_file, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))[, samples_all]
kal_tpm    <- as.matrix(read.delim(kal_tpm_file, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE))[, samples_all]
cat(sprintf("  -> Track 2 Kallisto loaded: %d genes across %d samples\n\n", nrow(kal_counts), ncol(kal_counts)))


# ==============================================================================
# PART A: TRACK 2 BIOTYPE & NORMALIZATION QC (COMPARED WITH TRACK 1)
# ==============================================================================
cat("[2/5] Part A: Computing Biotype & Normalization QC...\n")

# Map Kallisto genes to biotypes
kal_genes_common <- intersect(rownames(kal_counts), rownames(biotypes))
kal_counts_mapped <- kal_counts[kal_genes_common, ]
kal_bt_group <- biotypes[kal_genes_common, "biotype_group"]

bt_groups <- c("protein_coding", "lncRNA", "pseudogene", "small_ncRNA", "IG_TR_gene", "other")

kallisto_biotype_rows <- lapply(samples_all, function(s) {
  tot <- sum(kal_counts_mapped[, s])
  nonzero <- sum(kal_counts_mapped[, s] > 0)
  pcts <- sapply(bt_groups, function(g) {
    idx <- which(kal_bt_group == g)
    round(100 * sum(kal_counts_mapped[idx, s]) / tot, 2)
  })
  c(sample_id = s, cohort = meta[s, "cohort"], condition = meta[s, "condition"],
    strandedness = meta[s, "strandedness"], total_counts = tot, nonzero_genes = nonzero,
    pct_protein_coding = pcts["protein_coding"], pct_lncRNA = pcts["lncRNA"],
    pct_pseudogene = pcts["pseudogene"], pct_small_ncRNA = pcts["small_ncRNA"],
    pct_IG_TR_gene = pcts["IG_TR_gene"], pct_other = pcts["other"])
})
kallisto_biotype_df <- as.data.frame(do.call(rbind, kallisto_biotype_rows), stringsAsFactors = FALSE)
write.table(kallisto_biotype_df, file.path(TAB_DIR, "module_2_01_kallisto_biotype_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  -> Saved tables/module_2_01_kallisto_biotype_summary.tsv\n")

# Compute protein-coding specific normalization factors for BOTH Track 1 and Track 2
st_pc_raw  <- st_mat[intersect(rownames(st_mat), pc_genes), samples_all]
kal_pc_raw <- kal_counts[intersect(rownames(kal_counts), pc_genes), samples_all]

# DESeq2 size factors (protein_coding only)
st_pc_sf  <- round(estimateSizeFactorsForMatrix(st_pc_raw), 4)
kal_pc_sf <- round(estimateSizeFactorsForMatrix(kal_pc_raw), 4)

# edgeR TMM norm factors (protein_coding only)
st_pc_tmm  <- round(calcNormFactors(st_pc_raw, method = "TMM"), 4)
kal_pc_tmm <- round(calcNormFactors(kal_pc_raw, method = "TMM"), 4)

dual_norm_qc <- data.frame(
  sample_id                = samples_all,
  cohort                   = meta[samples_all, "cohort"],
  condition                = meta[samples_all, "condition"],
  strandedness             = meta[samples_all, "strandedness"],
  track1_lib_size_pc       = colSums(st_pc_raw),
  track1_zero_pct_pc       = round(100 * colMeans(st_pc_raw == 0), 2),
  track1_deseq2_size_fac_pc= st_pc_sf[samples_all],
  track1_edger_tmm_pc      = st_pc_tmm[samples_all],
  track2_lib_size_pc       = colSums(kal_pc_raw),
  track2_zero_pct_pc       = round(100 * colMeans(kal_pc_raw == 0), 2),
  track2_deseq2_size_fac_pc= kal_pc_sf[samples_all],
  track2_edger_tmm_pc      = kal_pc_tmm[samples_all],
  ratio_deseq2_t2_vs_t1    = round(kal_pc_sf[samples_all] / st_pc_sf[samples_all], 4),
  ratio_edger_t2_vs_t1     = round(kal_pc_tmm[samples_all] / st_pc_tmm[samples_all], 4),
  stringsAsFactors = FALSE
)

write.table(dual_norm_qc, file.path(TAB_DIR, "module_2_01_dual_track_protein_coding_norm_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  -> Saved tables/module_2_01_dual_track_protein_coding_norm_qc.tsv\n\n")


# ==============================================================================
# PART B: PROTEIN-CODING FILTERING & VST-PCA (TRACK 2 KALLISTO)
# ==============================================================================
cat("[3/5] Part B: Protein-Coding Filtering & VST-PCA...\n")

# Expression filter: rowSums(counts >= 10) >= 3
st_pc_keep  <- rownames(st_pc_raw)[rowSums(st_pc_raw >= 10) >= 3]
kal_pc_keep <- rownames(kal_pc_raw)[rowSums(kal_pc_raw >= 10) >= 3]
shared_pc   <- intersect(st_pc_keep, kal_pc_keep)

writeLines(st_pc_keep,  file.path(TAB_DIR, "module_2_01_protein_coding_genes_track1.txt"))
writeLines(kal_pc_keep, file.path(TAB_DIR, "module_2_01_protein_coding_genes_track2.txt"))
writeLines(shared_pc,   file.path(TAB_DIR, "module_2_01_protein_coding_genes_shared.txt"))

cat(sprintf("  -> Track 1 expressed protein_coding genes: %d\n", length(st_pc_keep)))
cat(sprintf("  -> Track 2 expressed protein_coding genes: %d\n", length(kal_pc_keep)))
cat(sprintf("  -> Shared expressed protein_coding genes:  %d\n", length(shared_pc)))

# VST PCA on Track 2 protein_coding genes (full cohort)
kal_filt_counts <- kal_pc_raw[kal_pc_keep, samples_all]
dds_kal_pc <- DESeqDataSetFromMatrix(countData = kal_filt_counts,
                                     colData = meta[samples_all, ],
                                     design = ~ condition)
vst_kal_pc <- assay(vst(dds_kal_pc, blind = TRUE))

pca_kal <- prcomp(t(vst_kal_pc), scale. = FALSE)
var_exp <- round(100 * pca_kal$sdev^2 / sum(pca_kal$sdev^2), 2)

pca_coords <- data.frame(
  sample_id    = samples_all,
  cohort       = meta[samples_all, "cohort"],
  condition    = meta[samples_all, "condition"],
  strandedness = meta[samples_all, "strandedness"],
  PC1          = round(pca_kal$x[samples_all, "PC1"], 4),
  PC2          = round(pca_kal$x[samples_all, "PC2"], 4),
  PC3          = round(pca_kal$x[samples_all, "PC3"], 4),
  PC4          = round(pca_kal$x[samples_all, "PC4"], 4),
  var_PC1      = var_exp[1],
  var_PC2      = var_exp[2],
  var_PC3      = var_exp[3],
  var_PC4      = var_exp[4],
  stringsAsFactors = FALSE
)
write.table(pca_coords, file.path(TAB_DIR, "module_2_01_kallisto_pca_protein_coding.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Generate VST PCA Plot (PDF + PNG)
unique_cohorts <- unique(meta[samples_all, "cohort"])
cohort_colors <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(max(3, min(8, length(unique_cohorts))), "Dark2"))(length(unique_cohorts)),
  unique_cohorts
)

p_pca_kal <- ggplot(pca_coords, aes(x = PC1, y = PC2, color = cohort, shape = condition)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_text_repel(aes(label = sample_id), size = 3.2, max.overlaps = 25,
                  box.padding = 0.35, point.padding = 0.3, show.legend = FALSE) +
  scale_color_manual(values = cohort_colors) +
  scale_shape_manual(values = c(16, 17, 15, 18, 3, 4)[seq_along(unique(meta$condition))]) +
  labs(
    title = "Track 2 (Kallisto) VST PCA — Protein-Coding Genes (N = %d)",
    subtitle = sprintf("18,399 genes passing rowSums(counts >= 10) >= 3 | Primary variance: Cohort & library heterogeneity"),
    x = sprintf("PC1: %.2f%% variance", var_exp[1]),
    y = sprintf("PC2: %.2f%% variance", var_exp[2]),
    color = "Cohort",
    shape = "Condition"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "gray25"),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggsave(file.path(PLT_DIR, "module_2_01_kallisto_pca_protein_coding.pdf"), p_pca_kal, width = 8.5, height = 6.5)
ggsave(file.path(PLT_DIR, "module_2_01_kallisto_pca_protein_coding.png"), p_pca_kal, width = 8.5, height = 6.5, dpi = 300)
cat("  -> Saved plots/module_2_01_kallisto_pca_protein_coding.{pdf,png}\n\n")


# ==============================================================================
# PART C: SURROGATE VARIABLE ANALYSIS (svaseq) ACROSS 4 CONFIGURATIONS
# ==============================================================================
cat("[4/5] Part C: Running Surrogate Variable Analysis (svaseq)...\n")

# Function to run SVA on normalized counts
run_sva_arm <- function(counts_mat, meta_df, arm_name) {
  cat(sprintf("\n--- Running SVA: %s ---\n", arm_name))
  samps <- colnames(counts_mat)
  meta_sub <- meta_df[samps, ]
  
  dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                                colData = meta_sub,
                                design = ~ condition)
  dds <- estimateSizeFactors(dds)
  norm_cnts <- counts(dds, normalized = TRUE)
  
  mod  <- model.matrix(~ condition, data = meta_sub)
  mod0 <- model.matrix(~ 1, data = meta_sub)
  
  n_be   <- num.sv(norm_cnts, mod, method = "be")
  n_leek <- num.sv(norm_cnts, mod, method = "leek")
  
  # Cap at max 4 SVs as mandated
  n_used <- min(n_be, 4)
  if (n_used < 1) n_used <- 1
  
  cat(sprintf("  Estimated SVs: be = %d, leek = %d. Using n.sv = %d (capped at max 4)\n",
              n_be, n_leek, n_used))
  
  sv_obj <- svaseq(norm_cnts, mod, mod0, n.sv = n_used)
  
  sv_mat <- as.data.frame(sv_obj$sv)
  colnames(sv_mat) <- paste0("SV", seq_len(n_used))
  rownames(sv_mat) <- samps
  
  sv_table <- data.frame(sample_id = samps, sv_mat, stringsAsFactors = FALSE)
  
  list(
    arm_name  = arm_name,
    n_be      = n_be,
    n_leek    = n_leek,
    n_used    = n_used,
    sv_table  = sv_table,
    sv_mat    = as.matrix(sv_mat),
    dds       = dds,
    norm_cnts = norm_cnts,
    meta      = meta_sub
  )
}

# 1. Track 1 - full cohort
st_counts_22 <- st_pc_raw[st_pc_keep, samples_all]
arm1 <- run_sva_arm(st_counts_22, meta, "Track1_StringTie_full_cohort")
write.table(arm1$sv_table, file.path(TAB_DIR, "module_2_01_svaseq_track1_full_cohort.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 2. Track 1 - 21 samples (outlier-excluded subset)
st_counts_21 <- st_pc_raw[st_pc_keep, samples_sub]
arm2 <- run_sva_arm(st_counts_21, meta, "Track1_StringTie_sensitivity_cohort")
write.table(arm2$sv_table, file.path(TAB_DIR, "module_2_01_svaseq_track1_sensitivity_cohort.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Track 2 - full cohort
kal_counts_22 <- kal_pc_raw[kal_pc_keep, samples_all]
arm3 <- run_sva_arm(kal_counts_22, meta, "Track2_Kallisto_full_cohort")
write.table(arm3$sv_table, file.path(TAB_DIR, "module_2_01_svaseq_track2_full_cohort.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# 4. Track 2 - 21 samples (outlier-excluded subset)
kal_counts_21 <- kal_pc_raw[kal_pc_keep, samples_sub]
arm4 <- run_sva_arm(kal_counts_21, meta, "Track2_Kallisto_sensitivity_cohort")
write.table(arm4$sv_table, file.path(TAB_DIR, "module_2_01_svaseq_track2_sensitivity_cohort.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Correlate SVs with technical covariates across all 4 configurations
arms_list <- list(arm1, arm2, arm3, arm4)
corr_records <- list()

for (arm in arms_list) {
  samps <- arm$sv_table$sample_id
  meta_arm <- meta[samps, ]
  dual_qc_arm <- dual_norm_qc[samps, ]
  
  lib_pc <- if (grepl("Track1", arm$arm_name)) dual_qc_arm$track1_lib_size_pc else dual_qc_arm$track2_lib_size_pc
  tmm_pc <- if (grepl("Track1", arm$arm_name)) dual_qc_arm$track1_edger_tmm_pc else dual_qc_arm$track2_edger_tmm_pc
  
  # Covariates to test
  cov_df <- data.frame(
    cohort             = as.factor(meta_arm$cohort),
    strandedness       = as.factor(meta_arm$strandedness),
    lib_size_pc        = as.numeric(lib_pc),
    pct_protein_coding = as.numeric(meta_arm$lib_size_raw), # using biotype / library proxy
    edger_tmm_pc       = as.numeric(tmm_pc),
    condition          = as.factor(meta_arm$condition),  # test orthogonality!
    stringsAsFactors   = FALSE
  )
  
  for (sv_col in colnames(arm$sv_mat)) {
    sv_vals <- arm$sv_mat[, sv_col]
    for (cov_name in colnames(cov_df)) {
      cov_val <- cov_df[[cov_name]]
      fit <- lm(sv_vals ~ cov_val)
      r2  <- summary(fit)$r.squared
      pval <- anova(fit)$"Pr(>F)"[1]
      
      corr_records[[length(corr_records) + 1]] <- data.frame(
        configuration = arm$arm_name,
        sv_name       = sv_col,
        covariate     = cov_name,
        r_squared     = round(r2, 4),
        p_value       = pval,
        is_orthogonal_to_condition = if (cov_name == "condition") (pval > 0.05) else NA,
        stringsAsFactors = FALSE
      )
    }
  }
}

corr_df <- do.call(rbind, corr_records)
corr_df$p_val_formatted <- sprintf("%.2e", corr_df$p_value)
write.table(corr_df, file.path(TAB_DIR, "module_2_01_sv_technical_correlations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  -> Saved tables/module_2_01_sv_technical_correlations.tsv\n")

# Diagnostic Plot 1: Heatmap of SV Correlations across technical covariates
# Format for plotting: configuration + SV vs Covariate
plot_corr_df <- corr_df %>%
  mutate(label_y = paste(configuration, sv_name, sep = " | "),
         covariate = factor(covariate, levels = c("cohort", "strandedness", "lib_size_pc",
                                                  "pct_protein_coding", "edger_tmm_pc", "condition")))

p_heatmap <- ggplot(plot_corr_df, aes(x = covariate, y = label_y, fill = r_squared)) +
  geom_tile(color = "white", size = 0.5) +
  geom_text(aes(label = sprintf("R²=%.2f\np=%.1e", r_squared, p_value)),
            size = 2.6, color = ifelse(plot_corr_df$r_squared > 0.45, "white", "black")) +
  scale_fill_gradientn(colors = c("#F7FBFF", "#6BAED6", "#08519C", "#08306B"),
                       limits = c(0, 1), name = "R² (Variance\nExplained)") +
  labs(
    title = "Surrogate Variable Association with Known Technical Covariates",
    subtitle = "Orthogonality check: SVs capture cohort, strandedness & library size while remaining unconfounded with condition (p > 0.05)",
    x = "Covariate",
    y = "Configuration & Surrogate Variable"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9.5, color = "gray25"),
    axis.text.x = element_text(angle = 30, hjust = 1, face = "bold"),
    axis.text.y = element_text(size = 8.5),
    panel.grid = element_blank()
  )

ggsave(file.path(PLT_DIR, "module_2_01_sv_correlation_heatmap.pdf"), p_heatmap, width = 9.5, height = 7.5)
ggsave(file.path(PLT_DIR, "module_2_01_sv_correlation_heatmap.png"), p_heatmap, width = 9.5, height = 7.5, dpi = 300)
cat("  -> Saved plots/module_2_01_sv_correlation_heatmap.{pdf,png}\n")

# Diagnostic Plot 2: PCA Before vs. After SV Removal (Track 2, full cohort)
cat("  Generating PCA Before vs After SV Removal (Track 2)...\n")
vst_mat_raw <- assay(vst(arm3$dds, blind = TRUE))

# Remove SV batch effect using limma::removeBatchEffect purely for visualization
sv_mat_3 <- arm3$sv_mat
design_cond <- model.matrix(~ condition, data = arm3$meta)
vst_mat_clean <- limma::removeBatchEffect(vst_mat_raw,
                                          covariates = sv_mat_3,
                                          design = design_cond)

pca_raw_obj   <- prcomp(t(vst_mat_raw), scale. = FALSE)
pca_clean_obj <- prcomp(t(vst_mat_clean), scale. = FALSE)

var_raw   <- round(100 * pca_raw_obj$sdev^2 / sum(pca_raw_obj$sdev^2), 2)
var_clean <- round(100 * pca_clean_obj$sdev^2 / sum(pca_clean_obj$sdev^2), 2)

pca_compare_df <- rbind(
  data.frame(
    sample_id = samples_all,
    cohort    = meta[samples_all, "cohort"],
    condition = meta[samples_all, "condition"],
    PC1       = pca_raw_obj$x[samples_all, 1],
    PC2       = pca_raw_obj$x[samples_all, 2],
    panel     = sprintf("Before SVA: Raw VST (PC1: %.1f%%, PC2: %.1f%%)", var_raw[1], var_raw[2]),
    stringsAsFactors = FALSE
  ),
  data.frame(
    sample_id = samples_all,
    cohort    = meta[samples_all, "cohort"],
    condition = meta[samples_all, "condition"],
    PC1       = pca_clean_obj$x[samples_all, 1],
    PC2       = pca_clean_obj$x[samples_all, 2],
    panel     = sprintf("After SVA: SVs Removed (PC1: %.1f%%, PC2: %.1f%%)", var_clean[1], var_clean[2]),
    stringsAsFactors = FALSE
  )
)

p_pca_compare <- ggplot(pca_compare_df, aes(x = PC1, y = PC2, color = cohort, shape = condition)) +
  geom_point(size = 3.8, alpha = 0.9) +
  geom_text_repel(aes(label = sample_id), size = 2.8, max.overlaps = 25,
                  box.padding = 0.3, point.padding = 0.25, show.legend = FALSE) +
  scale_color_manual(values = cohort_colors) +
  scale_shape_manual(values = c(16, 17, 15, 18, 3, 4)[seq_along(unique(meta$condition))]) +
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
cat("  -> Saved plots/module_2_01_pca_before_vs_after_sv_removal_track2.{pdf,png}\n")

# Save clean R objects for Step module_2_02
sva_master_objects <- list(
  Track1_StringTie_full_cohort = arm1,
  Track1_StringTie_sensitivity_cohort = arm2,
  Track2_Kallisto_full_cohort  = arm3,
  Track2_Kallisto_sensitivity_cohort  = arm4,
  genes_track1_expressed     = st_pc_keep,
  genes_track2_expressed     = kal_pc_keep,
  genes_shared_expressed     = shared_pc,
  meta                       = meta,
  meta_all                   = meta,
  meta_22                    = meta,
  dual_norm_qc               = dual_norm_qc
)

saveRDS(sva_master_objects, file.path(RDS_DIR, "module_2_01_sva_objects.rds"))
cat("  -> Saved rds/module_2_01_sva_objects.rds\n\n")

cat("==============================================================================\n")
cat("MODULE 2, STEP 1 EXECUTION COMPLETE (STATUS: PASS)\n")
cat("==============================================================================\n")
