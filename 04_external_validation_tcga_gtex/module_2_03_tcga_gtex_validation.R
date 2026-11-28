#!/usr/bin/env Rscript
# ==============================================================================
# Module 2, Step 3: Orthogonal Validation Against Harmonized Tumor_Cohort + GTEx
# Pipeline: ${DOCKER_IMAGE:-rnaseq/r_de:latest}
# Inputs:
#   - UCSC Xena Toil: 316 validation samples (303 TCGA Tumor, 3 TCGA Normal, 10 GTEx Normal)
#   - Discovery Universe: 18,210 shared protein-coding genes
#   - Discovery DEGs: %d 6-way consensus tiered DEGs
# Contrasts: Tumor vs Normal (303 vs 13) & Sensitivity vs GTEx Only (303 vs 10)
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
cat("MODULE 2, STEP 3: ORTHOGONAL VALIDATION (Tumor_Cohort + GTEx CERVIX)\n")
cat("==============================================================================\n\n")

# --- 1. DIRECTORY CONFIGURATION ---
BASE_PROJECT <- Sys.getenv("PROJECT_DIR", "./data")
CACHE_DIR    <- file.path(BASE_PROJECT, "external_validation/tcga_gtex_toil")
BASE_OUT     <- file.path(BASE_PROJECT, "results/module_2_03_tcga_gtex_validation")
TAB_DIR      <- file.path(BASE_OUT, "tables")
PLT_DIR      <- file.path(BASE_OUT, "plots")
RDS_DIR      <- file.path(BASE_OUT, "rds")

for (d in c(TAB_DIR, PLT_DIR, RDS_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

PHENO_FILE     <- file.path(CACHE_DIR, "external_cohort_phenotype.tsv")
EXPR_FILE      <- file.path(CACHE_DIR, "external_cohort_log2_expected_counts.tsv.gz")
DISC_UNIV_FILE <- file.path(BASE_PROJECT, "results/module_2_01_dual_track_qc_and_sva/tables/module_2_01_protein_coding_genes_shared.txt")
DISC_DEGS_FILE <- file.path(BASE_PROJECT, "results/module_2_02_consensus_de_and_cohort_sensitivity/tables/module_2_02_master_consensus_degs_tiered.tsv")
DISC_SVA_RDS   <- file.path(BASE_PROJECT, "results/module_2_01_dual_track_qc_and_sva/rds/module_2_01_sva_objects.rds")

# Assert existence of inputs
for (f in c(PHENO_FILE, EXPR_FILE, DISC_UNIV_FILE, DISC_DEGS_FILE)) {
  if (!file.exists(f)) {
    stop(paste("ERROR: Missing required input file:", f))
  }
}

# --- 2. LOAD & PREPROCESS PHENOTYPE & EXPRESSION MATRIX ---
cat("Loading phenotype metadata...\n")
pheno <- read.delim(PHENO_FILE, stringsAsFactors = FALSE)
pheno$detailed_category <- case_when(
  pheno$study == "TCGA" & pheno$condition == "Tumor"  ~ "TCGA_Primary_Tumor",
  pheno$study == "TCGA" & pheno$condition == "Normal" ~ "TCGA_Solid_Tissue_Normal",
  pheno$study == "GTEX"                               ~ "GTEx_Normal_Tissue",
  TRUE ~ paste0(pheno$study, "_", pheno$sample_type)
)
rownames(pheno) <- pheno$sample_id

write.table(pheno, PHENO_FILE, sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("Loaded phenotype: %d samples (%d Tumor, %d Normal)\n",
            nrow(pheno), sum(pheno$condition == "Tumor"), sum(pheno$condition == "Normal")))
print(table(pheno$detailed_category))

cat("\nLoading discovery universe and 6-way consensus DEGs...\n")
disc_univ <- readLines(DISC_UNIV_FILE)
disc_univ_clean <- sub("\\..*", "", disc_univ)
cat(sprintf("Discovery universe: %d genes (%d unique clean Ensembl IDs)\n",
            length(disc_univ), length(unique(disc_univ_clean))))

disc_degs <- read.delim(DISC_DEGS_FILE, stringsAsFactors = FALSE)
disc_degs$gene_id_clean <- sub("\\..*", "", disc_degs$gene_id)
cat(sprintf("Discovery consensus DEGs: %d genes\n", nrow(disc_degs)))

cat("\nLoading subsetted log2(expected_count + 1) matrix...\n")
raw_expr <- read.delim(gzfile(EXPR_FILE), stringsAsFactors = FALSE, check.names = FALSE)
gene_col <- colnames(raw_expr)[1]
cat(sprintf("Raw expression matrix dimensions: %d rows x %d columns\n", nrow(raw_expr), ncol(raw_expr)))

# Clean gene IDs
raw_expr$gene_id_clean <- sub("\\..*", "", raw_expr[[gene_col]])

# Filter to discovery universe
expr_filtered <- raw_expr[raw_expr$gene_id_clean %in% disc_univ_clean, ]
cat(sprintf("Filtered to shared protein-coding universe: %d rows\n", nrow(expr_filtered)))

sample_cols <- pheno$sample_id
stopifnot(all(sample_cols %in% colnames(expr_filtered)))

num_mat <- as.matrix(expr_filtered[, sample_cols])
rownames(num_mat) <- expr_filtered$gene_id_clean

# Deduplicate by mean expression
if (any(duplicated(rownames(num_mat)))) {
  cat("Deduplicating multiple rows mapping to same clean gene_id by highest mean expression...\n")
  row_means <- rowMeans(num_mat)
  ord <- order(row_means, decreasing = TRUE)
  num_mat <- num_mat[ord, ]
  expr_filtered <- expr_filtered[ord, ]
  keep_idx <- !duplicated(rownames(num_mat))
  num_mat <- num_mat[keep_idx, ]
  expr_filtered <- expr_filtered[keep_idx, ]
}
cat(sprintf("Final harmonized protein-coding matrix: %d genes x %d samples\n", nrow(num_mat), ncol(num_mat)))

# Back-transform log2(expected_count + 1) to integer counts while preserving dimnames
cat("Back-transforming log2(expected_count + 1) to integer counts: round(2^x - 1)...\n")
counts_mat <- round(2^num_mat - 1)
counts_mat[counts_mat < 0] <- 0
storage.mode(counts_mat) <- "integer"

# Align phenotype rows exactly with counts_mat columns
pheno <- pheno[colnames(counts_mat), ]
stopifnot(identical(rownames(pheno), colnames(counts_mat)))
cat(sprintf("Matrix alignment check passed: %d samples identically aligned.\n", ncol(counts_mat)))

# Set condition factor: reference = Normal, contrast = Tumor vs Normal
pheno$condition <- factor(pheno$condition, levels = c("Normal", "Tumor"))

# --- 3. RUN 3-METHOD DIFFERENTIAL EXPRESSION IN TCGA+GTEx ---
cat("\n==============================================================================\n")
cat("STEP 1: 3-METHOD DIFFERENTIAL EXPRESSION (Tumor vs Normal, N = 316)\n")
cat("==============================================================================\n")

# --- Method 1: DESeq2 ---
cat("Running DESeq2 (contrast: Tumor vs Normal)...\n")
dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = pheno, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)
res_deseq_raw <- results(dds, contrast = c("condition", "Tumor", "Normal"))
res_deseq <- as.data.frame(res_deseq_raw)
res_deseq$gene_id_clean <- rownames(res_deseq)
cat(sprintf("DESeq2 finished: %d genes evaluated\n", nrow(res_deseq)))

# --- Method 2: edgeR (QLF) ---
cat("Running edgeR QLF (contrast: Tumor vs Normal)...\n")
dge <- DGEList(counts = counts_mat, group = pheno$condition)
dge <- calcNormFactors(dge)
design_mat <- model.matrix(~ condition, data = pheno)
dge <- estimateDisp(dge, design_mat)
fit_qlf <- glmQLFit(dge, design_mat)
qlf_res <- glmQLFTest(fit_qlf, coef = 2)
res_edger <- as.data.frame(topTags(qlf_res, n = Inf, sort.by = "none")$table)
res_edger$gene_id_clean <- rownames(res_edger)
cat(sprintf("edgeR QLF finished: %d genes evaluated\n", nrow(res_edger)))

# --- Method 3: limma-voom ---
cat("Running limma-voom (contrast: Tumor vs Normal)...\n")
v <- voom(dge, design_mat, plot = FALSE)
vfit <- lmFit(v, design_mat)
veb <- eBayes(vfit)
res_limma <- as.data.frame(topTable(veb, coef = 2, number = Inf, sort.by = "none"))
res_limma$gene_id_clean <- rownames(res_limma)
cat(sprintf("limma-voom finished: %d genes evaluated\n", nrow(res_limma)))

# --- Sensitivity Check: GTEx Normal Cervix Only (303 Tumor vs 10 GTEx Normal) ---
cat("\nRunning sensitivity DE: edgeR QLF against GTEx Normal Cervix ONLY (N = 313)...\n")
gtex_sids <- pheno$sample_id[pheno$condition == "Tumor" | pheno$detailed_category == "GTEx_Normal_Tissue"]
pheno_gtex <- pheno[gtex_sids, ]
counts_gtex <- counts_mat[, gtex_sids]
dge_gtex <- DGEList(counts = counts_gtex, group = pheno_gtex$condition)
dge_gtex <- calcNormFactors(dge_gtex)
design_gtex <- model.matrix(~ condition, data = pheno_gtex)
dge_gtex <- estimateDisp(dge_gtex, design_gtex)
fit_gtex <- glmQLFit(dge_gtex, design_gtex)
qlf_gtex <- glmQLFTest(fit_gtex, coef = 2)
res_gtex_only <- as.data.frame(topTags(qlf_gtex, n = Inf, sort.by = "none")$table)
res_gtex_only$gene_id_clean <- rownames(res_gtex_only)
cat(sprintf("GTEx-only sensitivity finished: %d genes evaluated\n", nrow(res_gtex_only)))

# --- 4. COMBINE TCGA+GTEx RESULTS ---
cat("\nCombining TCGA+GTEx DE statistics across all 3 methods...\n")
gene_map <- disc_degs %>% select(gene_id_clean, gene_name) %>% distinct()

eval_genes <- intersect(res_deseq$gene_id_clean, intersect(res_edger$gene_id_clean, res_limma$gene_id_clean))
cat(sprintf("Genes evaluated across all 3 methods: %d\n", length(eval_genes)))

df_tcga_all <- data.frame(
  gene_id_clean = eval_genes,
  stringsAsFactors = FALSE
) %>%
  left_join(gene_map, by = "gene_id_clean") %>%
  left_join(res_deseq %>% select(gene_id_clean, tcga_lfc_deseq2 = log2FoldChange, tcga_fdr_deseq2 = padj), by = "gene_id_clean") %>%
  left_join(res_edger %>% select(gene_id_clean, tcga_lfc_edger = logFC, tcga_fdr_edger = FDR), by = "gene_id_clean") %>%
  left_join(res_limma %>% select(gene_id_clean, tcga_lfc_limma = logFC, tcga_fdr_limma = adj.P.Val), by = "gene_id_clean") %>%
  left_join(res_gtex_only %>% select(gene_id_clean, tcga_lfc_gtex_only = logFC, tcga_fdr_gtex_only = FDR), by = "gene_id_clean")

# Compute consensus metrics in TCGA+GTEx
df_tcga_all <- df_tcga_all %>%
  mutate(
    tcga_mean_lfc = (tcga_lfc_deseq2 + tcga_lfc_edger + tcga_lfc_limma) / 3,
    tcga_max_fdr  = pmax(tcga_fdr_deseq2, tcga_fdr_edger, tcga_fdr_limma, na.rm = TRUE),
    tcga_dir_concordant = (sign(tcga_lfc_deseq2) == sign(tcga_lfc_edger)) & (sign(tcga_lfc_edger) == sign(tcga_lfc_limma)),
    tcga_sig_3way = tcga_dir_concordant & (!is.na(tcga_fdr_deseq2) & tcga_fdr_deseq2 < 0.05) & 
                                          (!is.na(tcga_fdr_edger) & tcga_fdr_edger < 0.05) & 
                                          (!is.na(tcga_fdr_limma) & tcga_fdr_limma < 0.05),
    tcga_direction = case_when(
      tcga_dir_concordant & tcga_mean_lfc > 0 ~ "UP",
      tcga_dir_concordant & tcga_mean_lfc < 0 ~ "DOWN",
      TRUE ~ "DISCORDANT"
    )
  )

write.table(df_tcga_all, file.path(TAB_DIR, "module_2_03_tcga_gtex_de_all_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Saved: %s (%d genes)\n",
            file.path(TAB_DIR, "module_2_03_tcga_gtex_de_all_genes.tsv"), nrow(df_tcga_all)))

# --- 5. MERGE WITH DISCOVERY CONSENSUS DEGS & PURGE POLYA ARTIFACTS ---
cat("\n==============================================================================\n")
cat("STEP 2: ORTHOGONAL VALIDATION & POLYA ARTIFACT PURGE\n")
cat("==============================================================================\n")

df_master <- disc_degs %>%
  rename(disc_gene_id = gene_id,
         disc_direction = direction,
         disc_mean_lfc = mean_log2FC,
         disc_max_fdr = max_FDR,
         disc_tier = Tier) %>%
  inner_join(df_tcga_all %>% select(-gene_name), by = "gene_id_clean")

cat(sprintf("Matched Discovery consensus DEGs in TCGA+GTEx: %d / %d\n", nrow(df_master), nrow(disc_degs)))

# Identify Replication-dependent Histones & Non-polyadenylated Genes
df_master <- df_master %>%
  mutate(
    is_histone = grepl("^(H1-[0-9]|H2[AB][0-9]|H3[A-Z0-9]|H4[A-Z0-9]|HIST[1-3]H)", gene_name, ignore.case = TRUE),
    dir_concordant_with_disc = (disc_direction == tcga_direction),
    gtex_only_concordant = (sign(tcga_lfc_gtex_only) == sign(disc_mean_lfc)) & (!is.na(tcga_fdr_gtex_only) & tcga_fdr_gtex_only < 0.05)
  )

# Poly(A) Artifact Audit Table
polyA_audit <- df_master %>%
  filter(is_histone | (!dir_concordant_with_disc & disc_tier == "Tier1_Gold")) %>%
  select(gene_id_clean, gene_name, disc_tier, disc_direction, disc_mean_lfc, disc_max_fdr,
         tcga_direction, tcga_mean_lfc, tcga_max_fdr, tcga_sig_3way,
         tcga_lfc_gtex_only, tcga_fdr_gtex_only, is_histone) %>%
  arrange(desc(is_histone), disc_mean_lfc)

write.table(polyA_audit, file.path(TAB_DIR, "module_2_03_polyA_artifact_purge_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Saved: %s (%d audited artifact/discordant candidates)\n",
            file.path(TAB_DIR, "module_2_03_polyA_artifact_purge_audit.tsv"), nrow(polyA_audit)))

# Classification Hierarchy:
df_master <- df_master %>%
  mutate(
    validation_status = case_when(
      is_histone & !dir_concordant_with_disc ~ "Artifact_Purged",
      disc_tier == "Tier1_Gold" & tcga_sig_3way & dir_concordant_with_disc & gtex_only_concordant ~ "Validated_Tier1_Gold",
      disc_tier == "Tier2_High" & tcga_sig_3way & dir_concordant_with_disc ~ "Validated_Tier2_High",
      disc_tier == "Tier3_Standard" & tcga_sig_3way & dir_concordant_with_disc ~ "Validated_Tier3_Standard",
      !dir_concordant_with_disc ~ "Unvalidated_Discordant_Direction",
      !tcga_sig_3way ~ "Unvalidated_Not_Significant",
      TRUE ~ "Unvalidated_Other"
    )
  )

write.table(df_master, file.path(TAB_DIR, "module_2_03_discovery_vs_tcga_gtex_master.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Saved: %s (%d genes)\n",
            file.path(TAB_DIR, "module_2_03_discovery_vs_tcga_gtex_master.tsv"), nrow(df_master)))

# Final Locked Validated Tier 1 Gold Table
df_gold <- df_master %>%
  filter(validation_status == "Validated_Tier1_Gold") %>%
  arrange(desc(abs(disc_mean_lfc)))

write.table(df_gold, file.path(TAB_DIR, "module_2_03_validated_biomarkers_final.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Saved: %s (%d locked Validated Tier 1 Gold biomarkers)\n",
            file.path(TAB_DIR, "module_2_03_validated_biomarkers_final.tsv"), nrow(df_gold)))

# Summary Metrics Table
val_summary <- as.data.frame(table(df_master$validation_status))
colnames(val_summary) <- c("Category", "Gene_Count")
val_summary$Percentage <- round(100 * val_summary$Gene_Count / nrow(df_master), 2)

write.table(val_summary, file.path(TAB_DIR, "module_2_03_validation_summary_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== VALIDATION STATUS SUMMARY ===\n")
print(val_summary)

# --- 6. GENERATE PUBLICATION-GRADE PLOTS ---
cat("\n==============================================================================\n")
cat("STEP 3: GENERATING 4 PUBLICATION-GRADE PLOTS (PDF + 300 DPI PNG)\n")
cat("==============================================================================\n")

# --- Plot 1: Discovery vs TCGA+GTEx LFC Quadrant Correlation ---
cat("Generating Plot 1: Discovery vs TCGA+GTEx LFC Quadrant...\n")
cor_pearson  <- cor(df_master$disc_mean_lfc, df_master$tcga_mean_lfc, use = "complete.obs", method = "pearson")
cor_spearman <- cor(df_master$disc_mean_lfc, df_master$tcga_mean_lfc, use = "complete.obs", method = "spearman")

canonical_markers <- c("CDK1", "MKI67", "TOP2A", "MCM2", "PCNA", "E2F1", "CCNE1",
                       "UBE2C", "AURKA", "PLK1", "FOXM1", "CDC20", "BRCA1", "CHEK1")
label_df <- df_master %>%
  filter(gene_name %in% canonical_markers | (validation_status == "Validated_Tier1_Gold" & abs(disc_mean_lfc) > 4.5)) %>%
  distinct(gene_name, .keep_all = TRUE)

quad_colors <- c(
  "Validated_Tier1_Gold"     = "#D95F02", # Strong Orange
  "Validated_Tier2_High"     = "#7570B3", # Purple
  "Validated_Tier3_Standard" = "#1B9E77", # Green
  "Unvalidated_Not_Significant" = "#999999", # Gray
  "Unvalidated_Discordant_Direction" = "#E7298A", # Magenta/Pink
  "Artifact_Purged"          = "#E41A1C"  # Red
)

p1 <- ggplot(df_master, aes(x = disc_mean_lfc, y = tcga_mean_lfc)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_point(aes(color = validation_status), alpha = 0.6, size = 1.6) +
  scale_color_manual(values = quad_colors, name = "Validation Tier") +
  geom_smooth(method = "lm", color = "black", linetype = "solid", linewidth = 0.8, se = FALSE) +
  geom_text_repel(data = label_df, aes(label = gene_name),
                  size = 3.2, fontface = "bold", max.overlaps = 25,
                  box.padding = 0.4, point.padding = 0.2, segment.color = "grey40") +
  annotate("label", x = -8, y = 6,
           label = sprintf("Pearson r = %.3f\nSpearman rho = %.3f\nN = %s DEGs",
                           cor_pearson, cor_spearman, comma(nrow(df_master))),
           size = 4, fontface = "bold", hjust = 0,
           color = "black", fill = "white") +
  labs(
    title = "Orthogonal Cross-Platform Log2FC Concordance: Discovery vs Tumor_Cohort + GTEx",
    subtitle = "Harmonized Tumor_Cohort Primary Tumor (N = %d) vs Normal (N=13) | Xena Toil Pipeline",
    x = "Discovery 6-Way Consensus Mean Log2 Fold Change",
    y = "Tumor_Cohort + GTEx Consensus Mean Log2 Fold Change"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(PLT_DIR, "module_2_03_discovery_vs_tcga_gtex_lfc_quadrant.pdf"), p1, width = 10, height = 7.5)
ggsave(file.path(PLT_DIR, "module_2_03_discovery_vs_tcga_gtex_lfc_quadrant.png"), p1, width = 10, height = 7.5, dpi = 300)
cat("Plot 1 saved.\n")

# --- Plot 2: Validation Funnel & Artifact Purge ---
cat("Generating Plot 2: Validation Funnel & Artifact Purge...\n")
funnel_data <- data.frame(
  Stage = factor(c(
    "1. Discovery 6-Way Consensus",
    "2. Screened in TCGA+GTEx",
    "3. Direction Concordant",
    "4. 3-Method Significant",
    "5. Poly(A) Artifact Purged",
    "6. Validated Tier 1 Gold"
  ), levels = rev(c(
    "1. Discovery 6-Way Consensus",
    "2. Screened in TCGA+GTEx",
    "3. Direction Concordant",
    "4. 3-Method Significant",
    "5. Poly(A) Artifact Purged",
    "6. Validated Tier 1 Gold"
  ))),
  Count = c(
    nrow(disc_degs),
    nrow(df_master),
    sum(df_master$dir_concordant_with_disc),
    sum(df_master$dir_concordant_with_disc & df_master$tcga_sig_3way),
    sum(df_master$dir_concordant_with_disc & df_master$tcga_sig_3way & !df_master$is_histone),
    sum(df_master$validation_status == "Validated_Tier1_Gold")
  ),
  stringsAsFactors = FALSE
)
funnel_data$Retention_Pct <- round(100 * funnel_data$Count / nrow(disc_degs), 1)

p2 <- ggplot(funnel_data, aes(x = Stage, y = Count, fill = Stage)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.3, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%s genes (%s%%)", comma(Count), Retention_Pct)),
            hjust = -0.1, size = 3.8, fontface = "bold") +
  coord_flip() +
  scale_y_continuous(limits = c(0, nrow(disc_degs) * 1.25), labels = comma) +
  scale_fill_brewer(palette = "Blues", direction = 1) +
  labs(
    title = "Orthogonal Validation Funnel & Poly(A) Artifact Purge",
    subtitle = "Multi-tier filtering from %d discovery DEGs to robustly replicated replicated biomarkers",
    x = NULL,
    y = "Number of Retained Genes"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    axis.text.y = element_text(face = "bold", size = 11),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(PLT_DIR, "module_2_03_validation_funnel_and_artifact_purge.pdf"), p2, width = 9.5, height = 5.5)
ggsave(file.path(PLT_DIR, "module_2_03_validation_funnel_and_artifact_purge.png"), p2, width = 9.5, height = 5.5, dpi = 300)
cat("Plot 2 saved.\n")

# --- Plot 3: Final Validated Top 50 Heatmap in Discovery Cohort ---
cat("Generating Plot 3: Final Validated Top 50 Heatmap...\n")
top25_up   <- df_gold %>% filter(disc_direction == "UP") %>% slice_head(n = 25)
top25_down <- df_gold %>% filter(disc_direction == "DOWN") %>% slice_head(n = 25)
top50_gold <- bind_rows(top25_up, top25_down)

if (file.exists(DISC_SVA_RDS)) {
  sva_obj <- readRDS(DISC_SVA_RDS)
  arm3 <- sva_obj[[1]]
  vst_mat_raw <- assay(vst(arm3$dds, blind = TRUE))
  sv_mat_3 <- arm3$sv_mat
  sample_meta <- arm3$meta
  design_cond <- model.matrix(~ condition, data = sample_meta)
  vst_sv_adj <- limma::removeBatchEffect(vst_mat_raw, covariates = sv_mat_3, design = design_cond)
  
  # Match top50 genes
  clean_vst_genes <- sub("\\..*", "", rownames(vst_sv_adj))
  idx_match <- match(top50_gold$gene_id_clean, clean_vst_genes)
  
  mat_plot <- vst_sv_adj[idx_match, ]
  rownames(mat_plot) <- make.unique(top50_gold$gene_name)
  
  # Z-score scale by gene
  mat_plot_scaled <- t(scale(t(mat_plot)))
  
  # Heatmap annotation
  col_ann <- data.frame(
    Condition = sample_meta$condition,
    Cohort    = sample_meta$cohort,
    row.names = sample_meta$sample_id
  )
  
  ann_colors <- list(
    Condition = c("Tumor" = "#E41A1C", "Healthy_Control" = "#377EB8"),
    Cohort = setNames(colorRampPalette(RColorBrewer::brewer.pal(max(3, min(8, length(unique(meta$cohort)))), "Dark2"))(length(unique(meta$cohort))), unique(meta$cohort))
  )
  
  p3_pdf <- file.path(PLT_DIR, "module_2_03_final_validated_top50_heatmap_discovery.pdf")
  p3_png <- file.path(PLT_DIR, "module_2_03_final_validated_top50_heatmap_discovery.png")
  
  pdf(p3_pdf, width = 10, height = 11)
  pheatmap(
    mat_plot_scaled,
    annotation_col = col_ann,
    annotation_colors = ann_colors,
    color = colorRampPalette(rev(brewer.pal(n = 9, name = "RdYlBu")))(100),
    breaks = seq(-2.5, 2.5, length.out = 101),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_colnames = TRUE,
    fontsize_row = 8,
    fontsize_col = 9,
    main = "Top 50 Orthogonally Validated Tier 1 Gold Biomarkers (Discovery Cohort, SV-Adjusted)"
  )
  dev.off()
  
  png(p3_png, width = 10, height = 11, units = "in", res = 300)
  pheatmap(
    mat_plot_scaled,
    annotation_col = col_ann,
    annotation_colors = ann_colors,
    color = colorRampPalette(rev(brewer.pal(n = 9, name = "RdYlBu")))(100),
    breaks = seq(-2.5, 2.5, length.out = 101),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_colnames = TRUE,
    fontsize_row = 8,
    fontsize_col = 9,
    main = "Top 50 Orthogonally Validated Tier 1 Gold Biomarkers (Discovery Cohort, SV-Adjusted)"
  )
  dev.off()
  cat("Plot 3 saved.\n")
} else {
  cat("WARNING: Discovery SVA object not found, skipping Plot 3.\n")
}

# --- Plot 4: TCGA + GTEx Canonical Biomarker Expression Boxplots ---
cat("Generating Plot 4: TCGA + GTEx Canonical Biomarker Boxplots...\n")
plot_genes_canonical <- c("CDK1", "MKI67", "TOP2A", "MCM2", "PCNA")
plot_gene_clean <- df_master %>%
  filter(gene_name %in% plot_genes_canonical) %>%
  distinct(gene_name, .keep_all = TRUE)

box_data_list <- list()
for (i in seq_len(nrow(plot_gene_clean))) {
  gid <- plot_gene_clean$gene_id_clean[i]
  gnm <- plot_gene_clean$gene_name[i]
  
  if (gid %in% rownames(num_mat)) {
    vals <- num_mat[gid, ]
    box_data_list[[gnm]] <- data.frame(
      sample_id = colnames(num_mat),
      gene_name = gnm,
      log2_expr = vals,
      detailed_category = pheno$detailed_category,
      condition = pheno$condition,
      stringsAsFactors = FALSE
    )
  }
}
box_df <- bind_rows(box_data_list)
box_df$detailed_category <- factor(
  box_df$detailed_category,
  levels = c("TCGA_Primary_Tumor", "TCGA_Solid_Tissue_Normal", "GTEx_Normal_Tissue")
)

group_palette <- c(
  "TCGA_Primary_Tumor"        = "#E41A1C", # Red
  "TCGA_Solid_Tissue_Normal"  = "#377EB8", # Blue
  "GTEx_Normal_Tissue"        = "#4DAF4A"  # Green
)

p4 <- ggplot(box_df, aes(x = detailed_category, y = log2_expr, fill = detailed_category)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.8, width = 0.5) +
  geom_jitter(width = 0.18, alpha = 0.25, size = 0.8, color = "black") +
  facet_wrap(~ gene_name, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = group_palette, name = "Sample Group") +
  labs(
    title = "Canonical Biomarker Expression: Harmonized External Validation Cohort",
    subtitle = "Expression measured as log2(expected_count + 1) across 316 harmonized samples (Xena Toil)",
    x = NULL,
    y = "log2(Expected Count + 1)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9.5, color = "gray30"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave(file.path(PLT_DIR, "module_2_03_tcga_gtex_canonical_boxplots.pdf"), p4, width = 9.5, height = 6.5)
ggsave(file.path(PLT_DIR, "module_2_03_tcga_gtex_canonical_boxplots.png"), p4, width = 9.5, height = 6.5, dpi = 300)
cat("Plot 4 saved.\n")

# --- 7. SAVE RDS OBJECT ---
cat("\nSaving RDS object to rds/module_2_03_tcga_gtex_objects.rds...\n")
saveRDS(list(
  dds = dds,
  dge = dge,
  res_deseq = res_deseq,
  res_edger = res_edger,
  res_limma = res_limma,
  res_gtex_only = res_gtex_only,
  df_tcga_all = df_tcga_all,
  df_master = df_master,
  df_gold = df_gold,
  val_summary = val_summary
), file = file.path(RDS_DIR, "module_2_03_tcga_gtex_objects.rds"))
cat("RDS object saved successfully.\n")

cat("\n==============================================================================\n")
cat("MODULE 2, STEP 3 EXECUTION COMPLETE!\n")
cat(sprintf("Validated Tier 1 Gold Biomarkers: %d\n", nrow(df_gold)))
cat(sprintf("Validated Tier 2 High Biomarkers: %d\n", sum(df_master$validation_status == "Validated_Tier2_High")))
cat(sprintf("Validated Tier 3 Standard Biomarkers: %d\n", sum(df_master$validation_status == "Validated_Tier3_Standard")))
cat(sprintf("Purged Poly(A) Artifacts: %d\n", sum(df_master$validation_status == "Artifact_Purged")))
cat("==============================================================================\n")
