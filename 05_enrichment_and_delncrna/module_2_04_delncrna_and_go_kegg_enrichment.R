#!/usr/bin/env Rscript
# ==============================================================================
# MODULE 2, STEP 4: BIOTYPE STRATIFICATION (DElncRNAs) & GO/KEGG FUNCTIONAL ENRICHMENT
# Pipeline: 3-Method Tumor_Cohort + GTEx (N = %d) DElncRNAs + clusterProfiler ORA/GSEA
# ==============================================================================

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(DOSE)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(RColorBrewer)
  library(ggrepel)
})

cat("==============================================================================\n")
cat("MODULE 2, STEP 4: BIOTYPE STRATIFICATION & FUNCTIONAL ENRICHMENT\n")
cat("==============================================================================\n")

# --- 1. DIRECTORY SETUP & PATH DEFINITIONS ---
BASE_PROJECT <- Sys.getenv("PROJECT_DIR", "./data")
RESULTS_DIR  <- file.path(BASE_PROJECT, "results/module_2_04_delncrna_and_go_kegg_enrichment")
TAB_DIR      <- file.path(RESULTS_DIR, "tables")
PLT_DIR      <- file.path(RESULTS_DIR, "plots")
RDS_DIR      <- file.path(RESULTS_DIR, "rds")

for (d in c(TAB_DIR, PLT_DIR, RDS_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Input paths
CACHE_DIR      <- file.path(BASE_PROJECT, "external_validation/tcga_gtex_toil")
PHENO_FILE     <- file.path(CACHE_DIR, "external_cohort_phenotype.tsv")
EXPR_FILE      <- file.path(CACHE_DIR, "external_cohort_log2_expected_counts.tsv.gz")
BIOTYPES_FILE  <- file.path(BASE_PROJECT, "results/05_pre_de_audit/tables/gencode_v46_gene_biotypes.tsv")
DISC_RDS_FILE  <- file.path(BASE_PROJECT, "results/module_2_01_dual_track_qc_and_sva/rds/module_2_01_sva_objects.rds")
DISC_COUNTS    <- file.path(BASE_PROJECT, "results/05b_kallisto_quant/matrices/kallisto_gene_counts_raw.csv")
GOLD_DEGS_FILE <- file.path(BASE_PROJECT, "results/module_2_03_tcga_gtex_validation/tables/module_2_03_validated_biomarkers_final.tsv")
UNIV_DE_FILE   <- file.path(BASE_PROJECT, "results/module_2_03_tcga_gtex_validation/tables/module_2_03_tcga_gtex_de_all_genes.tsv")

# Verify inputs
for (f in c(PHENO_FILE, EXPR_FILE, BIOTYPES_FILE, DISC_RDS_FILE, DISC_COUNTS, GOLD_DEGS_FILE, UNIV_DE_FILE)) {
  if (!file.exists(f)) stop(paste("ERROR: Missing required input file:", f))
}

# ==============================================================================
# PART A: POLY(A)-HARMONIZED DElncRNAs STRATIFICATION (Tumor_Cohort + GTEx N=316)
# ==============================================================================
cat("\n--- PART A: Poly(A)-Harmonized DElncRNA Stratification ---\n")

# 1. Load phenotype
pheno <- read.delim(PHENO_FILE, stringsAsFactors = FALSE)
rownames(pheno) <- pheno$sample_id

# 2. Load GENCODE v46 biotypes and filter to lncRNA
biotypes <- read.delim(BIOTYPES_FILE, stringsAsFactors = FALSE)
lncrna_ref <- biotypes %>% filter(biotype_group == "lncRNA")
lncrna_ref$gene_id_clean <- sub("\\..*", "", lncrna_ref$gene_id)
cat(sprintf("Loaded GENCODE v46 annotations: %d lncRNA features (%d unique clean IDs)\n",
            nrow(lncrna_ref), length(unique(lncrna_ref$gene_id_clean))))

# 3. Load subsetted TCGA + GTEx expression matrix
cat("Loading TCGA+GTEx expression matrix and subsetting to lncRNAs...\n")
raw_expr <- read.delim(gzfile(EXPR_FILE), stringsAsFactors = FALSE, check.names = FALSE)
gene_col <- colnames(raw_expr)[1]
raw_expr$gene_id_clean <- sub("\\..*", "", raw_expr[[gene_col]])

lnc_expr <- raw_expr[raw_expr$gene_id_clean %in% lncrna_ref$gene_id_clean, ]
cat(sprintf("Matched lncRNAs in TCGA+GTEx matrix: %d rows\n", nrow(lnc_expr)))

sample_cols <- pheno$sample_id
num_mat <- as.matrix(lnc_expr[, sample_cols])
rownames(num_mat) <- lnc_expr$gene_id_clean

# Deduplicate by highest mean expression if duplicate clean IDs
if (any(duplicated(rownames(num_mat)))) {
  row_means <- rowMeans(num_mat)
  ord <- order(row_means, decreasing = TRUE)
  num_mat <- num_mat[ord, ]
  lnc_expr <- lnc_expr[ord, ]
  keep_idx <- !duplicated(rownames(num_mat))
  num_mat <- num_mat[keep_idx, ]
  lnc_expr <- lnc_expr[keep_idx, ]
}

# Back-transform log2(expected_count + 1) to integer counts
counts_mat <- round(2^num_mat - 1)
counts_mat[counts_mat < 0] <- 0
storage.mode(counts_mat) <- "integer"

# Filter: rowSums(counts >= 10) >= 5
keep_lnc <- rowSums(counts_mat >= 10) >= 5
counts_mat_filtered <- counts_mat[keep_lnc, ]
cat(sprintf("Filtered lncRNA count matrix: %d lncRNAs across %d samples (rowSums(>=10) >= 5)\n",
            nrow(counts_mat_filtered), ncol(counts_mat_filtered)))

# Map gene names
lnc_names <- lncrna_ref %>% distinct(gene_id_clean, .keep_all = TRUE)
gene_name_map <- setNames(lnc_names$gene_name, lnc_names$gene_id_clean)

# 4. Run 3-method DE in TCGA+GTEx (N = %d)
col_data <- data.frame(
  condition = factor(pheno$condition, levels = c("Normal", "Tumor")),
  row.names = pheno$sample_id
)

cat("Running DESeq2 on lncRNAs...\n")
dds_lnc <- DESeqDataSetFromMatrix(countData = counts_mat_filtered, colData = col_data, design = ~ condition)
dds_lnc <- DESeq(dds_lnc)
res_deseq_lnc <- as.data.frame(results(dds_lnc, contrast = c("condition", "Tumor", "Normal")))

cat("Running edgeR QLF on lncRNAs...\n")
dge_lnc <- DGEList(counts = counts_mat_filtered, group = col_data$condition)
dge_lnc <- calcNormFactors(dge_lnc)
design_edger <- model.matrix(~ condition, data = col_data)
dge_lnc <- estimateDisp(dge_lnc, design_edger)
fit_edger_lnc <- glmQLFit(dge_lnc, design_edger)
qlf_lnc <- glmQLFTest(fit_edger_lnc, coef = 2)
res_edger_lnc <- as.data.frame(topTags(qlf_lnc, n = Inf, sort.by = "none"))

cat("Running limma-voom on lncRNAs...\n")
v_lnc <- voom(dge_lnc, design_edger, plot = FALSE)
fit_limma_lnc <- lmFit(v_lnc, design_edger)
fit_limma_lnc <- eBayes(fit_limma_lnc)
res_limma_lnc <- as.data.frame(topTable(fit_limma_lnc, coef = 2, number = Inf, sort.by = "none"))

# GTEx-only normal sensitivity check (N=313)
cat("Running GTEx-only normal sensitivity on lncRNAs...\n")
gtex_samps <- pheno$sample_id[(pheno$study == "TCGA" & pheno$condition == "Tumor") | pheno$study == "GTEX"]
col_gtex <- col_data[gtex_samps, , drop = FALSE]
cnts_gtex <- counts_mat_filtered[, gtex_samps]
dge_gtex_lnc <- DGEList(counts = cnts_gtex, group = col_gtex$condition)
dge_gtex_lnc <- calcNormFactors(dge_gtex_lnc)
des_gtex <- model.matrix(~ condition, data = col_gtex)
dge_gtex_lnc <- estimateDisp(dge_gtex_lnc, des_gtex)
fit_gtex_lnc <- glmQLFit(dge_gtex_lnc, des_gtex)
qlf_gtex_lnc <- glmQLFTest(fit_gtex_lnc, coef = 2)
res_gtex_lnc <- as.data.frame(topTags(qlf_gtex_lnc, n = Inf, sort.by = "none"))

# Align gene rows across all 4 results
all_lnc_genes <- rownames(counts_mat_filtered)
res_deseq_lnc <- res_deseq_lnc[all_lnc_genes, ]
res_edger_lnc <- res_edger_lnc[all_lnc_genes, ]
res_limma_lnc <- res_limma_lnc[all_lnc_genes, ]
res_gtex_lnc  <- res_gtex_lnc[all_lnc_genes, ]

# Combine metrics
tcga_lnc_df <- data.frame(
  gene_id_clean      = all_lnc_genes,
  gene_name          = ifelse(!is.na(gene_name_map[all_lnc_genes]), gene_name_map[all_lnc_genes], all_lnc_genes),
  tcga_lfc_deseq2    = res_deseq_lnc$log2FoldChange,
  tcga_fdr_deseq2    = res_deseq_lnc$padj,
  tcga_lfc_edger     = res_edger_lnc$logFC,
  tcga_fdr_edger     = res_edger_lnc$FDR,
  tcga_lfc_limma     = res_limma_lnc$logFC,
  tcga_fdr_limma     = res_limma_lnc$adj.P.Val,
  tcga_lfc_gtex_only = res_gtex_lnc$logFC,
  tcga_fdr_gtex_only = res_gtex_lnc$FDR,
  stringsAsFactors   = FALSE
)

# Mean LFC and Max FDR
tcga_lnc_df$tcga_mean_lfc <- rowMeans(tcga_lnc_df[, c("tcga_lfc_deseq2", "tcga_lfc_edger", "tcga_lfc_limma")])
tcga_lnc_df$tcga_max_fdr  <- pmax(tcga_lnc_df$tcga_fdr_deseq2, tcga_lnc_df$tcga_fdr_edger, tcga_lnc_df$tcga_fdr_limma, na.rm = TRUE)

tcga_lnc_df$all_up   <- (tcga_lnc_df$tcga_lfc_deseq2 > 0 & tcga_lnc_df$tcga_lfc_edger > 0 & tcga_lnc_df$tcga_lfc_limma > 0)
tcga_lnc_df$all_down <- (tcga_lnc_df$tcga_lfc_deseq2 < 0 & tcga_lnc_df$tcga_lfc_edger < 0 & tcga_lnc_df$tcga_lfc_limma < 0)
tcga_lnc_df$dir_concordant_3way <- tcga_lnc_df$all_up | tcga_lnc_df$all_down
tcga_lnc_df$tcga_direction <- ifelse(tcga_lnc_df$all_up, "UP", ifelse(tcga_lnc_df$all_down, "DOWN", "DISCORDANT"))

tcga_lnc_df$gtex_concordant <- (tcga_lnc_df$all_up & tcga_lnc_df$tcga_lfc_gtex_only > 0) |
                               (tcga_lnc_df$all_down & tcga_lnc_df$tcga_lfc_gtex_only < 0)

tcga_lnc_df$sig_3way <- (!is.na(tcga_lnc_df$tcga_max_fdr) & tcga_lnc_df$tcga_max_fdr < 0.05)
tcga_lnc_df$effect_size_pass <- (abs(tcga_lnc_df$tcga_mean_lfc) >= 1.0) &
                                (abs(tcga_lnc_df$tcga_lfc_deseq2) >= 1.0) &
                                (abs(tcga_lnc_df$tcga_lfc_edger) >= 1.0) &
                                (abs(tcga_lnc_df$tcga_lfc_limma) >= 1.0)

# Validated Poly(A) DElncRNA definition
tcga_lnc_df$is_validated_tcga_gtex <- tcga_lnc_df$sig_3way & tcga_lnc_df$dir_concordant_3way &
                                      tcga_lnc_df$effect_size_pass & tcga_lnc_df$gtex_concordant

cat(sprintf("TCGA+GTEx lncRNA screening: %d evaluated | %d pass 3-way sig, direction, |LFC|>=1, and GTEx sensitivity\n",
            nrow(tcga_lnc_df), sum(tcga_lnc_df$is_validated_tcga_gtex)))

# 5. Cross-check against Track 2 Kallisto Discovery Cohort (full cohort, SV-adjusted)
cat("Cross-checking against 22-sample Track 2 Kallisto SV-adjusted DESeq2...\n")
raw_disc_cnts <- read.csv(DISC_COUNTS, row.names = 1, check.names = FALSE)
clean_disc_ids <- sub("\\..*", "", rownames(raw_disc_cnts))

sva_obj <- readRDS(DISC_RDS_FILE)
sample_meta <- sva_obj$Track2_Kallisto_full_cohort$meta
sv_mat_full      <- sva_obj$Track2_Kallisto_full_cohort$sv_mat

# Filter discovery counts to expressed lncRNAs
disc_lnc_idx <- clean_disc_ids %in% lncrna_ref$gene_id_clean
disc_lnc_cnts <- raw_disc_cnts[disc_lnc_idx, ]
rownames(disc_lnc_cnts) <- clean_disc_ids[disc_lnc_idx]

# Deduplicate if needed
if (any(duplicated(rownames(disc_lnc_cnts)))) {
  disc_lnc_cnts <- disc_lnc_cnts[order(rowMeans(disc_lnc_cnts), decreasing = TRUE), ]
  disc_lnc_cnts <- disc_lnc_cnts[!duplicated(rownames(disc_lnc_cnts)), ]
}

keep_disc_lnc <- rowSums(disc_lnc_cnts >= 10) >= 4
disc_lnc_cnts_filt <- as.matrix(disc_lnc_cnts[keep_disc_lnc, sample_meta$sample_id])
disc_lnc_cnts_filt <- round(disc_lnc_cnts_filt)
storage.mode(disc_lnc_cnts_filt) <- "integer"

# DESeq2 with SV adjustment
col_disc <- data.frame(
  condition = factor(sample_meta$condition, levels = c("Healthy_Control", "Tumor")),
  SV1 = sv_mat_full[, "SV1"],
  SV2 = sv_mat_full[, "SV2"],
  SV3 = sv_mat_full[, "SV3"],
  row.names = sample_meta$sample_id
)

dds_disc_lnc <- DESeqDataSetFromMatrix(disc_lnc_cnts_filt, colData = col_disc, design = ~ SV1 + SV2 + SV3 + condition)
dds_disc_lnc <- DESeq(dds_disc_lnc)
res_disc_lnc <- as.data.frame(results(dds_disc_lnc, contrast = c("condition", "Tumor", "Healthy_Control")))

# Match discovery statistics back to tcga_lnc_df
idx_disc <- match(tcga_lnc_df$gene_id_clean, rownames(res_disc_lnc))
tcga_lnc_df$disc_lfc <- ifelse(!is.na(idx_disc), res_disc_lnc$log2FoldChange[idx_disc], NA)
tcga_lnc_df$disc_fdr <- ifelse(!is.na(idx_disc), res_disc_lnc$padj[idx_disc], NA)
tcga_lnc_df$disc_direction <- ifelse(is.na(tcga_lnc_df$disc_lfc), "Not_Expressed_in_Discovery",
                                     ifelse(tcga_lnc_df$disc_lfc > 0, "UP", "DOWN"))

tcga_lnc_df$disc_dir_concordant <- (!is.na(tcga_lnc_df$disc_lfc)) &
                                   (tcga_lnc_df$tcga_direction == tcga_lnc_df$disc_direction)
tcga_lnc_df$disc_sig <- (!is.na(tcga_lnc_df$disc_fdr)) & (tcga_lnc_df$disc_fdr < 0.05)

# Assign Tier
tcga_lnc_df$validation_tier <- "Not_Validated"
is_val <- tcga_lnc_df$is_validated_tcga_gtex
tcga_lnc_df$validation_tier[is_val & tcga_lnc_df$disc_dir_concordant & tcga_lnc_df$disc_sig] <- "Dual_Cohort_Concordant"
tcga_lnc_df$validation_tier[is_val & !(tcga_lnc_df$disc_dir_concordant & tcga_lnc_df$disc_sig)] <- "TCGA_GTEx_PolyA_Validated"

val_lncrnas <- tcga_lnc_df %>% filter(is_validated_tcga_gtex) %>% arrange(desc(abs(tcga_mean_lfc)))
cat(sprintf("Validated DElncRNAs: %d total (%d Dual_Cohort_Concordant, %d TCGA_GTEx_PolyA_Validated)\n",
            nrow(val_lncrnas),
            sum(val_lncrnas$validation_tier == "Dual_Cohort_Concordant"),
            sum(val_lncrnas$validation_tier == "TCGA_GTEx_PolyA_Validated")))

# Save all lncRNA DE and validated panels
write.table(tcga_lnc_df, file.path(TAB_DIR, "module_2_04_delncrna_tcga_gtex_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(val_lncrnas, file.path(TAB_DIR, "module_2_04_validated_delncrnas_final.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Biotype stratification summary
gold_mrnas <- read.delim(GOLD_DEGS_FILE, stringsAsFactors = FALSE)
summary_biotypes <- data.frame(
  Biotype = c("DEmRNAs (Validated Tier 1 Gold)", "DEmRNAs (Validated Tier 1 Gold)", "DEmRNAs (Validated Tier 1 Gold)",
              "DElncRNAs (Validated Poly(A))", "DElncRNAs (Validated Poly(A))", "DElncRNAs (Validated Poly(A))"),
  Direction = c("UP", "DOWN", "TOTAL", "UP", "DOWN", "TOTAL"),
  Gene_Count = c(
    sum(gold_mrnas$disc_direction == "UP"),
    sum(gold_mrnas$disc_direction == "DOWN"),
    nrow(gold_mrnas),
    sum(val_lncrnas$tcga_direction == "UP"),
    sum(val_lncrnas$tcga_direction == "DOWN"),
    nrow(val_lncrnas)
  ),
  stringsAsFactors = FALSE
)
write.table(summary_biotypes, file.path(TAB_DIR, "module_2_04_biotype_stratification_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved DElncRNA tables and biotype stratification summary.\n")

# ==============================================================================
# PART B: FUNCTIONAL ENRICHMENT ANALYSIS — GO & KEGG VIA clusterProfiler
# ==============================================================================
cat("\n--- PART B: GO & KEGG Functional Enrichment Analysis ---\n")

# 1. Background Universe mapping
univ_df <- read.delim(UNIV_DE_FILE, stringsAsFactors = FALSE)
cat(sprintf("Mapping 17,968 protein-coding universe to Entrez IDs...\n"))
univ_map <- suppressMessages(bitr(univ_df$gene_id_clean, fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"), OrgDb = org.Hs.eg.db))
univ_entrez <- unique(univ_map$ENTREZID)
cat(sprintf("Universe Entrez IDs mapped: %d / %d genes\n", length(univ_entrez), nrow(univ_df)))

# 2. DEmRNAs mapping (%d Validated Tier 1 Gold)
deg_map <- suppressMessages(bitr(gold_mrnas$gene_id_clean, fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"), OrgDb = org.Hs.eg.db))
gold_mapped <- inner_join(gold_mrnas, deg_map, by = c("gene_id_clean" = "ENSEMBL"))

genes_up   <- unique(gold_mapped$ENTREZID[gold_mapped$disc_direction == "UP"])
genes_down <- unique(gold_mapped$ENTREZID[gold_mapped$disc_direction == "DOWN"])
genes_all  <- unique(gold_mapped$ENTREZID)
cat(sprintf("Mapped Tier 1 Gold DEmRNAs to Entrez: %d UP, %d DOWN, %d ALL\n",
            length(genes_up), length(genes_down), length(genes_all)))

# 3. GO Over-Representation Analysis (BP, CC, MF)
cat("Running enrichGO (Biological Process) for UP, DOWN, and ALL...\n")
ego_bp_up   <- enrichGO(gene = genes_up, universe = univ_entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
ego_bp_down <- enrichGO(gene = genes_down, universe = univ_entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
ego_bp_all  <- enrichGO(gene = genes_all, universe = univ_entrez, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)

ego_cc_all  <- enrichGO(gene = genes_all, universe = univ_entrez, OrgDb = org.Hs.eg.db, ont = "CC", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
ego_mf_all  <- enrichGO(gene = genes_all, universe = univ_entrez, OrgDb = org.Hs.eg.db, ont = "MF", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)

# Combine GO tables for saving
save_ego <- function(ego, file_name, prefix) {
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    df <- as.data.frame(ego)
    df$Ontology <- prefix
    write.table(df, file_name, sep = "\t", quote = FALSE, row.names = FALSE)
  } else {
    df <- data.frame(ID = character(), Description = character(), p.adjust = numeric(), stringsAsFactors = FALSE)
    write.table(df, file_name, sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

save_ego(ego_bp_up, file.path(TAB_DIR, "module_2_04_go_enrichment_up.tsv"), "BP")
save_ego(ego_bp_down, file.path(TAB_DIR, "module_2_04_go_enrichment_down.tsv"), "BP")

ego_all_comb <- bind_rows(
  if (!is.null(ego_bp_all) && nrow(as.data.frame(ego_bp_all)) > 0) mutate(as.data.frame(ego_bp_all), Ontology = "BP") else NULL,
  if (!is.null(ego_cc_all) && nrow(as.data.frame(ego_cc_all)) > 0) mutate(as.data.frame(ego_cc_all), Ontology = "CC") else NULL,
  if (!is.null(ego_mf_all) && nrow(as.data.frame(ego_mf_all)) > 0) mutate(as.data.frame(ego_mf_all), Ontology = "MF") else NULL
)
write.table(ego_all_comb, file.path(TAB_DIR, "module_2_04_go_enrichment_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved GO enrichment tables.\n")

# 4. KEGG Pathway Enrichment
cat("Running enrichKEGG for UP, DOWN, and ALL...\n")
ekegg_up   <- suppressMessages(enrichKEGG(gene = genes_up, universe = univ_entrez, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 0.05))
if (!is.null(ekegg_up) && nrow(as.data.frame(ekegg_up)) > 0) ekegg_up <- setReadable(ekegg_up, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

ekegg_down <- suppressMessages(enrichKEGG(gene = genes_down, universe = univ_entrez, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 0.05))
if (!is.null(ekegg_down) && nrow(as.data.frame(ekegg_down)) > 0) ekegg_down <- setReadable(ekegg_down, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

ekegg_all  <- suppressMessages(enrichKEGG(gene = genes_all, universe = univ_entrez, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = 0.05))
if (!is.null(ekegg_all) && nrow(as.data.frame(ekegg_all)) > 0) ekegg_all <- setReadable(ekegg_all, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

save_kegg <- function(ek, file_name) {
  if (!is.null(ek) && nrow(as.data.frame(ek)) > 0) {
    write.table(as.data.frame(ek), file_name, sep = "\t", quote = FALSE, row.names = FALSE)
  } else {
    df <- data.frame(ID = character(), Description = character(), p.adjust = numeric(), stringsAsFactors = FALSE)
    write.table(df, file_name, sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

save_kegg(ekegg_up, file.path(TAB_DIR, "module_2_04_kegg_enrichment_up.tsv"))
save_kegg(ekegg_down, file.path(TAB_DIR, "module_2_04_kegg_enrichment_down.tsv"))
save_kegg(ekegg_all, file.path(TAB_DIR, "module_2_04_kegg_enrichment_all.tsv"))
cat("Saved KEGG enrichment tables.\n")

# 5. Ranked GSEA (KEGG & GO-BP)
cat("Running Ranked GSEA on 17,968 genes ranked by TCGA+GTEx Log2FC...\n")
univ_mapped <- inner_join(univ_df, univ_map, by = c("gene_id_clean" = "ENSEMBL"))
gene_ranked_df <- univ_mapped %>%
  filter(!is.na(tcga_mean_lfc) & !is.na(ENTREZID)) %>%
  group_by(ENTREZID) %>%
  summarise(tcga_mean_lfc = mean(tcga_mean_lfc, na.rm = TRUE)) %>%
  filter(!is.na(tcga_mean_lfc) & !is.nan(tcga_mean_lfc)) %>%
  arrange(desc(tcga_mean_lfc))

gene_list <- gene_ranked_df$tcga_mean_lfc
names(gene_list) <- as.character(gene_ranked_df$ENTREZID)
gene_list <- gene_list[!is.na(names(gene_list)) & !is.na(gene_list)]
gene_list <- gene_list[!duplicated(names(gene_list))]
gene_list <- sort(gene_list, decreasing = TRUE)

set.seed(42)
gsea_kegg <- suppressMessages(gseKEGG(geneList = gene_list, organism = "hsa", pvalueCutoff = 0.05, eps = 0, pAdjustMethod = "BH"))
if (!is.null(gsea_kegg) && nrow(as.data.frame(gsea_kegg)) > 0) {
  gsea_kegg <- setReadable(gsea_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.table(as.data.frame(gsea_kegg), file.path(TAB_DIR, "module_2_04_gsea_kegg_ranked.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  write.table(data.frame(), file.path(TAB_DIR, "module_2_04_gsea_kegg_ranked.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
cat("Saved Ranked GSEA KEGG table.\n")

# 6. Top DElncRNA–DEmRNA Co-Expression in Tumor_Cohort Tumors (N = %d)
cat("Computing Top DElncRNA - DEmRNA Co-expression in Tumor_Cohort Tumors (N = %d)...\n")
tumor_ids <- pheno$sample_id[pheno$study == "TCGA" & pheno$condition == "Tumor"]

# Select Top 20 UP & Top 20 DOWN Validated DElncRNAs
top20_lnc_up   <- val_lncrnas %>% filter(tcga_direction == "UP") %>% slice_head(n = 20)
top20_lnc_down <- val_lncrnas %>% filter(tcga_direction == "DOWN") %>% slice_head(n = 20)
top40_lnc      <- bind_rows(top20_lnc_up, top20_lnc_down)

# Expression matrices in tumors (log2 CPM + 1)
lnc_cnts_tumors <- counts_mat_filtered[top40_lnc$gene_id_clean, tumor_ids]
lnc_cpm_tumors  <- cpm(lnc_cnts_tumors, log = TRUE, prior.count = 1)

# DEmRNA counts in tumors from raw expression matrix
mrna_expr_sub <- raw_expr[raw_expr$gene_id_clean %in% gold_mrnas$gene_id_clean, ]
if (any(duplicated(mrna_expr_sub$gene_id_clean))) {
  mrna_expr_sub <- mrna_expr_sub[order(rowMeans(as.matrix(mrna_expr_sub[, tumor_ids])), decreasing = TRUE), ]
  mrna_expr_sub <- mrna_expr_sub[!duplicated(mrna_expr_sub$gene_id_clean), ]
}
mrna_cnts <- round(2^as.matrix(mrna_expr_sub[, tumor_ids]) - 1)
mrna_cnts[mrna_cnts < 0] <- 0
rownames(mrna_cnts) <- mrna_expr_sub$gene_id_clean
mrna_cpm_tumors <- cpm(mrna_cnts, log = TRUE, prior.count = 1)

# Pairwise Spearman correlation (Vectorized Matrix Multiplication)
matched_mrna_ids <- gold_mrnas$gene_id_clean[gold_mrnas$gene_id_clean %in% rownames(mrna_cpm_tumors)]
mrna_sub_cpm     <- mrna_cpm_tumors[matched_mrna_ids, , drop = FALSE]
lnc_sub_cpm      <- lnc_cpm_tumors[top40_lnc$gene_id_clean, , drop = FALSE]

cat(sprintf("Computing Spearman correlation matrix: %d DElncRNAs x %d DEmRNAs across %d tumor samples...\n",
            nrow(lnc_sub_cpm), nrow(mrna_sub_cpm), length(tumor_ids)))

# Ranks across columns (samples)
rank_lnc  <- t(apply(lnc_sub_cpm, 1, rank))
rank_mrna <- t(apply(mrna_sub_cpm, 1, rank))

cor_mat <- cor(t(rank_lnc), t(rank_mrna), method = "pearson")
n_samp <- length(tumor_ids)

# Convert correlation matrix to long format
coex_df <- as.data.frame(as.table(cor_mat))
colnames(coex_df) <- c("lncrna_id", "demrna_id", "spearman_rho")
coex_df$lncrna_id <- as.character(coex_df$lncrna_id)
coex_df$demrna_id <- as.character(coex_df$demrna_id)

# Compute t-statistic, p-value, and FDR
t_stat <- coex_df$spearman_rho * sqrt((n_samp - 2) / pmax(1e-12, 1 - coex_df$spearman_rho^2))
coex_df$p_value <- 2 * pt(-abs(t_stat), df = n_samp - 2)
coex_df$fdr <- p.adjust(coex_df$p_value, method = "BH")

# Annotate metadata
lnc_meta_map <- top40_lnc %>% select(gene_id_clean, gene_name, validation_tier, tcga_direction)
mrna_meta_map <- gold_mrnas %>% select(gene_id_clean, gene_name, disc_direction)

coex_df <- coex_df %>%
  left_join(lnc_meta_map, by = c("lncrna_id" = "gene_id_clean")) %>%
  rename(lncrna_name = gene_name, lncrna_tier = validation_tier, lncrna_direction = tcga_direction) %>%
  left_join(mrna_meta_map, by = c("demrna_id" = "gene_id_clean")) %>%
  rename(demrna_name = gene_name, demrna_direction = disc_direction) %>%
  select(lncrna_id, lncrna_name, lncrna_tier, lncrna_direction,
         demrna_id, demrna_name, demrna_direction,
         spearman_rho, p_value, fdr)

# Filter strong pairs (|rho| >= 0.50 & FDR < 0.01)
coex_sig <- coex_df %>%
  filter(abs(spearman_rho) >= 0.50, fdr < 0.01) %>%
  arrange(desc(abs(spearman_rho)))

write.table(coex_sig, file.path(TAB_DIR, "module_2_04_delncrna_demrna_coexpression_pairs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Identified %d significant co-expression pairs (|rho| >= 0.50, FDR < 0.01) between Top 40 DElncRNAs and Tier 1 Gold DEmRNAs.\n",
            nrow(coex_sig)))

# ==============================================================================
# PART C: PUBLICATION-GRADE FIGURES (PDF + 300 DPI PNG)
# ==============================================================================
cat("\n--- PART C: Generating Publication-Grade Figures ---\n")

# --- Plot 1: GO Dotplot UP vs DOWN ---
cat("Generating Plot 1: GO Dotplot UP vs DOWN...\n")
df_go_up   <- if (!is.null(ego_bp_up)) as.data.frame(ego_bp_up) %>% slice_head(n = 12) %>% mutate(Regulation = "Up-Regulated") else NULL
df_go_down <- if (!is.null(ego_bp_down)) as.data.frame(ego_bp_down) %>% slice_head(n = 12) %>% mutate(Regulation = "Down-Regulated") else NULL

df_go_plot <- bind_rows(df_go_up, df_go_down)

if (!is.null(df_go_plot) && nrow(df_go_plot) > 0) {
  # Parse GeneRatio to numeric
  df_go_plot$GeneRatio_num <- sapply(strsplit(df_go_plot$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  df_go_plot$Description <- factor(df_go_plot$Description, levels = rev(unique(df_go_plot$Description)))
  df_go_plot$Regulation <- factor(df_go_plot$Regulation, levels = c("Up-Regulated", "Down-Regulated"))
  
  p1 <- ggplot(df_go_plot, aes(x = GeneRatio_num, y = Description)) +
    geom_point(aes(size = Count, color = p.adjust), alpha = 0.9) +
    facet_wrap(~ Regulation, scales = "free_y", ncol = 1) +
    scale_color_gradient(low = "#E41A1C", high = "#377EB8", name = "Adjusted P-value", trans = "log10") +
    scale_size_continuous(range = c(3, 8), name = "Gene Count") +
    labs(
      title = "GO Biological Process Enrichment: Validated Tier 1 Gold Biomarkers",
      subtitle = sprintf("Top 12 enriched terms for UP (%s genes) and DOWN (%s genes) DEmRNAs (clusterProfiler ORA)", scales::comma(length(de_genes_up)), scales::comma(length(de_genes_down))),
      x = "Gene Ratio (Enriched / Expected)",
      y = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9.5, color = "gray30"),
      strip.background = element_rect(fill = "gray92", color = "black"),
      strip.text = element_text(face = "bold", size = 11),
      axis.text.y = element_text(face = "bold", size = 9.5),
      panel.grid.minor = element_blank()
    )
  
  ggsave(file.path(PLT_DIR, "module_2_04_go_dotplot_up_vs_down.pdf"), p1, width = 10.5, height = 8.5)
  ggsave(file.path(PLT_DIR, "module_2_04_go_dotplot_up_vs_down.png"), p1, width = 10.5, height = 8.5, dpi = 300)
  cat("Plot 1 saved.\n")
}

# --- Plot 2: KEGG Pathway Barplot / Dotplot UP vs DOWN ---
cat("Generating Plot 2: KEGG Pathway Barplot UP vs DOWN...\n")
df_kegg_up   <- if (!is.null(ekegg_up)) as.data.frame(ekegg_up) %>% slice_head(n = 15) %>% mutate(Regulation = "Up-Regulated", Score = -log10(p.adjust)) else NULL
df_kegg_down <- if (!is.null(ekegg_down)) as.data.frame(ekegg_down) %>% slice_head(n = 15) %>% mutate(Regulation = "Down-Regulated", Score = -log10(p.adjust)) else NULL

df_kegg_plot <- bind_rows(df_kegg_up, df_kegg_down)

if (!is.null(df_kegg_plot) && nrow(df_kegg_plot) > 0) {
  df_kegg_plot$Description <- factor(df_kegg_plot$Description, levels = rev(unique(df_kegg_plot$Description)))
  df_kegg_plot$Regulation <- factor(df_kegg_plot$Regulation, levels = c("Up-Regulated", "Down-Regulated"))
  
  p2 <- ggplot(df_kegg_plot, aes(x = Score, y = Description, fill = Regulation)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.25) +
    geom_text(aes(label = sprintf("Count = %d", Count)), hjust = -0.1, size = 3.2, fontface = "bold") +
    facet_wrap(~ Regulation, scales = "free_y", ncol = 1) +
    scale_fill_manual(values = c("Up-Regulated" = "#E41A1C", "Down-Regulated" = "#377EB8"), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(
      title = "Enriched KEGG Pathways: Validated Tier 1 Gold Biomarkers",
      subtitle = "Top enriched canonical pathways for UP and DOWN DEmRNAs (-log10 adjusted P-value)",
      x = "-log10(Adjusted P-value)",
      y = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9.5, color = "gray30"),
      strip.background = element_rect(fill = "gray92", color = "black"),
      strip.text = element_text(face = "bold", size = 11),
      axis.text.y = element_text(face = "bold", size = 9.5),
      panel.grid.minor = element_blank()
    )
  
  ggsave(file.path(PLT_DIR, "module_2_04_kegg_pathway_barplot_up_vs_down.pdf"), p2, width = 10, height = 8)
  ggsave(file.path(PLT_DIR, "module_2_04_kegg_pathway_barplot_up_vs_down.png"), p2, width = 10, height = 8, dpi = 300)
  cat("Plot 2 saved.\n")
}

# --- Plot 3: GSEA KEGG Running Enrichment Score Plot ---
cat("Generating Plot 3: GSEA KEGG Running Enrichment Score Plot...\n")
if (!is.null(gsea_kegg) && nrow(as.data.frame(gsea_kegg)) > 0) {
  gsea_df <- as.data.frame(gsea_kegg)
  top_act  <- gsea_df %>% filter(NES > 0) %>% arrange(desc(NES)) %>% slice_head(n = 3)
  top_supp <- gsea_df %>% filter(NES < 0) %>% arrange(NES) %>% slice_head(n = 3)
  top_pathways <- c(top_act$ID, top_supp$ID)
  
  if (length(top_pathways) > 0) {
    p3 <- gseaplot2(gsea_kegg, geneSetID = top_pathways, pvalue_table = FALSE,
                    color = brewer.pal(max(3, min(8, length(top_pathways))), "Set1"),
                    title = "GSEA Ranked KEGG Pathways (17,968 Protein-Coding Universe)")
    
    pdf(file.path(PLT_DIR, "module_2_04_gsea_kegg_ridge_or_running_plot.pdf"), width = 11, height = 8.5)
    print(p3)
    dev.off()
    
    png(file.path(PLT_DIR, "module_2_04_gsea_kegg_ridge_or_running_plot.png"), width = 11, height = 8.5, units = "in", res = 300)
    print(p3)
    dev.off()
    cat("Plot 3 saved.\n")
  }
}

# --- Plot 4: DElncRNA Volcano Plot (Tumor_Cohort + GTEx N=316) ---
cat("Generating Plot 4: DElncRNA Volcano Plot...\n")
tcga_lnc_df$volcano_category <- "Not_Significant"
tcga_lnc_df$volcano_category[tcga_lnc_df$validation_tier == "Dual_Cohort_Concordant"] <- "Dual_Cohort_Concordant"
tcga_lnc_df$volcano_category[tcga_lnc_df$validation_tier == "TCGA_GTEx_PolyA_Validated"] <- "TCGA_GTEx_PolyA_Validated"

tcga_lnc_df$neg_log10_fdr <- -log10(pmax(tcga_lnc_df$tcga_max_fdr, 1e-50, na.rm = TRUE))

# Canonical & top lncRNAs to label
canonical_lncs <- c("HOTAIR", "PVT1", "H19", "MEG3", "MALAT1", "NEAT1", "CCAT1", "UCA1", "LINC00152")
top_val_labels <- tcga_lnc_df %>%
  filter(volcano_category != "Not_Significant") %>%
  filter(gene_name %in% canonical_lncs | gene_name %in% head(val_lncrnas$gene_name, 15)) %>%
  distinct(gene_name, .keep_all = TRUE)

volcano_colors <- c(
  "Dual_Cohort_Concordant"     = "#E41A1C", # Red
  "TCGA_GTEx_PolyA_Validated"  = "#377EB8", # Blue
  "Not_Significant"            = "#999999"  # Gray
)

p4 <- ggplot(tcga_lnc_df, aes(x = tcga_mean_lfc, y = neg_log10_fdr)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_vline(xintercept = c(-1.0, 1.0), linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_point(aes(color = volcano_category), alpha = 0.65, size = 1.6) +
  scale_color_manual(values = volcano_colors, name = "Validation Category") +
  geom_text_repel(data = top_val_labels, aes(label = gene_name),
                  size = 3.4, fontface = "bold", max.overlaps = 25,
                  box.padding = 0.4, point.padding = 0.2, segment.color = "grey30") +
  labs(
    title = "Poly(A)-Harmonized DElncRNAs: External Cohort (N = %d)",
    subtitle = sprintf("Highlighted: Dual-Cohort Concordant (N = %d) vs TCGA+GTEx Validated (N = %d) [|log2FC| >= 1.0, FDR < 0.05]",
                       sum(tcga_lnc_df$volcano_category == "Dual_Cohort_Concordant"),
                       sum(tcga_lnc_df$volcano_category == "TCGA_GTEx_PolyA_Validated")),
    x = "Tumor_Cohort + GTEx Consensus Mean Log2 Fold Change",
    y = "-log10(Maximum FDR across 3 Methods)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

ggsave(file.path(PLT_DIR, "module_2_04_delncrna_volcano_tcga_gtex.pdf"), p4, width = 9.5, height = 7)
ggsave(file.path(PLT_DIR, "module_2_04_delncrna_volcano_tcga_gtex.png"), p4, width = 9.5, height = 7, dpi = 300)
cat("Plot 4 saved.\n")

# ==============================================================================
# PART D: SAVE SERIALIZED RDS OBJECT
# ==============================================================================
cat("\nSaving RDS object to rds/module_2_04_enrichment_and_delncrna_objects.rds...\n")
saveRDS(list(
  # DElncRNA objects
  dds_lnc             = dds_lnc,
  dge_lnc             = dge_lnc,
  res_deseq_lnc       = res_deseq_lnc,
  res_edger_lnc       = res_edger_lnc,
  res_limma_lnc       = res_limma_lnc,
  res_gtex_lnc        = res_gtex_lnc,
  tcga_lnc_df         = tcga_lnc_df,
  val_lncrnas         = val_lncrnas,
  coex_sig            = coex_sig,
  summary_biotypes    = summary_biotypes,
  # Functional Enrichment objects
  ego_bp_up           = ego_bp_up,
  ego_bp_down         = ego_bp_down,
  ego_bp_all          = ego_bp_all,
  ego_cc_all          = ego_cc_all,
  ego_mf_all          = ego_mf_all,
  ekegg_up            = ekegg_up,
  ekegg_down          = ekegg_down,
  ekegg_all           = ekegg_all,
  gsea_kegg           = gsea_kegg
), file = file.path(RDS_DIR, "module_2_04_enrichment_and_delncrna_objects.rds"))
cat("RDS object saved successfully.\n")

cat("\n==============================================================================\n")
cat("MODULE 2, STEP 4 EXECUTION COMPLETE!\n")
cat("==============================================================================\n")
