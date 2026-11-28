suppressPackageStartupMessages({
  library(tximport)
  library(rhdf5)
})

meta_file <- Sys.getenv("SAMPLESHEET", file.path(Sys.getenv("PROJECT_DIR", "./data"), "samplesheet.csv"))
tx2g_file <- Sys.getenv("TX2GENE", file.path(Sys.getenv("REF_DIR", "./reference"), "tx2gene.tsv"))
q_dir     <- Sys.getenv("QUANT_DIR", file.path(Sys.getenv("OUT_DIR", "./results"), "kallisto_quant"))
mat_dir   <- file.path(Sys.getenv("OUT_DIR", "./results"), "matrices")

meta <- read.csv(meta_file, stringsAsFactors = FALSE)
files <- file.path(q_dir, meta$sample_id, "abundance.tsv")
names(files) <- meta$sample_id
stopifnot(all(file.exists(files)))

tx2g_full <- read.delim(tx2g_file, stringsAsFactors = FALSE)
tx2gene   <- tx2g_full[, c("transcript_id", "gene_id")]

# Standard tximport (raw counts + length offset for DESeqDataSetFromTximport)
txi_raw <- tximport(files, type = "kallisto", tx2gene = tx2gene, ignoreTxVersion = FALSE, dropInfReps = TRUE)

# Length-scaled TPM counts (ideal for edgeR / limma-voom across mixed read lengths)
txi_lstpm <- tximport(files, type = "kallisto", tx2gene = tx2gene,
                      countsFromAbundance = "lengthScaledTPM", ignoreTxVersion = FALSE, dropInfReps = TRUE)

saveRDS(txi_raw,   file.path(mat_dir, "kallisto_tximport_raw.rds"))
saveRDS(txi_lstpm, file.path(mat_dir, "kallisto_tximport_lengthScaledTPM.rds"))

write.csv(round(txi_raw$counts),   file.path(mat_dir, "kallisto_gene_counts_raw.csv"), quote = FALSE)
write.csv(round(txi_lstpm$counts), file.path(mat_dir, "kallisto_gene_counts_lengthScaledTPM.csv"), quote = FALSE)
write.table(cbind(gene_id = rownames(txi_raw$abundance), round(txi_raw$abundance, 6)),
            file.path(mat_dir, "kallisto_gene_tpm_matrix.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Print quick StringTie vs Kallisto gene-count correlation sanity check
st_df <- read.csv(file.path(Sys.getenv("OUT_DIR", "./results"), "stringtie_quant/matrices/gene_count_matrix.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
st_ids <- sub("\\|.*$", "", st_df$gene_id)
st_mat <- as.matrix(st_df[, meta$sample_id])
rownames(st_mat) <- st_ids
if (any(duplicated(rownames(st_mat)))) st_mat <- rowsum(st_mat, group = rownames(st_mat))

common <- intersect(rownames(st_mat), rownames(txi_raw$counts))
cor_df <- data.frame(
  sample_id = meta$sample_id,
  cohort    = meta$cohort,
  spearman_st_vs_kal = sapply(meta$sample_id, function(s) {
    round(cor(log1p(st_mat[common, s]), log1p(txi_lstpm$counts[common, s]), method = "spearman"), 4)
  }),
  kallisto_genes_tpm_ge1 = colSums(txi_raw$abundance >= 1.0)
)
write.table(cor_df, file.path(mat_dir, "stringtie_vs_kallisto_cor.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== STRINGTIE vs KALLISTO PER-SAMPLE SPEARMAN CORRELATION (log1p counts) ===\n")
print(cor_df, row.names = FALSE)
cat(sprintf("\nTXIMPORT_PASS: %d genes summarized across %d samples (%d shared with StringTie).\n", nrow(txi_raw$counts), ncol(txi_raw$counts),
            nrow(txi_raw$counts), length(common)))
