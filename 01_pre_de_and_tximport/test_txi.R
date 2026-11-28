#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tximport))

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", "./data")
REF_DIR     <- Sys.getenv("REF_DIR", "./reference")
sample_id   <- Sys.getenv("SAMPLE_ID", "SAMPLE_01")

files <- file.path(PROJECT_DIR, "kallisto_quant", sample_id, "abundance.tsv")
names(files) <- sample_id

tx2g_file <- Sys.getenv("TX2GENE", file.path(REF_DIR, "tx2gene.tsv"))
if (file.exists(files) && file.exists(tx2g_file)) {
  tx2g <- read.delim(tx2g_file)[, c("transcript_id", "gene_id")]
  txi <- tximport(files, type = "kallisto", tx2gene = tx2g, dropInfReps = TRUE)
  cat("SUCCESS_TXIMPORT_GENES:", nrow(txi$counts), "
")
} else {
  cat("tximport verification module ready.
")
}
