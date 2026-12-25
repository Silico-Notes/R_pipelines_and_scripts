#!/usr/bin/env Rscript
# ==============================================================================
# Cancer-Agnostic Patient-Paired Pseudobulk Differential Expression (edgeR QL)
#
# Fits a paired generalized linear quasi-likelihood model (~ patient + group)
# on raw integer UMI pseudobulk count matrices using edgeR::filterByExpr,
# TMM normalization, robust dispersion estimation, and glmQLFit/glmQLFTest.
# Optionally computes paired patient-level pathway score comparisons.
# ==============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(edgeR)
  library(dplyr)
  library(tidyr)
})

option_list <- list(
  make_option(c("--counts-csv"), type = "character", default = NULL,
              help = "Raw integer UMI pseudobulk count matrix CSV (genes as rows, samples as columns).",
              metavar = "FILE"),
  make_option(c("--meta-csv"), type = "character", default = NULL,
              help = "Pseudobulk metadata CSV matching count columns (must include patient & group columns).",
              metavar = "FILE"),
  make_option(c("--outdir"), type = "character", default = NULL,
              help = "Output directory for DE and optional pathway summary tables.",
              metavar = "DIR"),
  make_option(c("--seed"), type = "integer", default = 42,
              help = "Random seed for reproducibility [default: %default]."),
  make_option(c("--sample-col"), type = "character", default = "pseudobulk_id",
              help = "Metadata column matching count matrix column names [default: %default]."),
  make_option(c("--patient-col"), type = "character", default = "sample_id",
              help = "Metadata column identifying paired patients/donors [default: %default]."),
  make_option(c("--group-col"), type = "character", default = "group",
              help = "Metadata column identifying within-patient contrast group [default: %default]."),
  make_option(c("--ref-group"), type = "character", default = "Low",
              help = "Reference level for --group-col [default: %default]."),
  make_option(c("--test-group"), type = "character", default = "High",
              help = "Test level for --group-col (logFC = test vs ref) [default: %default]."),
  make_option(c("--stage-col"), type = "character", default = NULL,
              help = "Optional metadata column for stage/condition filtering."),
  make_option(c("--keep-stages"), type = "character", default = NULL,
              help = "Optional comma-separated stage values to retain."),
  make_option(c("--pathway-scores-csv"), type = "character", default = NULL,
              help = "Optional per-cell pathway scores CSV (columns prefixed 'pw_') for paired patient-level tests.")
)

parser <- OptionParser(
  usage = "%prog --counts-csv FILE --meta-csv FILE --outdir DIR [options]",
  description = "Paired patient-level pseudobulk DE (~ patient + group) via edgeR quasi-likelihood.",
  option_list = option_list
)
opt <- parse_args(parser)

if (is.null(opt$`counts-csv`) || is.null(opt$`meta-csv`) || is.null(opt$outdir)) {
  print_help(parser)
  stop("ERROR: --counts-csv, --meta-csv, and --outdir are required.", call. = FALSE)
}

set.seed(opt$seed)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

log_msg <- function(msg) {
  cat(sprintf("[%s] [paired_pseudobulk_edger] %s\n", format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), msg))
}

log_msg(sprintf("Reading counts: %s", opt$`counts-csv`))
counts <- read.csv(opt$`counts-csv`, row.names = 1, check.names = FALSE)
meta <- read.csv(opt$`meta-csv`, stringsAsFactors = FALSE, check.names = FALSE)

req_cols <- c(opt$`sample-col`, opt$`patient-col`, opt$`group-col`)
missing_cols <- setdiff(req_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop(sprintf("ERROR: Missing required metadata columns: %s", paste(missing_cols, collapse = ", ")), call. = FALSE)
}

if (!is.null(opt$`stage-col`) && !is.null(opt$`keep-stages`)) {
  if (!(opt$`stage-col` %in% colnames(meta))) {
    stop(sprintf("ERROR: --stage-col '%s' not found in metadata.", opt$`stage-col`), call. = FALSE)
  }
  keep_vals <- trimws(unlist(strsplit(opt$`keep-stages`, ",")))
  meta <- meta %>% filter(.data[[opt$`stage-col`]] %in% keep_vals)
  log_msg(sprintf("Filtered to %s in [%s]: %d pseudobulk profiles remaining.",
                  opt$`stage-col`, paste(keep_vals, collapse = ", "), nrow(meta)))
}

# Restrict to paired patients containing both ref and test groups
meta <- meta %>% filter(.data[[opt$`group-col`]] %in% c(opt$`ref-group`, opt$`test-group`))
valid_pts <- meta %>%
  group_by(.data[[opt$`patient-col`]]) %>%
  summarise(n_grp = n_distinct(.data[[opt$`group-col`]]), .groups = "drop") %>%
  filter(n_grp == 2) %>%
  pull(1)
meta <- meta %>% filter(.data[[opt$`patient-col`]] %in% valid_pts)

if (length(valid_pts) < 2) {
  stop("ERROR: Fewer than 2 paired patients contain both reference and test groups.", call. = FALSE)
}

common_ids <- intersect(meta[[opt$`sample-col`]], colnames(counts))
meta <- meta[match(common_ids, meta[[opt$`sample-col`]]), , drop = FALSE]
counts <- as.matrix(counts[, common_ids, drop = FALSE])
storage.mode(counts) <- "numeric"
counts_int <- round(counts)
max_dev <- max(abs(counts - counts_int), na.rm = TRUE)
if (max_dev > 1e-6) {
  stop(sprintf("ERROR: Count matrix contains non-integer values (max deviation = %.4g).", max_dev), call. = FALSE)
}

patient_fac <- factor(meta[[opt$`patient-col`]])
group_fac <- factor(meta[[opt$`group-col`]], levels = c(opt$`ref-group`, opt$`test-group`))
design <- model.matrix(~ patient_fac + group_fac)
colnames(design)[ncol(design)] <- "group_effect"

y <- DGEList(counts = counts_int, group = group_fac)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = "group_effect")

tt <- topTags(qlf, n = Inf, sort.by = "PValue")$table
tt$gene_symbol <- rownames(tt)
tt$n_patients <- length(valid_pts)
tt$contrast <- sprintf("%s_vs_%s", opt$`test-group`, opt$`ref-group`)
tt$common_bcv <- sqrt(y$common.dispersion)
tt <- tt %>% select(gene_symbol, contrast, n_patients, common_bcv, logFC, logCPM, F, PValue, FDR)

de_out <- file.path(opt$outdir, "paired_pseudobulk_DE.csv")
write.csv(tt, de_out, row.names = FALSE)
log_msg(sprintf(
  "Completed edgeR QL | n_patients=%d | genes_tested=%d | common_BCV=%.4f | FDR<0.05=%d | Saved: %s",
  length(valid_pts), nrow(tt), sqrt(y$common.dispersion), sum(tt$FDR < 0.05, na.rm = TRUE), de_out
))

# Optional paired patient-level pathway score tests
if (!is.null(opt$`pathway-scores-csv`)) {
  log_msg(sprintf("Running paired pathway score tests on: %s", opt$`pathway-scores-csv`))
  cells <- read.csv(opt$`pathway-scores-csv`, stringsAsFactors = FALSE, check.names = FALSE)
  pw_cols <- grep("^pw_", colnames(cells), value = TRUE)
  if (length(pw_cols) == 0) {
    stop("ERROR: No columns prefixed 'pw_' found in --pathway-scores-csv.", call. = FALSE)
  }
  if (!(opt$`patient-col` %in% colnames(cells)) || !(opt$`group-col` %in% colnames(cells))) {
    stop("ERROR: --patient-col and --group-col must also exist in --pathway-scores-csv.", call. = FALSE)
  }
  sub_c <- cells %>%
    filter(.data[[opt$`group-col`]] %in% c(opt$`ref-group`, opt$`test-group`))
  if (!is.null(opt$`stage-col`) && !is.null(opt$`keep-stages`) && (opt$`stage-col` %in% colnames(sub_c))) {
    keep_vals <- trimws(unlist(strsplit(opt$`keep-stages`, ",")))
    sub_c <- sub_c %>% filter(.data[[opt$`stage-col`]] %in% keep_vals)
  }

  pw_rows <- lapply(pw_cols, function(pcol) {
    pm <- sub_c %>%
      group_by(pt = .data[[opt$`patient-col`]], grp = .data[[opt$`group-col`]]) %>%
      summarise(mean_score = mean(.data[[pcol]], na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(names_from = grp, values_from = mean_score) %>%
      filter(!is.na(.data[[opt$`test-group`]]), !is.na(.data[[opt$`ref-group`]]))
    hi <- pm[[opt$`test-group`]]
    lo <- pm[[opt$`ref-group`]]
    diff_v <- hi - lo
    t_res <- t.test(hi, lo, paired = TRUE)
    w_res <- wilcox.test(hi, lo, paired = TRUE, exact = FALSE)
    data.frame(
      pathway = sub("^pw_", "", pcol),
      n_patients = nrow(pm),
      mean_test = mean(hi),
      mean_ref = mean(lo),
      mean_diff = mean(diff_v),
      sd_diff = sd(diff_v),
      cohens_dz = mean(diff_v) / sd(diff_v),
      paired_t_stat = as.numeric(t_res$statistic),
      paired_t_p = t_res$p.value,
      ci95_low = t_res$conf.int[1],
      ci95_high = t_res$conf.int[2],
      wilcox_V = as.numeric(w_res$statistic),
      wilcox_p = w_res$p.value,
      direction = ifelse(mean(diff_v) > 0, "Up_in_Test", "Down_in_Test"),
      stringsAsFactors = FALSE
    )
  })
  pw_df <- bind_rows(pw_rows) %>%
    mutate(
      paired_t_fdr = p.adjust(paired_t_p, method = "BH"),
      wilcox_fdr = p.adjust(wilcox_p, method = "BH")
    )
  pw_out <- file.path(opt$outdir, "paired_pathway_scores.csv")
  write.csv(pw_df, pw_out, row.names = FALSE)
  log_msg(sprintf("Saved paired pathway scores (%d pathways): %s", nrow(pw_df), pw_out))
}
