#!/usr/bin/env Rscript
# ==============================================================================
# POLISH MODULE 2.04 GO DOTPLOT (UP VS DOWN)
# Enhancements:
# 1. 3 Distinct shapes + sizes for Gene Count tiers (Circle, Triangle, Square)
# 2. Unified "Gene Count Tier" legend
# 3. plot.title.position = "plot" + generous margins to eliminate title clipping
# ==============================================================================

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
})

cat("==============================================================================\n")
cat("POLISHING MODULE 2.04 GO DOTPLOT FIGURE\n")
cat("==============================================================================\n")

BASE_PROJECT <- Sys.getenv("PROJECT_DIR", "./data")
RESULTS_DIR  <- file.path(BASE_PROJECT, "results/module_2_04_delncrna_and_go_kegg_enrichment")
TAB_DIR      <- file.path(RESULTS_DIR, "tables")
PLT_DIR      <- file.path(RESULTS_DIR, "plots")

file_up   <- file.path(TAB_DIR, "module_2_04_go_enrichment_up.tsv")
file_down <- file.path(TAB_DIR, "module_2_04_go_enrichment_down.tsv")

if (!file.exists(file_up) || !file.exists(file_down)) {
  stop(sprintf("Input tables not found in %s", TAB_DIR))
}

cat("Loading GO enrichment tables...\n")
df_up_raw   <- read.delim(file_up, sep = "\t", stringsAsFactors = FALSE)
df_down_raw <- read.delim(file_down, sep = "\t", stringsAsFactors = FALSE)

# Filter to BP ontology if present and select Top 12 by p.adjust
df_up <- df_up_raw
if ("Ontology" %in% colnames(df_up)) {
  df_up <- df_up %>% filter(Ontology == "BP")
}
df_up <- df_up %>%
  arrange(p.adjust) %>%
  slice_head(n = 12) %>%
  mutate(Regulation = "Up-Regulated")

df_down <- df_down_raw
if ("Ontology" %in% colnames(df_down)) {
  df_down <- df_down %>% filter(Ontology == "BP")
}
df_down <- df_down %>%
  arrange(p.adjust) %>%
  slice_head(n = 12) %>%
  mutate(Regulation = "Down-Regulated")

df_plot <- bind_rows(df_up, df_down)

# Parse GeneRatio to numeric
df_plot$GeneRatio_num <- sapply(strsplit(df_plot$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))

# Create discrete Count_Tier factor
df_plot <- df_plot %>%
  mutate(
    Count_Tier = case_when(
      Count < 35 ~ "Low (< 35 genes)",
      Count <= 70 ~ "Moderate (35–70 genes)",
      Count > 70 ~ "High (> 70 genes)"
    ),
    Count_Tier = factor(Count_Tier, levels = c("Low (< 35 genes)", "Moderate (35–70 genes)", "High (> 70 genes)"))
  )

# Set regulation factor order
df_plot$Regulation <- factor(df_plot$Regulation, levels = c("Up-Regulated", "Down-Regulated"))

# Order description by Regulation and GeneRatio_num so highest ratio is on top within facet
df_plot <- df_plot %>%
  arrange(Regulation, GeneRatio_num)
df_plot$Description <- factor(df_plot$Description, levels = unique(df_plot$Description))

cat(sprintf("Prepared %d terms for plotting (%d Up-Regulated, %d Down-Regulated).\n",
            nrow(df_plot), sum(df_plot$Regulation == "Up-Regulated"), sum(df_plot$Regulation == "Down-Regulated")))

# Build publication plot
p <- ggplot(df_plot, aes(x = GeneRatio_num, y = Description)) +
  geom_point(aes(color = p.adjust, shape = Count_Tier, size = Count_Tier), alpha = 0.9) +
  facet_wrap(~ Regulation, scales = "free_y", ncol = 1) +
  scale_color_gradient(
    low = "#E41A1C",
    high = "#377EB8",
    name = "Adjusted P-value",
    trans = "log10",
    labels = trans_format("log10", math_format(10^.x))
  ) +
  scale_shape_manual(
    name = "Gene Count Tier",
    values = c(
      "Low (< 35 genes)" = 16,       # Solid Circle
      "Moderate (35–70 genes)" = 17, # Solid Triangle
      "High (> 70 genes)" = 15       # Solid Square
    )
  ) +
  scale_size_manual(
    name = "Gene Count Tier",
    values = c(
      "Low (< 35 genes)" = 3.5,
      "Moderate (35–70 genes)" = 4.8,
      "High (> 70 genes)" = 6.0
    )
  ) +
  guides(
    color = guide_colorbar(order = 1, barwidth = unit(1.0, "lines"), barheight = unit(5.0, "lines")),
    shape = guide_legend(order = 2, override.aes = list(alpha = 1, color = "black")),
    size = guide_legend(order = 2)
  ) +
  labs(
    title = "GO Biological Process Enrichment: Validated Tier 1 Gold DEmRNAs",
    subtitle = "Top 12 enriched GO-BP terms for Up- and Down-Regulated DEmRNAs (clusterProfiler, BH p.adj < 0.05)",
    x = "Gene Ratio (Enriched / Expected in Term)",
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 13.5, hjust = 0),
    plot.subtitle = element_text(size = 10, color = "gray25", hjust = 0, margin = margin(t = 3, b = 12)),
    plot.margin = margin(t = 12, r = 24, b = 12, l = 12),
    strip.background = element_rect(fill = "gray92", color = "black", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.y = element_text(face = "bold", size = 9.5, color = "black"),
    axis.text.x = element_text(size = 9.5, color = "black"),
    axis.title.x = element_text(face = "bold", size = 10.5, margin = margin(t = 8)),
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    legend.key = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linetype = "dashed", linewidth = 0.4)
  )

out_pdf <- file.path(PLT_DIR, "module_2_04_go_dotplot_up_vs_down.pdf")
out_png <- file.path(PLT_DIR, "module_2_04_go_dotplot_up_vs_down.png")

cat(sprintf("Saving polished PDF to: %s\n", out_pdf))
ggsave(out_pdf, p, width = 11.5, height = 8.5)

cat(sprintf("Saving polished 300 DPI PNG to: %s\n", out_png))
ggsave(out_png, p, width = 11.5, height = 8.5, dpi = 300)

cat("Polishing completed successfully!\n")
