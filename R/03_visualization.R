# ============================================================================
# 03_visualization.R
# Publication-style figures for the top differentially expressed genes:
#   - Volcano plot   (log2FC vs -log10 p, top genes labelled)
#   - MA plot        (mean expression vs log2FC)
#   - Heatmap        (row-scaled expression, samples annotated by group)
#   - PCA            (PC1 vs PC2 with 95% confidence ellipses)
#   - Violin/box     (distribution of the 6 strongest genes per group)
#
# Every figure is written to results/ as a PNG.
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})

# Make sure the DE results exist (allows running this script on its own).
if (!exists("res_de")) source("R/02_differential_expression.R")

results_dir <- "results"
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# --- Volcano plot -----------------------------------------------------------
volc_df <- dplyr::mutate(res_de, sig = t_FDR < 0.05)

volcano <- ggplot(volc_df, aes(log2FC, -log10(t_p), color = sig)) +
  geom_point(alpha = .6, size = 1.5) +
  geom_vline(xintercept = c(-1, 1), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  geom_point(data = subset(volc_df, gene %in% top_genes), size = 2.2) +
  ggrepel::geom_text_repel(
    data = subset(volc_df, gene %in% head(top_genes, 10)),
    aes(label = gene), max.overlaps = 20, size = 3
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal() +
  labs(title = "Volcano plot", x = "log2FC", y = "-log10(p)")
ggsave(file.path(results_dir, "volcano_plot.png"), volcano,
       width = 8, height = 6, dpi = 150)

# --- MA plot ----------------------------------------------------------------
ma_df <- data.frame(
  A = log2((res_de$mean_CAPS + res_de$mean_Control) / 2 + 1e-6),
  M = res_de$log2FC
)
ma_plot <- ggplot(ma_df, aes(A, M)) +
  geom_point(alpha = 0.5) +
  geom_hline(yintercept = c(-1, 1), linetype = 2) +
  theme_minimal() +
  labs(title = "MA plot", x = "Mean expression (log2)", y = "log2FC")
ggsave(file.path(results_dir, "ma_plot.png"), ma_plot,
       width = 8, height = 6, dpi = 150)

# --- Heatmap (top 30 genes, samples annotated by group) ---------------------
ann <- data.frame(Group = group)
rownames(ann) <- colnames(mat_top)

png(file.path(results_dir, "heatmap_top30.png"),
    width = 1200, height = 1000, res = 130)
pheatmap::pheatmap(
  mat_top, scale = "row", cluster_cols = TRUE, annotation_col = ann,
  main = paste0("Top ", length(top_genes), " Differentially Expressed Genes")
)
dev.off()

# --- PCA (top 30 genes) -----------------------------------------------------
pca     <- prcomp(df_pca, scale. = TRUE)
var_exp <- round(100 * (pca$sdev^2 / sum(pca$sdev^2))[1:2], 1)
pca_df  <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], group = group)

pca_plot <- ggplot(pca_df, aes(PC1, PC2, color = group)) +
  stat_ellipse(level = .95, linetype = 2) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA (Top 30 genes)",
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)"))
ggsave(file.path(results_dir, "pca_plot.png"), pca_plot,
       width = 8, height = 6, dpi = 150)

# --- Violin / box for the 6 strongest genes ---------------------------------
show_genes <- head(top_genes, 6)
long_df <- df_small[show_genes, , drop = FALSE] |>
  t() |> as.data.frame() |>
  dplyr::mutate(group = group, sample = rownames(df_pca)) |>
  tidyr::pivot_longer(cols = tidyselect::all_of(show_genes),
                      names_to = "gene", values_to = "expr")

violin <- ggplot(long_df, aes(group, expr, fill = group)) +
  geom_violin(trim = FALSE, alpha = .7) +
  geom_boxplot(width = .15, outlier.shape = NA) +
  facet_wrap(~ gene, scales = "free_y", ncol = 3) +
  theme_minimal() +
  labs(title = "Expression distributions (Top 6 genes)", x = "", y = "RPKM")
ggsave(file.path(results_dir, "violin_top6.png"), violin,
       width = 9, height = 6, dpi = 150)

cat("Saved figures (volcano, MA, heatmap, PCA, violin) to '",
    results_dir, "/'.\n", sep = "")
