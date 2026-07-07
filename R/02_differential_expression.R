# ============================================================================
# 02_differential_expression.R
# Cleans the expression matrix, selects the 12 samples of interest
# (6 CAPS + 6 Control), and computes per-gene differential-expression
# statistics: log2 fold change, t-test, Wilcoxon, FDR correction and
# Cohen's d effect size.
#
# Produces (in the global environment, for later steps):
#   df_small   -- cleaned expression matrix (genes x 12 samples)
#   group      -- factor: Control / CAPS
#   res_de     -- full results table, ranked by significance
#   top_genes  -- names of the 30 most differentially expressed genes
#   mat_top    -- expression matrix restricted to top_genes
#   df_pca     -- transposed top-gene matrix (samples x genes) for ML / PCA
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
})

# Make sure the data is loaded (allows running this script on its own).
if (!exists("df_raw")) source("R/01_download_data.R")

results_dir <- "results"
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

# --- Select the 12 samples of interest --------------------------------------
# 6 CAPS patients and 6 healthy controls, identified by their column names.
caps_cols <- c("s01", "s02", "s03", "s04", "s05", "s06")
ctrl_cols <- c("s28", "s29", "s30", "s31", "s34", "s35")
sample_cols <- c(caps_cols, ctrl_cols)

missing_cols <- setdiff(sample_cols, colnames(df_raw))
if (length(missing_cols) > 0) {
  stop("Missing expected sample columns: ", paste(missing_cols, collapse = ", "))
}

# --- Clean the matrix -------------------------------------------------------
df_small <- as.data.frame(df_raw[, c("Symbol", sample_cols)])
df_small <- df_small[!is.na(df_small$Symbol) & nzchar(df_small$Symbol), ]
rownames(df_small) <- make.names(df_small$Symbol, unique = TRUE)
df_small$Symbol <- NULL

# Coerce to numeric and keep only genes with finite values in every sample.
df_small[] <- lapply(df_small, function(x) suppressWarnings(as.numeric(x)))
df_small <- df_small[apply(df_small, 1, function(x) all(is.finite(x))), ]

group   <- factor(c(rep("CAPS", 6), rep("Control", 6)),
                  levels = c("Control", "CAPS"))
cap_idx  <- 1:6
ctrl_idx <- 7:12

cat("Matrix dimensions (genes x samples):",
    nrow(df_small), "x", ncol(df_small), "\n")

# --- Per-gene statistics ----------------------------------------------------
mean_caps <- rowMeans(df_small[, cap_idx,  drop = FALSE])
mean_ctrl <- rowMeans(df_small[, ctrl_idx, drop = FALSE])

# log2 fold change with a small pseudocount to avoid division by zero.
log2fc <- log2((mean_caps + 1e-6) / (mean_ctrl + 1e-6))

# Safe test wrapper: returns NA instead of crashing on degenerate genes
# (e.g. zero variance in one group).
safe_p <- function(test_fun, x, y) {
  tryCatch(test_fun(x, y)$p.value, error = function(e) NA_real_)
}

t_p <- apply(df_small, 1, function(x) safe_p(t.test,      x[cap_idx], x[ctrl_idx]))
w_p <- apply(df_small, 1, function(x) safe_p(wilcox.test, x[cap_idx], x[ctrl_idx]))

t_fdr <- p.adjust(t_p, method = "fdr")
w_fdr <- p.adjust(w_p, method = "fdr")

# Cohen's d effect size (pooled standard deviation).
cohen_d <- function(x, y) {
  x <- as.numeric(x); y <- as.numeric(y)
  nx <- length(x); ny <- length(y)
  sp <- sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (nx + ny - 2))
  (mean(x) - mean(y)) / sp
}
d_eff <- vapply(
  seq_len(nrow(df_small)),
  function(i) cohen_d(df_small[i, cap_idx, drop = TRUE],
                      df_small[i, ctrl_idx, drop = TRUE]),
  numeric(1)
)

# --- Assemble and rank the results table ------------------------------------
res_de <- data.frame(
  gene         = rownames(df_small),
  mean_CAPS    = mean_caps,
  mean_Control = mean_ctrl,
  log2FC       = log2fc,
  t_p          = t_p,  t_FDR = t_fdr,
  w_p          = w_p,  w_FDR = w_fdr,
  cohens_d     = d_eff,
  check.names  = FALSE
)
res_de <- dplyr::arrange(res_de, t_FDR, dplyr::desc(abs(log2FC)))

cat("\n[TABLE] Total genes tested:", nrow(res_de), "\n")
print(utils::head(res_de, 10))

# --- Top 30 differentially expressed genes ----------------------------------
topN      <- 30
top_genes <- res_de$gene[1:topN]
mat_top   <- df_small[top_genes, , drop = FALSE]
df_pca    <- t(mat_top)   # samples x genes -- reused by PCA and the classifiers

# --- Save the results table -------------------------------------------------
write.csv(res_de,
          file.path(results_dir, "differential_expression_full.csv"),
          row.names = FALSE)
write.csv(res_de[res_de$gene %in% top_genes, ],
          file.path(results_dir, "top30_differential_genes.csv"),
          row.names = FALSE)

cat("\nSaved DE tables to '", results_dir, "/'.\n", sep = "")
