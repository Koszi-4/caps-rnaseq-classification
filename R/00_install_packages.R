# ============================================================================
# 00_install_packages.R
# Installs every package used by the CAPS RNA-seq pipeline.
# Run this once before the first analysis. Safe to re-run (skips what exists).
# ============================================================================

required_packages <- c(
  "readr",        # fast TSV/CSV import
  "dplyr",        # data wrangling
  "tidyr",        # reshaping (pivot_longer)
  "ggplot2",      # plotting
  "ggrepel",      # non-overlapping text labels on the volcano plot
  "pheatmap",     # heatmaps
  "randomForest", # Random Forest classifier
  "e1071",        # SVM classifier
  "pROC",         # ROC curves / AUC
  "PRROC",        # Precision-Recall curves / AUC
  "R.utils"       # gunzip() for the downloaded data
)

# Optional: used only for the extra caret-based cross-validation (step 05).
optional_packages <- c("caret", "recipes")

install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing: ", paste(missing, collapse = ", "))
    # Default dependencies (Depends/Imports/LinkingTo) are enough to run the
    # pipeline; we deliberately skip the heavy "Suggests" tree.
    install.packages(missing, repos = "https://cloud.r-project.org")
  } else {
    message("All packages already installed: ", paste(pkgs, collapse = ", "))
  }
}

install_if_missing(required_packages)
install_if_missing(optional_packages)
