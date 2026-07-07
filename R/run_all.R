# ============================================================================
# run_all.R
# Runs the whole CAPS RNA-seq pipeline end to end.
#
# Usage (from the project root):
#   Rscript R/run_all.R
# or inside an R session:
#   source("R/run_all.R")
#
# Run R/00_install_packages.R once beforehand to install dependencies.
# ============================================================================

message("== Step 1/4: download data ==")
source("R/01_download_data.R")

message("== Step 2/4: differential expression ==")
source("R/02_differential_expression.R")

message("== Step 3/4: visualization ==")
source("R/03_visualization.R")

message("== Step 4/4: classification ==")
source("R/04_classification.R")

message("== Done. All outputs are in results/. ==")
