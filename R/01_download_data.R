# ============================================================================
# 01_download_data.R
# Downloads the RNA-seq expression matrix (RPKM) for GSE57253 from NCBI GEO
# and loads it into `df_raw`.
#
# Dataset: GSE57253 -- CAPS patients vs healthy controls.
# The supplementary file is gzipped on GEO; we download it, unzip it once,
# and cache the result under data/ so re-runs are instant.
# ============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(R.utils)
})

# --- Paths (relative to the project root) -----------------------------------
data_dir <- "data"
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

gz_path  <- file.path(data_dir, "GSE57253_rpkm.txt.gz")
txt_path <- file.path(data_dir, "GSE57253_rpkm.txt")

# GEO supplementary-file download URL (single line -- do not wrap).
data_url <- paste0(
  "https://www.ncbi.nlm.nih.gov/geo/download/",
  "?acc=GSE57253&format=file",
  "&file=GSE57253_140225_140305_130716_RNA-Seq_results.transcript.rpkm.txt.gz"
)

# --- Download + unzip (only if we don't already have the text file) ---------
if (!file.exists(txt_path)) {
  message("Downloading GSE57253 expression matrix from GEO ...")
  download.file(data_url, destfile = gz_path, mode = "wb")
  R.utils::gunzip(gz_path, destname = txt_path, overwrite = TRUE, remove = FALSE)
} else {
  message("Using cached data file: ", txt_path)
}

# The first line of this GEO file is a header banner, so we skip it.
df_raw <- readr::read_tsv(txt_path, skip = 1, show_col_types = FALSE)

message("Loaded expression matrix: ",
        nrow(df_raw), " rows x ", ncol(df_raw), " columns.")
