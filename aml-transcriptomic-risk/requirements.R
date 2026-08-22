# ============================================================
# requirements.R — install all packages needed for this pipeline
# Run once before sourcing any R/ script
# ============================================================

cran_pkgs <- c(
  "data.table", "dplyr", "tibble", "survival",
  "glmnet", "survminer", "broom", "ggplot2", "scales"
)

new_cran <- cran_pkgs[!cran_pkgs %in% installed.packages()[, "Package"]]
if (length(new_cran)) install.packages(new_cran)

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

bioc_pkgs <- c("limma", "clusterProfiler", "org.Hs.eg.db")
new_bioc  <- bioc_pkgs[!bioc_pkgs %in% installed.packages()[, "Package"]]
if (length(new_bioc)) BiocManager::install(new_bioc)

message("All packages ready.")
