# One-step package installer for reproducing all analyses and all 30 editable figures ####
# Run from the repository root: Rscript R/install_packages.R

cran_pkgs <- c(
  "astrochron", "remotes", "mclust", "sf", "dplyr", "tidyr", "readr",
  "ggplot2", "jsonlite", "svglite", "ragg", "png", "tiff"
)

missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) {
  message("Installing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
} else {
  message("All required CRAN packages are already installed.")
}

if (!requireNamespace("WaverideR", quietly = TRUE) || utils::packageVersion("WaverideR") < "0.6.0") {
  message("Installing WaverideR (>= 0.6.0) from GitHub (stratigraphy/WaverideR)...")
  remotes::install_github("stratigraphy/WaverideR")
} else {
  message("WaverideR ", utils::packageVersion("WaverideR"), " is already installed.")
}

message("Done. Run: Rscript R/run_all_figures.R --editable")
