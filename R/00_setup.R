# Shared settings for all scripts: folders, input file names, package checks and the LAS reader ####
# Every script is run from the repository root, e.g. Rscript R/08_figures_main.R

if (!file.exists(file.path("R", "00_setup.R"))) {
  stop("Run the scripts from the repository root (the folder that holds README.md and R/).")
}
root_dir  <- normalizePath(".", winslash = "/")
data_dir  <- file.path(root_dir, "data")
raw_dir   <- file.path(data_dir, "raw")
res_dir   <- file.path(root_dir, "results")
fig_dir   <- file.path(root_dir, "figures")
large_dir <- file.path(root_dir, "data_large")
img_dir   <- file.path(root_dir, "images")
for (d in c(res_dir, fig_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# Wireline logs from the North Sea Transition Authority National Data Repository (see data/raw/README.md)
las_1213 <- "12_13-_1_jwl_JWL_FILE_1679409.las"
las_1125 <- "11_25-_2_jwl_JWL_FILE_304169562.las"

# Illustrator artwork of Figs 1 and 8 (not part of the repository; the published figures are in figures/)
ai_fig1 <- file.path(img_dir, "geological setting.ai")
ai_fig8 <- file.path(img_dir, "Lake setting insol_2.ai")

# Formation tops of well 12/13-1 (Marshall et al. 2019, table 2; m subsea plus kelly bushing 25.0 m)
kb_1213 <- 25.0
tops_1213 <- c(Eday_marl = 2719.4, Eday_flag = 2824.9, Eday_sst = 2902.6, Orcadia = 2946.8, AFB = 3303.4) + kb_1213

# Packages: WaverideR 0.6.0 or later (GitHub: remotes::install_github("stratigraphy/WaverideR")) and astrochron
need_pkg <- function(pkg, min_version = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package ", pkg, " is missing; see README.md (Software).")
  }
  if (!is.null(min_version) && utils::packageVersion(pkg) < min_version) {
    stop("Package ", pkg, " ", min_version, " or later is needed (installed: ", utils::packageVersion(pkg), ").")
  }
  invisible(TRUE)
}
need_pkg("WaverideR", "0.6.0")
need_pkg("astrochron")

need_file <- function(f, how) {
  if (!file.exists(f)) {
    stop(f, " not found. ", how)
  }
  invisible(f)
}

# LAS 2.0 reader: curve names from the ~C section, data from the ~A section, NULL values set to NA
read_las <- function(file) {
  need_file(file, "Download the LAS files listed in data/raw/README.md from the NSTA National Data Repository.")
  raw <- readLines(file, warn = FALSE)
  null_line <- raw[grepl("^\\s*NULL\\s*\\.", raw)]
  null_value <- as.numeric(regmatches(null_line, regexpr("-?\\d+\\.?\\d*", null_line)))
  cs <- which(grepl("^\\s*~C", raw, ignore.case = TRUE))
  ds <- which(grepl("^\\s*~A", raw, ignore.case = TRUE))
  cl <- trimws(raw[(cs + 1):(ds - 1)])
  cl <- cl[!grepl("^#", cl) & cl != ""]
  nm <- gsub("\\.+$", "", make.names(sub("\\..*$", "", cl)))
  d <- read.table(text = raw[(ds + 1):length(raw)], fill = TRUE)
  k <- seq_len(min(ncol(d), length(nm)))
  names(d)[k] <- trimws(nm[k])
  d[d == null_value] <- NA
  d
}

# Square-root uranium of well 12/13-1 on its native 0.1524-m (0.5-ft) depth grid from the top of the record (interpolating only missing samples)
sqrtU_1213 <- function(rec_top = 2744.4) {
  las <- read_las(file.path(raw_dir, las_1213))
  las$URAN[las$URAN < 0] <- 0
  x <- cbind(las$DEPT * 0.3048, sqrt(las$URAN))
  x <- x[x[, 1] >= rec_top, ]
  astrochron::linterp(na.omit(x), 0.1524, genplot = FALSE, verbose = FALSE)
}
