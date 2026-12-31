# Master figure-generation script: reproduces ALL 30 figures (Main Figs 1-9 & SI Figs 1-21) and SI Tables 1-2 ####
# Run from the repository root:
#   Rscript R/run_all_figures.R --editable
#   Rscript R/run_all_figures.R --formats=png,svg,pdf --dpi=600
#   Rscript R/run_all_figures.R --editable --only=Fig01,Fig09,FigS18
#   Rscript R/run_all_figures.R --formats=png,svg,pdf,tif --dpi=600
#
# Editable workflow: every figure is written as a crisp 600-dpi PNG, an editable UTF-8 SVG
# (svglite with fix_text_size = FALSE, or pure-vector SVG for Figs 1, 8 and S20) and a vector PDF
# (cairo_pdf / Inkscape), ready for direct text/colour editing in Inkscape, Adobe Illustrator or Affinity Designer.

if (!file.exists(file.path("R", "00_setup.R"))) {
  stop("Run Rscript R/run_all_figures.R from the repository root.")
}

args <- commandArgs(trailingOnly = TRUE)
fmts <- "png,svg,pdf"
dpi  <- "600"
only <- ""
out_dir_override <- ""

for (a in args) {
  if (a %in% c("-h", "--help")) {
    cat(paste(
      "Usage: Rscript R/run_all_figures.R [options]",
      "  --editable              Export PNG + editable SVG + vector PDF (default)",
      "  --formats=png,svg,pdf   Comma-separated subset of: png, svg, pdf, tif",
      "  --dpi=600               Raster DPI for PNG/TIFF and PDF fallback (default: 600)",
      "  --only=Fig01,Fig09      Comma-separated figure IDs or basenames to rebuild",
      "  --out=figures           Output directory (default: figures)",
      sep = "\n"
    ), "\n")
    quit(save = "no", status = 0)
  } else if (a == "--editable") {
    fmts <- "png,svg,pdf"
  } else if (grepl("^--formats=", a)) {
    fmts <- sub("^--formats=", "", a)
  } else if (grepl("^--dpi=", a)) {
    dpi <- sub("^--dpi=", "", a)
  } else if (grepl("^--only=", a)) {
    only <- sub("^--only=", "", a)
  } else if (grepl("^--out=", a)) {
    out_dir_override <- sub("^--out=", "", a)
  }
}

Sys.setenv(
  ORCADIAN_FIG_FORMATS = fmts,
  ORCADIAN_FIG_DPI     = dpi,
  ORCADIAN_FIG_ONLY    = only
)
if (nzchar(out_dir_override)) {
  Sys.setenv(ORCADIAN_FIG_DIR = out_dir_override)
}

cat(sprintf("=== Orcadian Basin 30-figure build | formats=[%s] dpi=%s only=[%s] ===\n",
            fmts, dpi, if (nzchar(only)) only else "ALL"))

scripts <- list(
  list(file = "R/11_fig01_and_si20_maps.R",         figs = c("Fig01_setting", "FigS20_basin_well_control")),
  list(file = "R/08_figures_main.R",                figs = c("Fig02_logs", "Fig03_crossplots", "Fig04_pca_facies",
                                                             "Fig05_age_model", "Fig06_cycles_time",
                                                             "Fig07_phase_synthesis", "Fig09_events",
                                                             "FigS07_age_model", "FigS08_long_cycles",
                                                             "FigS09_cwt_accessory", "FigS10_cwt_petrophysics",
                                                             "FigS17_precession_k", "FigS18_earthmoon_illustrative")),
  list(file = "R/12_fig08_lake_model.R",            figs = c("Fig08_lake_model")),
  list(file = "R/10_figure_s1_wells.R",             figs = c("FigS01_correlation_AFB")),
  list(file = "R/09_figures_si.R",                  figs = c("FigS02_crossplots", "FigS03_lithology",
                                                             "FigS04_mrca", "FigS05_mrca_matrix",
                                                             "FigS06_qc_compaction_dlr", "FigS11_proxies_time",
                                                             "FigS12_lag1_dynot", "FigS13_water_balance_stacks",
                                                             "FigS14_stage_regimes_power",
                                                             "FigS15_electrofacies_stratigraphy",
                                                             "FigS16_inpefa_hierarchy", "FigS19_well_11-25-2")),
  list(file = "R/13_fig_s21_electrofacies_audit.R", figs = c("FigS21_electrofacies_basin_audit"))
)

want_any <- function(fvec) {
  if (!nzchar(only)) return(TRUE)
  toks <- tolower(trimws(strsplit(only, ",", fixed = TRUE)[[1]]))
  toks <- toks[nzchar(toks)]
  nms  <- tolower(fvec)
  pfxs <- sub("_.*$", "", nms)
  any(nms %in% toks | pfxs %in% toks)
}

t0 <- proc.time()[3]
rscript_bin <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

for (sc in scripts) {
  if (!want_any(sc$figs)) next
  cat(sprintf("\n>>> Running %s ...\n", sc$file))
  ts <- proc.time()[3]
  st <- system2(rscript_bin, shQuote(sc$file))
  if (st != 0L) {
    stop(sprintf("Script %s failed with exit code %d", sc$file, st))
  }
  cat(sprintf("<<< Finished %s in %.1f s\n", sc$file, proc.time()[3] - ts))
}

cat(sprintf("\n=== Build complete in %.1f s ===\n", proc.time()[3] - t0))
