# Tests of the nine age models of well 12/13-1 (Supplementary Fig. 12 and Supplementary Table 2) ####
# Each age model tunes the square-root uranium record; WaverideR::test_tuned then returns the precession constant k
# (19.5-23.5 kyr window), the significant astronomical peaks and the amplitude-modulation surrogate tests.
# Age models: the final power-following 405-kyr ridge (cons; data/12-13-1_age_model_final_full.csv), constant-rate
# TimeOpt (T), both on the record from 2744.4 m, and the alternative models in
# results/age_model_tests/alt_age_models_v6.rds, which were built and tested on the record from 2755.4 m.
# Run from the repository root: Rscript R/05_age_model_tests.R [cores = 2]
# Output: results/age_model_tests/age_model_tests_rerun.rds (the published run is age_model_tests_full_merged.rds)

source(file.path("R", "00_setup.R"))
suppressMessages({
  library(astrochron)
  library(WaverideR)
})
args <- commandArgs(TRUE)
cores <- if (length(args) >= 1) { as.integer(args[1]) } else { 2L }
out_dir <- file.path(res_dir, "age_model_tests")

tops_d <- tops_1213
URAN <- sqrtU_1213(2744.4)
URAN_alt <- sqrtU_1213(2755.4)
amod <- read.csv(file.path(data_dir, "12-13-1_age_model_final_full.csv"))
U_cons <- cbind(amod$time_kyr, URAN[, 2])

# TimeOpt optimum (constant sedimentation rate)
to <- timeOpt(dat = URAN, sedmin = 1, sedmax = 60, numsed = 500, fit = 2, fitModPwr = TRUE,
    targetE = c(405.7, 130.7, 123.8, 98.9, 94.9), roll = 10^4, output = 1, verbose = FALSE, genplot = FALSE)
sr_to <- to[which.max(to[, 4]), 1]
alt <- readRDS(file.path(out_dir, "alt_age_models_v6.rds"))
cps <- list(T = cbind(URAN[, 1], (URAN[, 1] - URAN[1, 1]) * 100 / sr_to), cons = cbind(URAN[, 1], U_cons[, 1]))
for (id in names(alt)) {
  cps[[id]] <- as.matrix(alt[[id]][, 1:2])
}
info <- data.frame(id = names(cps), technique = c("TimeOpt, constant sedimentation rate",
    "CWT ridge tracking (Morlet, w0 6), power-following ridge, noLow 0.05 (final, this study)",
    "Minimal tuning, Taner 60.75-243 m (minmax)", "Minimal tuning, Taner 35-60 m (max)", "Piecewise TimeOpt",
    "CWT ridge tracking, 40.5-56 m band", "CWT ridge tracking (Morlet, w0 6), first track",
    "Minimal tuning, Taner 40.5-81 m", "CWT ridge, dynamic programming 30-75 m",
    "CWT ridge tracking (Morlet, w0 10), noLow 0.1",
    "CWT ridge tracking (Morlet, w0 6), manual track (previous consensus)"), stringsAsFactors = FALSE)

run1 <- function(id, cps, URAN, URAN_alt, U_cons, tops_d) {
  cp <- cps[[id]]
  if (id == "cons") {
    ut <- U_cons
  } else if (id == "T") {
    ut <- astrochron::tune(URAN, controlPts = cp, extrapolate = TRUE, genplot = FALSE, verbose = FALSE)
  } else {
    ut <- astrochron::tune(URAN_alt, controlPts = cp, extrapolate = TRUE, genplot = FALSE, verbose = FALSE)
  }
  age <- function(z) {
    approx(cp[, 1], cp[, 2], z, rule = 2)$y
  }
  r <- tryCatch(WaverideR::test_tuned(ut, plot = FALSE, verbose = FALSE, constraints = NULL),
      error = function(e) {
        NULL
      })
  list(id = id, duration = diff(range(ut[, 1])), afb = age(tops_d["AFB"]), marl = age(tops_d["Eday_flag"]),
      orc = age(tops_d["Orcadia"]), res = r)
}

# PSOCK back-end (same code on Linux, macOS and Windows); one worker = plain loop
X <- as.list(info$id)
n_w <- min(cores, length(X), parallel::detectCores(logical = FALSE), na.rm = TRUE)
if (n_w < 2) {
  out <- vector("list", length(X))
  for (k in seq_along(X)) {
    out[k] <- list(run1(X[[k]], cps, URAN, URAN_alt, U_cons, tops_d))
  }
} else {
  cl <- parallel::makePSOCKcluster(n_w)
  invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages({
    library(astrochron)
    library(WaverideR)
  })))
  set.seed(1)
  parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1L))
  out <- parallel::parLapply(cl, X, run1, cps = cps, URAN = URAN, URAN_alt = URAN_alt, U_cons = U_cons,
      tops_d = tops_d)
  parallel::stopCluster(cl)
}
names(out) <- info$id
saveRDS(list(info = info, out = out, sr_to = sr_to), file.path(out_dir, "age_model_tests_rerun.rds"))
for (id in info$id) {
  cat(sprintf("%-5s duration %7.1f kyr, AFB-base Eday Marl %7.1f kyr\n", id, out[[id]]$duration,
      out[[id]]$afb - out[[id]]$marl))
}
