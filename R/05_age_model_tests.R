# Tests of the nine age models of well 12/13-1 (Supplementary Table 2) ####
# Each age model tunes the square-root uranium record; WaverideR::test_tuned then returns the precession constant k
# (19.5-23.5 kyr window), the significant astronomical peaks and the amplitude-modulation correlations.
# Age models: all nine models (final tracked 405-kyr ridge cons, constant-rate TimeOpt T, and the alternative
# models in results/age_model_tests/alt_age_models_v6.rds) are harmonised onto the full 2744.4-3389.3 m record
# (extending alternatives built from 2755.4 m smoothly up to 2744.4 m using their uppermost 20-m mean rate).
# Run from the repository root: Rscript R/05_age_model_tests.R [cores = 2]
# Output: results/age_model_tests/age_model_tests_full_merged.rds (and age_model_tests_rerun.rds)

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
amod <- read.csv(file.path(data_dir, "12-13-1_age_model_final_full.csv"))
U_cons <- cbind(amod$time_kyr, URAN[, 2])

# TimeOpt optimum (constant sedimentation rate)
to <- timeOpt(dat = URAN, sedmin = 1, sedmax = 60, numsed = 500, fit = 2, fitModPwr = TRUE,
    targetE = c(405.7, 130.7, 123.8, 98.9, 94.9), roll = 10^4, output = 1, verbose = FALSE, genplot = FALSE)
sr_to <- to[which.max(to[, 4]), 1]
alt <- readRDS(file.path(out_dir, "alt_age_models_v6.rds"))
extend_to_top <- function(df, z_top = 2744.4) {
  d <- df$depth; t <- df$time
  if (min(d) <= z_top + 1e-3) return(cbind(d, t - min(t)))
  s20 <- d <= min(d) + 20
  v20 <- diff(range(t[s20])) / diff(range(d[s20]))
  t_top <- t[1] - (d[1] - z_top) * v20
  d2 <- c(z_top, d)
  t2 <- c(t_top, t) - t_top
  cbind(d2, t2)
}
cps <- list(T = cbind(URAN[, 1], (URAN[, 1] - URAN[1, 1]) * 100 / sr_to), cons = cbind(URAN[, 1], U_cons[, 1]))
for (id in names(alt)) {
  cps[[id]] <- extend_to_top(alt[[id]], z_top = URAN[1, 1])
}
info <- data.frame(id = names(cps), technique = c("TimeOpt, constant sedimentation rate",
    "CWT ridge tracking (Morlet, w0 6), with condensed cycle, noLow 0.05 (final, this study)",
    "Minimal tuning, Taner 60.75-243 m (minmax)", "Minimal tuning, Taner 35-60 m (max)", "Piecewise TimeOpt",
    "CWT ridge tracking, 40.5-56 m band", "CWT ridge tracking (Morlet, w0 6), alternative path",
    "Minimal tuning, Taner 40.5-81 m", "CWT ridge, automated 30-75 m band",
    "CWT ridge tracking (Morlet, w0 10), noLow 0.1",
    "CWT ridge tracking (Morlet, w0 6), without condensed cycle"), stringsAsFactors = FALSE)

run1 <- function(id, cps, URAN, U_cons, tops_d) {
  cp <- cps[[id]]
  if (id == "cons") {
    ut <- U_cons
  } else {
    ut <- astrochron::tune(URAN, controlPts = cp, extrapolate = TRUE, genplot = FALSE, verbose = FALSE)
  }
  age <- function(z) {
    approx(cp[, 1], cp[, 2], z, rule = 2)$y
  }
  r <- tryCatch(WaverideR::test_tuned(ut, plot = FALSE, verbose = FALSE, n_surr = 20, constraints = NULL),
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
    out[k] <- list(run1(X[[k]], cps, URAN, U_cons, tops_d))
  }
} else {
  cl <- parallel::makePSOCKcluster(n_w)
  invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages({
    library(astrochron)
    library(WaverideR)
  })))
  set.seed(1)
  parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1L))
  out <- parallel::parLapply(cl, X, run1, cps = cps, URAN = URAN, U_cons = U_cons,
      tops_d = tops_d)
  parallel::stopCluster(cl)
}
names(out) <- info$id
res_bundle <- list(info = info, out = out, sr_to = sr_to)
saveRDS(res_bundle, file.path(out_dir, "age_model_tests_full_merged.rds"))
saveRDS(res_bundle, file.path(out_dir, "age_model_tests_rerun.rds"))
for (id in info$id) {
  cat(sprintf("%-5s duration %7.1f kyr, AFB-base Eday Marl %7.1f kyr\n", id, out[[id]]$duration,
      out[[id]]$afb - out[[id]]$marl))
}
