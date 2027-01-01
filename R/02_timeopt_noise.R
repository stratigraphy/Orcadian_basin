# Same-rate noise calibration of TimeOpt (fit = 2) for square-root uranium of well 12/13-1 ####
# The record is evaluated under both a constant sedimentation rate ("const") and the relative sedimentation-rate
# history of a minimal tuning with only the mean rate free ("minimal"; pseudo-depth with the same thickness). The
# minimal tuning is independent of the CWT age model: Taner band-pass of 40.5-81 m in depth, maxima = 405-kyr tie
# points (model H of the age-model tests, results/age_model_tests/alt_age_models_v6.rds, built on the record from
# 2755.4 m and extended to 2744.4 m with the rate of its uppermost 20 m).
# TimeOpt scans 1-60 cm/kyr; at every trial rate the record's r2_opt is compared with that of noise series (AR(1)
# with the lag-1 autocorrelation of the detrended record, or power-law noise with its spectral slope) passed through
# TimeOpt with identical settings. Same-rate p = (number of noise r2_opt >= record + 1) / (n + 1).
# Run from the repository root: Rscript R/02_timeopt_noise.R [n_sim = 200] [cores = 2]
# Output: results/timeopt_noise/calib_shape_<shape>_<noise>.rds (Fig. 5 A, B; SI 3)

source(file.path("R", "00_setup.R"))
suppressMessages(library(astrochron))
args <- commandArgs(TRUE)
n_sim <- if (length(args) >= 1) { as.integer(args[1]) } else { 200L }
cores <- if (length(args) >= 2) { as.integer(args[2]) } else { 2L }
out_dir <- file.path(res_dir, "timeopt_noise")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

URAN <- sqrtU_1213(2744.4)
# Minimal tuning (Taner 40.5-81 m, model H), extended to the top of the record with the rate of its uppermost 20 m
mt <- readRDS(file.path(res_dir, "age_model_tests", "alt_age_models_v6.rds"))[["H"]]
s20 <- mt$depth <= min(mt$depth) + 20
v20 <- diff(range(mt$time[s20])) / diff(range(mt$depth[s20]))
t_min <- approx(mt$depth, mt$time, URAN[, 1], rule = 2)$y
up <- URAN[, 1] < min(mt$depth)
t_min[up] <- (URAN[up, 1] - min(mt$depth)) * v20
t_min <- t_min - min(t_min)
targetE <- c(405.7, 130.7, 123.8, 98.9, 94.9)

run_to <- function(d, targetE) {
  astrochron::timeOpt(dat = d, sedmin = 1, sedmax = 60, numsed = 100, fit = 2, fitModPwr = TRUE, targetE = targetE,
      roll = 10^4, output = 1, verbose = FALSE, genplot = FALSE)
}

# one noise series (seeded by its index, so serial and parallel runs give the same result)
one_sim <- function(i, z, rho, beta, null_type, targetE, run_to) {
  set.seed(2000 + i)
  npts <- nrow(z)
  dx <- z[2, 1] - z[1, 1]
  if (null_type == "ar1") {
    s <- astrochron::ar1(npts, dx, mean = 0, sdev = 1, rho = rho, genplot = FALSE, verbose = FALSE)
  } else {
    s <- astrochron::pwrLaw(npts, dx, mean = 0, sdev = 1, beta = beta, genplot = FALSE, verbose = FALSE)
  }
  s[, 1] <- z[, 1]
  run_to(s, targetE)[, 4]
}

# PSOCK back-end (same code on Linux, macOS and Windows); one worker = plain loop
par_run <- function(X, FUN, cores, ...) {
  cores <- min(as.integer(cores), length(X), parallel::detectCores(logical = FALSE), na.rm = TRUE)
  if (cores < 2) {
    out <- vector("list", length(X))
    for (k in seq_along(X)) {
      out[k] <- list(FUN(X[[k]], ...))
    }
    return(out)
  }
  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(astrochron)))
  parallel::parLapply(cl, X, FUN, ...)
}

calib <- function(shape, null_type) {
  if (shape == "minimal") {
    tt <- t_min
  } else {
    tt <- URAN[, 1] - URAN[1, 1]
  }
  thick <- diff(range(URAN[, 1]))
  pseudo <- URAN[1, 1] + (tt - min(tt)) / diff(range(tt)) * thick
  dat <- linterp(cbind(pseudo, URAN[, 2]), 0.1524, genplot = FALSE, verbose = FALSE)
  obs <- run_to(dat, targetE)
  z <- dat
  z[, 2] <- residuals(lm(z[, 2] ~ z[, 1]))
  z[, 2] <- (z[, 2] - mean(z[, 2])) / sd(z[, 2])
  npts <- nrow(z)
  rho <- sum(z[1:(npts - 1), 2] * z[2:npts, 2]) / sum(z[, 2]^2)
  sp <- periodogram(z, output = 1, verbose = FALSE, genplot = FALSE)
  sp2 <- data.frame(cbind(sp[, 1], sp[, 3]))
  sp2 <- sp2[-nrow(sp2), ]
  beta <- pwrLawFit(sp2, output = 2, verbose = FALSE, genplot = FALSE)[, 1]
  sims <- par_run(seq_len(n_sim), one_sim, cores, z = z, rho = rho, beta = beta, null_type = null_type,
      targetE = targetE, run_to = run_to)
  M <- do.call(rbind, sims)
  pr <- numeric(ncol(M))
  zs <- numeric(ncol(M))
  for (j in seq_len(ncol(M))) {
    pr[j] <- (sum(M[, j] >= obs[j, 4]) + 1) / (nrow(M) + 1)
    zs[j] <- (obs[j, 4] - mean(M[, j])) / sd(M[, j])
  }
  res <- data.frame(rate = obs[, 1], r2env = obs[, 2], r2pwr = obs[, 3], r2opt = obs[, 4], p = pr, z = zs)
  f <- file.path(out_dir, paste0("calib_shape_", shape, "_", null_type, ".rds"))
  saveRDS(list(res = res, M = M, rho = rho), f)
  cat(sprintf("%s, %s noise: highest r2_opt at %.1f cm/kyr (same-rate p %.3f); lowest p %.3f at %.1f cm/kyr\n",
      shape, null_type, res$rate[which.max(res$r2opt)], res$p[which.max(res$r2opt)], min(res$p),
      res$rate[which.min(res$p)]))
  invisible(res)
}

calib("const", "ar1")
calib("const", "pl")
calib("minimal", "ar1")
calib("minimal", "pl")
