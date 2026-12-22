# Final age model of well 12/13-1: power-following 405-kyr ridge in the depth CWT of square-root uranium ####
# The ridge is the dynamic-programming (Viterbi) path through ln(power / P95), where P95 is the 95th percentile of
# 50 red-noise CWT simulations, with a quadratic penalty lambda on log-period jumps, inside 0.5-2 times the preliminary
# AstroGeoFit rate guide. Points outside 0.8-1.2 times the local tracked period are removed and interpolated
# (WaverideR::completed_series), the curve is smoothed (LOWESS span 0.05, astrochron::noLow) and converted to
# floating time with 405 kyr per tracked period (WaverideR::curve2time). lambda = 8 gives the final model.
# Thin 405-kyr cycle: at 3190-3215 m the ridge is restricted to 14-23 m. There the sedimentation rate drops and the
# 405-kyr cycle thins to ~18 m (implied ~100-kyr cycle ~4.5 m, on the strong 4-5 m ridge); without the restriction
# the path stays on the ~45 m ridge and skips one 405-kyr cycle (Supplementary section 4).
# Run from the repository root: Rscript R/01_age_model.R
# Output: results/age_model/12-13-1_age_model_rerun.csv (compare with data/12-13-1_age_model_final_full.csv) and
# results/age_model/12-13-1_ridge_tracks.rds (lambda 0.5, 2 and 8).

source(file.path("R", "00_setup.R"))
suppressMessages({
  library(astrochron)
  library(WaverideR)
})
out_dir <- file.path(res_dir, "age_model")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Square-root uranium, native 0.1524-m (0.5-ft) grid from the top of the record (2744.4 m)
URAN <- sqrtU_1213(2744.4)

# Preliminary AstroGeoFit rate guide: running-median rate, converted to the expected 405-kyr thickness
m <- read.csv(file.path(data_dir, "12-13-1_astrogeofit_rate_guide.csv"))
v <- 100 * diff(m$depth_m) / pmax(diff(m$time_kyr), 1e-6)
v <- exp(stats::runmed(log(v), 201))
zg <- seq(ceiling(min(URAN[, 1])), floor(max(URAN[, 1])), by = 5)
guide <- data.frame(depth = zg, period = 405 * approx(m$depth_m[-1], v, zg, rule = 2)$y / 100)

# Depth CWT (Morlet, omega_0 = 6) and red-noise 95th percentile per period
wt <- analyze_wavelet(URAN, lowerPeriod = 0.5, upperPeriod = 512, omega_nr = 6, verbose = FALSE)
set.seed(2026)
rn <- model_red_noise_wt(wavelet = wt, n_simulations = 50, run_multicore = FALSE, verbose = FALSE)
rn95 <- numeric(nrow(rn))
for (j in seq_len(nrow(rn))) {
  rn95[j] <- quantile(rn[j, ], 0.95)
}
xx <- wt$x
per <- wt$Period
L <- log(sweep(wt$Power, 1, rn95, "/"))
step <- seq(1, length(xx), by = max(1L, round(1 / median(diff(xx)))))
g <- approx(guide$depth, guide$period, xx[step], rule = 2)$y
band <- which(per >= 0.5 * min(g) & per <= 2 * max(g))
lpb <- log(per[band])
E <- matrix(0, length(step), length(band))
for (i in seq_along(step)) {
  e <- L[band, step[i]]
  e[per[band] < 0.5 * g[i] | per[band] > 2 * g[i]] <- -1e6
  E[i, ] <- e
}
# Thin 405-kyr cycle at 3190-3215 m: only periods of 14-23 m are allowed in this window
thin_win <- c(3190, 3215)
rw <- which(xx[step] >= thin_win[1] & xx[step] <= thin_win[2])
E[rw, per[band] > 23 | per[band] < 14] <- -1e6

# Viterbi path with a quadratic penalty on log-period jumps
viterbi <- function(E, lam) {
  n <- nrow(E)
  S <- ncol(E)
  Tm <- -lam * outer(lpb, lpb, "-")^2 / 0.01
  vv <- E[1, ]
  bp <- matrix(0L, n, S)
  for (i in 2:n) {
    M <- vv + Tm
    for (s in seq_len(S)) {
      bp[i, s] <- which.max(M[, s])
    }
    vv <- E[i, ] + M[cbind(bp[i, ], seq_len(S))]
  }
  p <- integer(n)
  p[n] <- which.max(vv)
  for (i in n:2) {
    p[i - 1] <- bp[i, p[i]]
  }
  p
}

res <- list()
for (lam in c(0.5, 2, 8)) {
  p <- viterbi(E, lam)
  pts <- data.frame(depth = xx[step], period = per[band][p])
  cs <- completed_series(scalogram = wt, tracked_curve = pts[seq(1, nrow(pts), 5), ], period_up = 1.2,
      period_down = 0.8, extrapolate = TRUE, genplot = FALSE)
  sm <- noLow(cs, smooth = 0.05, output = 2, genplot = FALSE, verbose = FALSE)
  tm <- curve2time(tracked_cycle_curve = sm, tracked_cycle_period = 405, genplot = FALSE)
  res[[as.character(lam)]] <- list(sm = sm, tm = tm, dur = max(tm[, 2]) - min(tm[, 2]))
  cat(sprintf("lambda %g: duration %.1f kyr\n", lam, max(tm[, 2]) - min(tm[, 2])))
}
saveRDS(list(res = res, URAN = URAN, guide = guide, rn95 = rn95), file.path(out_dir, "12-13-1_ridge_tracks.rds"))

# Final model (lambda = 8): depth, floating time, sedimentation rate and tracked 405-kyr period
fin <- res[["8"]]
p405 <- approx(fin$sm[, 1], fin$sm[, 2], URAN[, 1], rule = 2)$y
am <- data.frame(depth_m = URAN[, 1], time_kyr = approx(fin$tm[, 1], fin$tm[, 2], URAN[, 1], rule = 2)$y,
    sed_rate_cm_kyr = 100 * p405 / 405, period_405_m = p405)
am$time_kyr <- am$time_kyr - am$time_kyr[1]
write.csv(am, file.path(out_dir, "12-13-1_age_model_rerun.csv"), row.names = FALSE)
pub <- read.csv(file.path(data_dir, "12-13-1_age_model_final_full.csv"))
if (nrow(pub) == nrow(am)) {
  cat(sprintf("rerun vs published age model: max time difference %.2f kyr, durations %.1f / %.1f kyr\n",
      max(abs(am$time_kyr - pub$time_kyr)), max(am$time_kyr), max(pub$time_kyr)))
}
