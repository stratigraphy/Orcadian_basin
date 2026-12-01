# Well 11/25-2 ST1: unguided 405-kyr ridge tracking on the NDR gamma-ray log (Supplementary Fig. 13) ####
# Input: data/raw/11_25-_2_jwl_JWL_FILE_304169562.las (GR = merged ISF-BHC runs, 0.5-ft sampling), measured depth.
# Depth relation: depths of Andrews et al. (2016) + 57.4 m = log measured depth (r = 0.99 against curves digitised from
# their figs 5, 7 and 8). Base: breccia from 3703.9 m (well report, core 1) above metamorphic quartzite (excluded).
# AFB: Marshall et al. (2019, table 2) top Achanarras 3486.9 m subsea = 3534.5 m measured depth.
# Method as for well 12/13-1 (R/01_age_model.R): Viterbi path through ln(power / P95) of the depth CWT, here without
# a guide in a 40-300 m band (lambda = 2); sensitivity runs with other log transforms and guided by the cycle
# thicknesses of Andrews et al. (2016) (lambda 0.5, 2 and 8).
# Run from the repository root: Rscript R/06_well_11-25-2.R
# Output: results/well_11-25-2/ (rerun of the files in data/well_11-25-2/ and the test of the tuned record)

source(file.path("R", "00_setup.R"))
suppressMessages({
  library(astrochron)
  library(WaverideR)
})
out_dir <- file.path(res_dir, "well_11-25-2")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

d <- read_las(file.path(raw_dir, las_1125))
md <- d$DEPTH * 0.3048
# top Mey Subgroup to top of the breccia (core 1, 3703.9-3710.6 m; metamorphic quartzite to total depth)
ok <- md >= 2897.4 & md <= 3703.9 & !is.na(d$GR)
write.csv(data.frame(depth_md_m = md[ok], GR_API = round(d$GR[ok], 2)),
    file.path(out_dir, "well_11-25-2ST1_GR_NDR_MD.csv"), row.names = FALSE)
tops <- c(Mey = 2897.4, Ham = 3239.4, Lath = 3417.4, AFB = 3534.5)
# Andrews et al. (2016): subgroup tops (shifted to measured depth) and mean cycle thickness (m)
sg <- data.frame(top = c(2840, 3182, 3360, 3474, 3645) + 57.4, cyc = c(6.05, 8.05, 6.33, 10.6, 10.6))
gfun <- function(z) {
  out <- numeric(length(z))
  for (i in seq_along(z)) {
    out[i] <- sg$cyc[max(which(sg$top <= z[i]))] * 405 / 19.9
  }
  out
}

run <- function(v, lam = 2, guided = FALSE, bl = c(40, 300)) {
  X <- linterp(cbind(md[ok], v), 0.2, genplot = FALSE, verbose = FALSE)
  wt <- analyze_wavelet(X, dj = 1/100, lowerPeriod = 1, upperPeriod = 512, verbose = FALSE, omega_nr = 6)
  set.seed(1)
  rn <- model_red_noise_wt(wavelet = wt, n_simulations = 50, run_multicore = FALSE, verbose = FALSE)
  rn95 <- numeric(nrow(rn))
  for (j in seq_len(nrow(rn))) {
    rn95[j] <- quantile(rn[j, ], 0.95)
  }
  x <- wt$x
  per <- wt$Period
  L <- log(sweep(wt$Power, 1, rn95, "/"))
  step <- seq(1, length(x), by = 5)
  if (guided) {
    g <- gfun(x[step])
    band <- which(per >= 0.5 * min(g) & per <= 2 * max(g))
  } else {
    band <- which(per >= bl[1] & per <= bl[2])
  }
  lpb <- log(per[band])
  E <- t(L[band, step])
  if (guided) {
    for (i in seq_along(step)) {
      E[i, per[band] < 0.5 * g[i] | per[band] > 2 * g[i]] <- -1e6
    }
  }
  # Viterbi path, jump penalty lam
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
  pts <- data.frame(depth = x[step], period = per[band][p])
  cs <- completed_series(scalogram = wt, tracked_curve = pts[seq(1, nrow(pts), 5), ], period_up = 1.2,
      period_down = 0.8, extrapolate = TRUE, genplot = FALSE)
  sm <- noLow(cs, smooth = 0.05, output = 2, genplot = FALSE, verbose = FALSE)
  tm <- curve2time(tracked_cycle_curve = sm, tracked_cycle_period = 405, genplot = FALSE)
  age <- function(z) {
    approx(tm[, 1], tm[, 2], z, rule = 2)$y
  }
  list(X = X, sm = sm, age = age, afb_top = round(age(tops[["AFB"]]) - age(tops[["Mey"]])))
}

gr <- d$GR[ok]
fin <- run(sqrt(gr))
am <- data.frame(depth_md_m = fin$X[, 1], time_kyr = round(fin$age(fin$X[, 1]) - fin$age(tops[["AFB"]]), 1),
    period_405_m = round(approx(fin$sm[, 1], fin$sm[, 2], fin$X[, 1], rule = 2)$y, 2))
am$sed_rate_cm_kyr <- round(am$period_405_m / 4.05, 2)
write.csv(am, file.path(out_dir, "well_11-25-2ST1_age_model_NDR.csv"), row.names = FALSE)

guided <- numeric(3)
lams <- c(0.5, 2, 8)
for (k in seq_along(lams)) {
  guided[k] <- run(sqrt(gr), lams[k], TRUE)$afb_top
}
sens <- data.frame(var = c("sqrtGR", "rawGR", "clippedsqrtGR", "logGR", paste0("guided_lambda", lams)),
    afb_top = c(fin$afb_top, run(gr)$afb_top, run(sqrt(pmin(gr, quantile(gr, 0.99))))$afb_top,
        run(log(gr))$afb_top, guided))
write.csv(sens, file.path(out_dir, "well_11-25-2ST1_sensitivity_NDR.csv"), row.names = FALSE)
print(sens)

# Astronomical tests of the tuned record (as for well 12/13-1)
Ut <- linterp(cbind(fin$age(fin$X[, 1]), fin$X[, 2]), 1, genplot = FALSE, verbose = FALSE)
r <- WaverideR::test_tuned(Ut, plot = FALSE, verbose = FALSE, n_surr = 200, constraints = NULL)
saveRDS(r, file.path(out_dir, "well_11-25-2ST1_test_tuned.rds"))
print(r$k_ranges)
print(r$am_p)
