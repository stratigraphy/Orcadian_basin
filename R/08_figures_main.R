# Main Figures 2-7 and 9 and Supplementary Figs 7-10, 17 and 18 of Arts et al., astrochronology of well 12/13-1
# Run from the repository root: Rscript R/08_figures_main.R  (or Rscript R/run_all_figures.R --editable)
# Inputs: the figure-object cache (data_large/figure_objects.RData; rebuilt from the NDR logs in data/raw when absent),
# the precomputed test outputs in results/ and the data in data/.
# Output: PNG (600 dpi), editable SVG (svglite) and vector PDF (cairo_pdf) in figures/.

source(file.path("R", "00_setup.R"))
suppressMessages({
  library(astrochron)
  library(WaverideR)
})
out_dir <- fig_dir
tos_dir <- file.path(res_dir, "timeopt_noise")
set.seed(1)

# Compute / cache all analysis objects (644.9 m interval: 2744.4-3389.3 m) ####
fig_cache <- file.path(large_dir, "figure_objects.RData")
if (file.exists(fig_cache)) {
  load(fig_cache)
} else {
  las_2 <- read_las(file.path(raw_dir, las_1213))

  kb_1213 <- 25.0
  tops_d <- c(Eday_marl = 2719.4, Eday_flag = 2824.9, Eday_sst = 2902.6,
      Orcadia = 2946.8, AFB = 3303.4) + kb_1213
  Top_Eday_marl_d <- tops_d["Eday_marl"]
  rec_top_d <- 2744.4

  las_2$URAN[las_2$URAN < 0] <- 0
  las_2$POTA[las_2$POTA < 0] <- 0
  las_2$THOR[las_2$THOR < 0] <- 0
  # Borehole-size splice normalisation at 3068.8 m (10,068 ft; 12.25-in upper run vs 8.5-in lower run):
  # elemental Th, K and U are borehole-corrected, whereas logged GR and CGR retain 12.6% stronger
  # attenuation above 3068.8 m (CGR/(4Th+16K) = 0.847 above vs 0.954 below; (GR-CGR)/(8U) = 0.855 vs 0.963).
  z_las <- las_2$DEPT * 0.3048
  in_int <- z_las >= rec_top_d & is.finite(las_2$CGR) & is.finite(las_2$THOR) & is.finite(las_2$POTA) &
      las_2$THOR < 25 & las_2$POTA < 6
  cgr_rat <- las_2$CGR / (4 * las_2$THOR + 16 * las_2$POTA)
  gr_splice_fac <- median(cgr_rat[in_int & z_las > 3068.8], na.rm = TRUE) /
      median(cgr_rat[in_int & z_las <= 3068.8], na.rm = TRUE)
  above_splice <- z_las <= 3068.8
  las_2$GR[above_splice]  <- las_2$GR[above_splice] * gr_splice_fac
  las_2$CGR[above_splice] <- las_2$CGR[above_splice] * gr_splice_fac
  mk_series <- function(v, f = identity, keep = rep(TRUE, length(v))) {
    x <- cbind(las_2$DEPT * 0.3048, f(v))[keep, ]
    x <- x[x[, 1] >= rec_top_d, ]
    linterp(na.omit(x), 0.1524, genplot = FALSE, verbose = FALSE)
  }
  URAN <- mk_series(las_2$URAN, sqrt)
  GR   <- mk_series(las_2$GR, sqrt)
  U_Th <- mk_series(ifelse(las_2$THOR > 0, las_2$URAN / las_2$THOR, NA))
  Th   <- mk_series(las_2$THOR, keep = las_2$THOR <= 15 | is.na(las_2$THOR))
  K    <- mk_series(las_2$POTA, keep = las_2$POTA <= 5 | is.na(las_2$POTA))
  TH_K <- cbind(Th[, 1], Th[, 2] / K[seq_len(nrow(Th)), 2])
  TH_K <- linterp(na.omit(TH_K), 0.1524, genplot = FALSE, verbose = FALSE)
  b_d <- c(top = min(URAN[, 1]), flag = unname(tops_d["Eday_flag"]), sst = unname(tops_d["Eday_sst"]),
      Orcadia = unname(tops_d["Orcadia"]), AFB = unname(tops_d["AFB"]), base = max(URAN[, 1]))
  thick <- diff(range(URAN[, 1]))

  # TimeOpt (constant rate)
  targetP_AM <- c(405.7, 130.7, 123.8, 98.9, 94.9)
  res1 <- timeOpt(dat = URAN, sedmin = 1, sedmax = 60, numsed = 500, fit = 2, fitModPwr = TRUE,
      targetE = targetP_AM, roll = 10^4, output = 1, verbose = FALSE, genplot = FALSE)
  res2 <- timeOpt(dat = URAN, sedmin = 1, sedmax = 60, numsed = 500, fit = 2, fitModPwr = TRUE,
      targetE = targetP_AM, roll = 10^4, output = 2, genplot = FALSE, verbose = FALSE)
  to_best <- res1[which.max(res1[, 4]), 1]

  # Age model (tracked 405-kyr eccentricity ridge)
  URAN_wt <- analyze_wavelet(URAN, lowerPeriod = 0.5, upperPeriod = 512, omega_nr = 6, verbose = FALSE)
  amod <- read.csv(file.path(data_dir, "12-13-1_age_model_final_full.csv"))
  stopifnot(nrow(amod) == nrow(URAN), max(abs(amod$depth_m - URAN[, 1])) < 1e-3)
  am <- cbind(depth = amod$depth_m, p405 = amod$period_405_m, sr = amod$sed_rate_cm_kyr, time = amod$time_kyr)
  URAN_time <- cbind(am[, "time"], URAN[, 2])
  URAN_time_am <- URAN_time
  tune_t <- function(x) tune(dat = x, controlPts = am[, c(1, 4)], extrapolate = TRUE, genplot = FALSE, verbose = FALSE)
  GR_time <- tune_t(GR)
  Th_K_time <- tune_t(TH_K)
  U_Th_time <- tune_t(U_Th)
  Th_time <- tune_t(Th)
  K_time <- tune_t(K)
  age_at <- function(zd) approx(am[, 1], am[, 4], zd, rule = 2)$y
  Top_Eday_marl <- age_at(tops_d["Eday_marl"])
  Top_Eday_flagstone <- age_at(tops_d["Eday_flag"])
  Top_Eday_sst <- age_at(tops_d["Eday_sst"])
  Top_Orcadia <- age_at(tops_d["Orcadia"])
  Top_Achanarras <- age_at(tops_d["AFB"])
  duration <- diff(range(am[, 4]))
  sr_mean <- 100 * thick / duration
  z_kac <- 3191.0
  t_kac <- age_at(z_kac)
  r1d <- function(v) round(v, -1)

  # Time-domain filters & CWT
  tn <- function(x, lo, hi, roll = 10^10, xmax = 1/50)
  taner(x, flow = 1/hi, fhigh = 1/lo, roll = roll, xmax = xmax, addmean = FALSE, genplot = FALSE, verbose = FALSE)
  hb <- function(x) hilbert(x, genplot = FALSE, verbose = FALSE)
  filt_set <- function(x) {
    x <- linterp(x, genplot = FALSE, verbose = FALSE)
    o <- list(x = x)
    o$f405 <- tn(x, 305, 505)
    o$f100 <- tn(x, 85, 135)
    o$f100_h <- hb(o$f100)
    o$f100_h_405 <- tn(o$f100_h, 305, 505)
    o$f100_h_2400 <- tn(o$f100_h, 1900, 3000, xmax = 1/500)
    o$f2400 <- tn(x, 1900, 3000, xmax = 1/500)
    o$obl <- tn(x, 30.6 - 5, 30.6 + 5, roll = 10^6, xmax = 1/10)
    o$obl_h <- hb(o$obl)
    o$obl_h_1200 <- tn(o$obl_h, 900, 1400, xmax = 1/500)
    o$f1200 <- tn(x, 900, 1400, xmax = 1/500)
    o$prec <- tn(x, 16.4 - 4, 19.8 + 4, roll = 10^6, xmax = 1/10)
    o$prec_h <- hb(o$prec)
    o$prec_h_100 <- tn(o$prec_h, 85, 135)
    o$hprec <- tn(x, 8.2 - 1.5, 9.9 + 1.5, roll = 10^6, xmax = 1/10)
    o
  }
  FU  <- filt_set(URAN_time)
  FGR <- filt_set(GR_time)
  FUT <- filt_set(U_Th_time)
  FTK <- filt_set(Th_K_time)
  URAN_time <- FU$x
  URAN_time_wt <- analyze_wavelet(URAN_time, lowerPeriod = 2, upperPeriod = 3000, omega_nr = 10, verbose = FALSE)
  b_t <- c(top = min(URAN_time[, 1]), flag = Top_Eday_flagstone, sst = Top_Eday_sst,
      Orcadia = Top_Orcadia, AFB = Top_Achanarras, base = max(URAN_time[, 1]))
  ref_per <- c(405, 173, 125, 100, 30.6, 19.8, 16.4, 9.1)

  # Band power
  bandpow <- function(lo, hi) colMeans(URAN_time_wt$Power[URAN_time_wt$Period >= lo & URAN_time_wt$Period <= hi, ,
      drop = FALSE])
  bp <- data.frame(t = URAN_time_wt$x, prec = bandpow(15, 23), obl = bandpow(26, 36), hprec = bandpow(7, 11))
  bp[, -1] <- sweep(bp[, -1], 2, colMeans(bp[, -1]), "/")
  iv_d <- list(Eday_marl = c(tops_d["Eday_marl"], tops_d["Eday_flag"]),
      Eday_flag = tops_d[c("Eday_flag", "Eday_sst")],
      Eday_sst = tops_d[c("Eday_sst", "Orcadia")],
      Upper_Orcadia = c(tops_d["Orcadia"], z_kac),
      Kacak = c(z_kac, max(am[, 1]) + 1))
  sr_iv <- numeric(length(iv_d))
  names(sr_iv) <- names(iv_d)
  for (j in seq_along(iv_d)) {
    b <- iv_d[[j]]
    sr_iv[j] <- mean(am[am[, 1] >= b[1] & am[, 1] < b[2], 3])
  }
  seg <- function(a, b) colMeans(bp[bp$t >= a & bp$t < b, -1])
  bp_tab <- rbind(Eday_marl = seg(Top_Eday_marl, Top_Eday_flagstone),
      Eday_flag = seg(Top_Eday_flagstone, Top_Eday_sst),
      Eday_sst = seg(Top_Eday_sst, Top_Orcadia),
      Upper_Orcadia = seg(Top_Orcadia, t_kac),
      Kacak = seg(t_kac, max(bp$t)))
  t_max <- function(a, b) {
    x <- URAN_time[URAN_time[, 1] >= a & URAN_time[, 1] < b, ]
    x[which.max(x[, 2]), 1]
  }
  t_anox <- c(flag = t_max(Top_Eday_flagstone, Top_Eday_sst),
      afb = t_max(age_at(tops_d["AFB"] - 20), age_at(tops_d["AFB"] + 30)))
  t405min <- with(list(f = FU$f405), f[which(diff(sign(diff(f[, 2]))) == 2) + 1, 1])
  t405min_sst <- t405min[t405min >= Top_Eday_sst & t405min < Top_Orcadia][1]

  # Log characterisation & cross-plots (unclipped raw logs; flag only the 1.07-m NGT spectral-deconvolution overflow
  # at 3333.75-3334.82 m where K reaches 32.8% and Th 135 ppm inside a laminated carbonate/shale bed)
  lg <- las_2
  lg$z <- lg$DEPT * 0.3048
  lg <- lg[lg$z >= min(URAN[, 1]) & lg$z <= max(URAN[, 1]), ]
  lg <- lg[order(-lg$z), ]
  fill <- function(v, z) {
    i <- is.finite(v)
    approx(z[i], v[i], z, rule = 2)$y
  }
  unit_lab <- c("Eday Marl", "Eday Flag.", "Eday Sst.", "upper Orcadia", "lower Orcadia")
  lg$unit <- cut(lg$z, c(-Inf, tops_d[c("Eday_flag", "Eday_sst", "Orcadia", "AFB")], Inf), labels = unit_lab,
      right = FALSE)
  # Unified washout mask matching composite log (12.25-in hole <= 3076.04 m / 10,092 ft; 8.5-in below)
  lg_bit <- ifelse(lg$z <= 3076.04, 12.25, 8.5)
  rhob_ok <- ((lg$CALI - lg_bit) <= 1.5) & (abs(lg$DRHO) <= 0.05)
  ngt_bad <- lg$z >= 3333.70 & lg$z <= 3334.85
  na_ngt <- function(v) ifelse(ngt_bad, NA_real_, v)
  L <- data.frame(z = lg$z, unit = lg$unit, ngt_bad = ngt_bad,
      GR = na_ngt(lg$GR), CGR = na_ngt(lg$CGR), Th = na_ngt(lg$THOR), K = na_ngt(lg$POTA),
      Uppm = pmax(na_ngt(lg$URAN), 0), RHOB = fill(ifelse(rhob_ok, lg$RHOB, NA), lg$z),
      NPHI = fill(lg$NPHI, lg$z) / 100, DT = fill(lg$DT, lg$z), PEF = fill(lg$PEF, lg$z),
      Uraw = lg$URAN, Thraw = lg$THOR)
  L$U <- sqrt(pmax(L$Uppm, 0))
  L$ThK <- log(pmax(L$Th, 1e-4) / pmax(L$K, 1e-4))
  L$ThU <- L$Th / pmax(L$Uppm, 0.05)
  L$Uauth <- L$Uppm - L$Th / 3
  L$Uauth_raw <- L$Uraw - L$Thraw / 3
  L$DPHI <- (2.71 - L$RHOB) / 1.71
  L$NDsep <- L$NPHI - L$DPHI
  phi <- pmin(pmax((L$NPHI + L$DPHI) / 2, 0), 0.4)
  rho_e <- (L$RHOB + 0.1883) / 1.0704
  L$rhomaa <- (L$RHOB - phi) / (1 - phi)
  L$Umaa <- (L$PEF * rho_e - phi * 0.398) / (1 - phi)
  L$t <- approx(am[, 1], am[, 4], L$z, rule = 2)$y
  rs <- function(a, b) cor(a, b, method = "spearman", use = "complete.obs")
  xp <- list(gr = c(U = rs(L$GR, L$Uppm), K = rs(L$GR, L$K), Th = rs(L$GR, L$Th), CGR = rs(L$GR, L$CGR)),
      cgr_u = rs(L$CGR, L$Uppm), nd_cgr = rs(L$NDsep, L$CGR),
      illite = mean(L$Th / L$K < 3.5, na.rm = TRUE), thk_med = median(L$Th / L$K, na.rm = TRUE),
      aw = c(fixed = mean(L$ThU < 2, na.rm = TRUE), mixed = mean(L$ThU >= 2 & L$ThU <= 7, na.rm = TRUE),
          leached = mean(L$ThU > 7, na.rm = TRUE)),
      uauth_pos = mean(L$Uauth > 0, na.rm = TRUE), uauth_gt2 = mean(L$Uauth > 2, na.rm = TRUE),
      uauth_gt20 = mean(L$Uauth_raw > 20, na.rm = TRUE), uauth_max = max(L$Uauth_raw, na.rm = TRUE),
      anhyd = mean(L$RHOB > 2.9 & L$NPHI < 0.03, na.rm = TRUE), rho_ok = mean(rhob_ok))

  # Precession constant k, Earth-Moon & window/null tests
  em <- WaverideR::test_tuned(URAN_time_am, plot = FALSE, verbose = FALSE, constraints = NULL)
  emk <- em$k_ranges
  rownames(emk) <- c("obl", "prec", "both")
  em_state <- function(k) WaverideR::earthmoon_state(k_yr = k * 1000)
  ag_ref <- WaverideR::astrogeo22(386)
  k_ag <- 1296 / ag_ref$p_arcsec
  k_ag_rng <- 1296 / c(ag_ref$p_max_arcsec, ag_ref$p_min_arcsec)
  em_both <- em_state(emk["both", "k"])
  em_lo <- em_state(emk["both", "k"] - emk["both", "sd"])
  em_hi <- em_state(emk["both", "k"] + emk["both", "sd"])
  a_sd <- (em_hi$a_RE - em_lo$a_RE) / 2
  lod_sd <- (em_hi$lod_solar_h - em_lo$lod_solar_h) / 2
  kt <- em$k_terms
  kt <- kt[!is.na(kt$peak), ]
  scan_keep <- mean(em$spec$scan[[1]]$good)
  n_sol <- nrow(em$solutions)
  pc <- read.csv(file.path(data_dir, "published_k_constraints.csv"), stringsAsFactors = FALSE)
  pc <- pc[!is.na(pc$age_ma) & pc$age_ma <= 560, ]
  em_mp <- WaverideR::test_tuned(URAN_time_am, others = list(GR = GR_time, UTh = U_Th_time),
      plot = FALSE, verbose = FALSE, constraints = NULL, n_surr = 20)

  # Alternative age models
  amt <- readRDS(file.path(res_dir, "age_model_tests", "age_model_tests_full_merged.rds"))
  lab_m <- c(T = "TimeOpt, constant rate", D = "Piecewise TimeOpt", A = "Minimal tuning, Taner 60.75-243 m",
      H = "Minimal tuning, Taner 40.5-81 m", cons = "CWT track, w0 = 6, with condensed cycle (final)",
      P = "CWT track, w0 = 6, without condensed cycle", G = "CWT track, w0 = 6, alternative path",
      M10 = "CWT track, w0 = 10", E = "CWT track, 40.5-56 m band")
  ord_m <- names(lab_m)
  sm_rows <- vector("list", length(ord_m))
  for (j in seq_along(ord_m)) {
    id <- ord_m[j]
    o <- amt$out[[id]]
    r <- o$res
    kr <- r$k_ranges
    b <- kr[kr$what == "obliquity + precession", ]
    if (!nrow(b)) {
      b <- kr[1, ]
    }
    sm_rows[[j]] <- data.frame(id = id, label = lab_m[[id]], dur = o$duration, afb_marl = o$afb - o$marl,
        afb_orc = o$afb - o$orc, k = b$k, k_sd = b$sd, k_what = b$what, k_best = b$k_best, sd_best = b$sd_best,
        peaks = sum(r$significant), r2 = r$timeopt_r2env,
        am405 = r$am[1], am100 = r$am[2],
        t1 = r$verdicts[1], stringsAsFactors = FALSE)
  }
  sm <- do.call(rbind, sm_rows)
  rownames(sm) <- sm$id
  alt_m <- readRDS(file.path(res_dir, "age_model_tests", "alt_age_models_v6.rds"))
  ages_at_m <- function(id, z) {
    if (id == "T") {
      return((z - URAN[1, 1]) * 100 / amt$sr_to)
    }
    m <- if (id == "cons") { am[, c(1, 4)] } else { as.matrix(alt_m[[id]][, 1:2]) }
    approx(m[, 1], m[, 2], z, rule = 2)$y
  }
  for (j in seq_len(nrow(sm))) {
    sm$afb_marl[j] <- diff(ages_at_m(sm$id[j], tops_d[c("Eday_flag", "AFB")]))
    sm$afb_orc[j] <- diff(ages_at_m(sm$id[j], tops_d[c("Orcadia", "AFB")]))
  }
  lit_win <- c(3100, 4700)

  # Lag-1 and DYNOT on primary sqrt(U) series with 100 AR(1) null realisations (parallelised)
  nc <- max(1L, min(8L, parallel::detectCores() - 1L))
  URAN_1 <- URAN
  URAN_1_time <- URAN_time_am
  set.seed(2026)
  dt95 <- as.numeric(quantile(diff(URAN_1_time[, 1]), 0.95))
  tp_dev <- c(405.7, 130.7, 123.9, 98.9, 94.9, 30.6, 19.8, 18.9, 16.4)
  dyn_grid <- seq(0, floor(max(URAN_1_time[, 1])), by = 1)
  r_native <- acf(URAN_1[, 2], plot = FALSE)$acf[2]
  make_null <- function() {
    nd <- cbind(URAN_1[, 1], as.numeric(arima.sim(list(ar = r_native), n = nrow(URAN_1))))
    tune_t(nd)
  }
  null_time <- make_null()
  n_null <- 100L
  null_list <- vector("list", n_null)
  null_list[[1]] <- null_time
  for (k in 2:n_null) {
    null_list[[k]] <- make_null()
  }

  all_series <- c(list(URAN_1_time), null_list)
  cl_p <- parallel::makePSOCKcluster(nc)
  parallel::clusterExport(cl_p, c("tp_dev", "dt95", "dyn_grid", "URAN_1_time", "null_time", "all_series"),
      envir = environment())
  invisible(parallel::clusterEvalQ(cl_p, {
    suppressMessages({
      library(astrochron)
      library(WaverideR)
    })
  }))
  dyn_out <- parallel::parLapply(cl_p, seq_along(all_series), function(idx) {
    D <- WaverideR::dynot(all_series[[idx]], target_periods = tp_dev, window_min = 300, window_max = 500,
        sample_min = dt95, sample_max = 2 * dt95, f_max = 1 / (4 * dt95), n_sim = 100, seed = idx,
        genplot = FALSE)
    approx(D$median[, 1], D$median[, 2], dyn_grid, rule = 2)$y
  })
  lag_out <- parallel::parLapply(cl_p, list(URAN_1_time, null_time), function(x) {
    linterp(lag_1(data = x, n_sim = 100, run_multicore = FALSE, win_max = 300, win_min = 10, verbose = FALSE),
        start = 0, dt = 1, genplot = FALSE, verbose = FALSE)
  })
  parallel::stopCluster(cl_p)

  dyn_real <- dyn_out[[1]]
  dyn_N <- do.call(cbind, dyn_out[-1])
  q_lo <- numeric(nrow(dyn_N))
  q_hi <- numeric(nrow(dyn_N))
  for (j in seq_len(nrow(dyn_N))) {
    q_lo[j] <- quantile(dyn_N[j, ], 0.025)
    q_hi[j] <- quantile(dyn_N[j, ], 0.975)
  }
  dyn_null <- cbind(dyn_grid, rowMeans(dyn_N), q_lo, q_hi)
  sed_t <- approx(am[, 4], am[, 3], dyn_grid, rule = 2)$y
  iv_lim <- list(Eday_marl = c(Top_Eday_marl, Top_Eday_flagstone),
      Eday_flag = c(Top_Eday_flagstone, Top_Eday_sst),
      Eday_sst = c(Top_Eday_sst, Top_Orcadia),
      Upper_Orcadia = c(Top_Orcadia, t_kac),
      Kacak = c(t_kac, max(dyn_grid)))
  dyn_tab <- matrix(NA_real_, length(iv_lim), 4,
      dimnames = list(names(iv_lim), c("real", "null", "frac_above", "frac_below")))
  for (j in seq_along(iv_lim)) {
    b <- iv_lim[[j]]
    i <- dyn_grid >= b[1] & dyn_grid < b[2]
    dyn_tab[j, ] <- c(mean(dyn_real[i]), mean(dyn_null[i, 2]), mean(dyn_real[i] > dyn_null[i, 4]),
        mean(dyn_real[i] < dyn_null[i, 3]))
  }
  dyn_cor <- c(real = cor(dyn_real, sed_t), null = cor(dyn_null[, 2], sed_t))
  Uran_lag_1 <- lag_out[[1]]
  null_lag_1 <- lag_out[[2]]
  g1  <- seq(0, floor(max(Uran_lag_1[, 1])), by = 1)
  l_r <- approx(Uran_lag_1[, 1], Uran_lag_1[, 2], g1, rule = 2)$y
  l_n <- approx(null_lag_1[, 1], null_lag_1[, 2], g1, rule = 2)$y
  s_r <- approx(am[, 4], am[, 3], g1, rule = 2)$y
  f405g <- function(v) tn(cbind(g1, v), 305, 505)[, 2]
  lag_cor <- c(lag1_vs_sedrate = cor(l_r, s_r), null_vs_sedrate = cor(l_n, s_r),
      lag1_vs_null = cor(l_r, l_n), lag1_405_vs_sedrate_405 = cor(f405g(l_r), f405g(s_r)))

  # MRCA
  mrca <- function(x, y, wins, dz) {
    n <- length(x)
    cs <- function(v) c(0, cumsum(v))
    x <- x - mean(x)
    y <- y - mean(y)
    cx <- cs(x)
    cy <- cs(y)
    cxx <- cs(x^2)
    cyy <- cs(y^2)
    cxy <- cs(x * y)
    out <- matrix(NA_real_, n, length(wins))
    for (k in seq_along(wins)) {
      w <- wins[k]
      h <- round(w / dz / 2)
      r <- rep(NA_real_, n)
      i <- (h + 1):(n - h)
      a <- i - h
      b <- i + h + 1
      m <- b - a
      sx <- cx[b] - cx[a]
      sy <- cy[b] - cy[a]
      r[i] <- (m * (cxy[b] - cxy[a]) - sx * sy) /
          sqrt(pmax((m * (cxx[b] - cxx[a]) - sx^2) * (m * (cyy[b] - cyy[a]) - sy^2), 1e-12))
      out[, k] <- r
    }
    out
  }
  ml <- las_2
  ml$z <- ml$DEPT * 0.3048
  ml <- ml[ml$z >= min(URAN[, 1]) & ml$z <= max(URAN[, 1]), ]
  ml <- ml[order(ml$z), ]
  mfill <- function(v) {
    i <- is.finite(v)
    approx(ml$z[i], v[i], ml$z, rule = 2)$y
  }
  ml_bit <- ifelse(ml$z <= 3076.04, 12.25, 8.5)
  m_ok <- ((ml$CALI - ml_bit) <= 1.5) & (abs(ml$DRHO) <= 0.05)
  m_ngt <- ml$z >= 3333.70 & ml$z <= 3334.85
  mna <- function(v) ifelse(m_ngt, NA_real_, v)
  mU <- pmax(mfill(mna(ml$URAN)), 0)
  mTh <- mfill(mna(ml$THOR))
  mK <- pmax(mfill(mna(ml$POTA)), 0.01)
  mlogs <- data.frame(sqrtGR = sqrt(pmax(mfill(mna(ml$GR)), 0)), CGR = mfill(mna(ml$CGR)), sqrtU = sqrt(mU), Th = mTh,
      K = mK,
      UTh = mU / pmax(mTh, 0.5), lnThK = log(pmax(mTh, 0.5) / mK), RHOB = mfill(ifelse(m_ok, ml$RHOB, NA)),
      NPHI = mfill(ml$NPHI), PEF = mfill(ml$PEF), DT = mfill(ml$DT), logILD = log10(pmax(mfill(ml$ILD), 0.01)),
      SP = mfill(ml$SP))
  mlab <- c(sqrtGR = "sqrt(GR)", CGR = "CGR", sqrtU = "sqrt(U)", Th = "Th", K = "K", UTh = "U/Th", lnThK = "ln(Th/K)",
      RHOB = "RHOB", NPHI = "NPHI", PEF = "PEF", DT = "DT", logILD = "log ILD", SP = "SP")
  mz <- ml$z
  mdz <- median(diff(mz))
  mr_win <- seq(1, 60, by = 0.5)
  mpairs <- t(combn(names(mlogs), 2))
  mr_sub <- seq(1, length(mz), by = 3)
  mr_mean <- matrix(NA, length(mr_win), nrow(mpairs), dimnames = list(mr_win, paste(mpairs[, 1], mpairs[, 2])))
  mr_neg <- setNames(rep(NA, nrow(mpairs)), colnames(mr_mean))
  mr_U <- list()
  for (i in seq_len(nrow(mpairs))) {
    M <- mrca(mlogs[[mpairs[i, 1]]], mlogs[[mpairs[i, 2]]], mr_win, mdz)
    mr_mean[, i] <- colMeans(M, na.rm = TRUE)
    mr_neg[i] <- mean(M[, mr_win >= 10] < 0, na.rm = TRUE)
    if ("sqrtU" %in% mpairs[i, ]) {
      mr_U[[setdiff(mpairs[i, ], "sqrtU")]] <- M[mr_sub, ]
    }
  }
  mr_U <- mr_U[setdiff(names(mlogs), "sqrtU")]

  # Well 11/25-2 ST1
  w2 <- read.csv(file.path(data_dir, "well_11-25-2", "well_11-25-2ST1_GR_NDR_MD.csv"))
  w2am <- read.csv(file.path(data_dir, "well_11-25-2", "well_11-25-2ST1_age_model_NDR.csv"))
  w2sens <- read.csv(file.path(data_dir, "well_11-25-2", "well_11-25-2ST1_sensitivity_NDR.csv"))
  W2 <- linterp(cbind(w2$depth_md_m, sqrt(w2$GR_API)), 0.2, genplot = FALSE, verbose = FALSE)
  w2_wt <- analyze_wavelet(W2, dj = 1/100, lowerPeriod = 1, upperPeriod = 512, verbose = FALSE, omega_nr = 6)
  w2_age <- function(z) approx(w2am$depth_md_m, w2am$time_kyr, z, rule = 2)$y
  w2_tops <- c(Mey = 2897.4, Ham = 3239.4, Lath = 3417.4, AFB = 3534.5, Hill = 3702.4)
  w2_dur <- c(afb_top = w2_age(w2_tops[["AFB"]]) - w2_age(w2_tops[["Mey"]]),
      mey = w2_age(w2_tops[["Ham"]]) - w2_age(w2_tops[["Mey"]]),
      ham = w2_age(w2_tops[["Lath"]]) - w2_age(w2_tops[["Ham"]]),
      lath = w2_age(w2_tops[["AFB"]]) - w2_age(w2_tops[["Lath"]]))
  w2_trans  <- range(w2sens$afb_top[grepl("GR$", w2sens$var)])
  w2_guided <- if (any(grepl("guided", w2sens$var))) range(w2sens$afb_top[grepl("guided", w2sens$var)]) else range(w2sens$afb_top)
  w2_all    <- range(w2sens$afb_top)
  W2t <- linterp(cbind(w2_age(W2[, 1]), W2[, 2]), 1, genplot = FALSE, verbose = FALSE)
  invisible(capture.output(w2_test <- WaverideR::test_tuned(W2t, plot = FALSE, verbose = FALSE, n_surr = 200,
      constraints = NULL)))
  w2_k <- w2_test$k_ranges[nrow(w2_test$k_ranges), ]
  w2_sr <- range(w2am$sed_rate_cm_kyr[w2am$depth_md_m <= w2_tops[["AFB"]]])
  w2_th <- w2_tops[["AFB"]] - w2_tops[["Mey"]]
  afb_orc_1213 <- age_at(tops_d["AFB"]) - age_at(tops_d["Orcadia"])
  sr_afb <- approx(am[, 1], am[, 3], tops_d["AFB"])$y
  w2_pct <- 100 * (w2_dur[["afb_top"]] - afb_orc_1213) / afb_orc_1213
  w2_pct_r <- 100 * (w2_all - afb_orc_1213) / afb_orc_1213

  save(las_2, kb_1213, tops_d, rec_top_d, URAN, GR, U_Th, Th, K, TH_K, b_d, thick,
      targetP_AM, res1, res2, to_best, URAN_wt, amod, am, URAN_time, URAN_time_am,
      GR_time, Th_K_time, U_Th_time, Th_time, K_time, Top_Eday_marl, Top_Eday_flagstone,
      Top_Eday_sst, Top_Orcadia, Top_Achanarras, duration, sr_mean, z_kac, t_kac,
      FU, FGR, FUT, FTK, URAN_time_wt, b_t, ref_per, bp, sr_iv, bp_tab, t_anox, t405min_sst,
      L, xp, em, emk, ag_ref, k_ag, k_ag_rng, em_both, a_sd, lod_sd, kt, scan_keep, n_sol,
      pc, em_mp, amt, lab_m, ord_m, sm, alt_m, lit_win,
      URAN_1, URAN_1_time, Uran_lag_1, dyn_grid, dyn_real, dyn_null, dyn_tab, dyn_cor,
      g1, l_r, l_n, s_r, lag_cor, mlogs, mlab, mz, mr_win, mpairs, mr_sub, mr_mean, mr_neg, mr_U,
      W2, w2am, w2sens, w2_wt, w2_tops, w2_dur, w2_guided, w2_trans, w2_all, w2_test, w2_k,
      w2_sr, w2_th, afb_orc_1213, sr_afb, w2_pct, w2_pct_r,
      file = fig_cache)
}

em_state <- function(k) WaverideR::earthmoon_state(k_yr = k * 1000)

# Figure devices & helpers (8-pt Helvetica, 174 mm two-column width) ####
source(file.path("R", "figure_helpers.R"))
sync_kac_boundary(environment(), z_kac_val = 3191.0)
D_pet <- build_petro_df(L, las_2, raw_dir, las_1213)
FI_main <- build_facies_inpefa_obj(D_pet, am, z_s12 = z_kac)
xl_d <- range(URAN[, 1])
xl_t <- range(URAN_time[, 1])

# Figs 1 and 8 (Fig08_lake_model) are built by R/11_fig01_and_si20_maps.R and R/12_fig08_lake_model.R.

# Fig. 2 (Section 3.1): Raw and borehole-corrected wireline logs in the depth domain (no derived proxies or stages) ####
make_figure("Fig02_logs", 214, function() {
  layout(matrix(1:9, 9), heights = c(0.56, rep(0.85, 7), 0.24))
  par(oma = c(0, 0, 0, 0))
  par(mar = c(0.20, 5.2, 1.35, 0.8))
  strat_panel(b_d, xl_d)

  # Identify contiguous washout spans for subtle grey shading on pad-tool tracks
  w_rle <- rle(D_pet$wash)
  w_end <- cumsum(w_rle$lengths)
  w_sta <- w_end - w_rle$lengths + 1
  w_idx <- which(w_rle$values)
  shade_wash <- function(yr) {
    if (!length(w_idx)) return(invisible())
    for (ii in w_idx) {
      rect(D_pet$z[w_sta[ii]], yr[1] - diff(yr), D_pet$z[w_end[ii]], yr[2] + diff(yr),
          col = adjustcolor("grey82", 0.55), border = NA)
    }
  }

  cgr_s <- cbind(D_pet$z, D_pet$CGR)
  ild_s <- cbind(D_pet$z, log10(pmax(D_pet$ILD, 1)))
  rh_s  <- cbind(D_pet$z, ifelse(D_pet$wash, NA, D_pet$RHOB))
  logs <- list(
    list(x = GR,    lab = "GR (API)",                     col = "grey10",  ax = c(25, 100, 400, 900), sq = TRUE,  lg = FALSE, L = "A", yr = NULL, yat = NULL, sh = FALSE),
    list(x = URAN,  lab = "U (ppm)",                      col = "#b2182b", ax = c(1, 5, 10, 25, 50, 100), sq = TRUE, lg = FALSE, L = "B", yr = NULL, yat = NULL, sh = FALSE),
    list(x = U_Th,  lab = "U/Th",                         col = "#e66101", ax = NULL, sq = FALSE, lg = FALSE, L = "C", yr = c(0, quantile(U_Th[, 2], 0.999)), yat = c(0, 1, 2, 3), sh = FALSE),
    list(x = TH_K,  lab = "Th/K",                         col = "#2166ac", ax = NULL, sq = FALSE, lg = FALSE, L = "D", yr = c(1.0, 7.8), yat = c(2, 4, 6), sh = FALSE),
    list(x = cgr_s, lab = "CGR (API)",                    col = "#1b7837", ax = NULL, sq = FALSE, lg = FALSE, L = "E", yr = c(30, 134), yat = c(40, 80, 120), sh = FALSE),
    list(x = ild_s, lab = expression("ILD (" * Omega * " m)"), col = "#d95f02", ax = c(5, 20, 100, 500), sq = FALSE, lg = TRUE, L = "F", yr = log10(c(3, 800)), yat = NULL, sh = FALSE),
    list(x = rh_s,  lab = expression("RHOB (g/cm"^3 * ")"),    col = "#386cb0", ax = NULL, sq = FALSE, lg = FALSE, L = "G", yr = c(2.44, 2.94), yat = c(2.5, 2.7, 2.9), sh = TRUE)
  )
  for (k in seq_along(logs)) {
    g <- logs[[k]]
    last <- k == length(logs)
    par(mar = c(if (last) { 2.7 } else { 0.24 }, 5.2, 0.24, 0.8))
    yr <- if (!is.null(g$yr)) g$yr else range(g$x[, 2], na.rm = TRUE)
    plot(g$x[, 1], g$x[, 2], type = "n", xlim = xl_d, ylim = yr, xaxs = "i",
        xaxt = if (last) { "s" } else { "n" }, yaxt = if (g$sq || g$lg || !is.null(g$yat)) { "n" } else { "s" }, xlab = "", ylab = "")
    if (g$sq) {
      axis(2, at = sqrt(g$ax), labels = g$ax)
    } else if (g$lg) {
      axis(2, at = log10(g$ax), labels = g$ax)
    } else if (!is.null(g$yat)) {
      axis(2, at = g$yat)
    }
    if (g$sh) {
      shade_wash(yr)
    }
    mtext(g$lab, side = 2, line = 3.0, las = 0, cex = 0.92)
    yv <- pmin(pmax(g$x[, 2], yr[1]), yr[2])
    if (!g$sh) {
      ok <- is.finite(yv)
      polygon(c(g$x[ok, 1][1], g$x[ok, 1], tail(g$x[ok, 1], 1)),
          c(yr[1], yv[ok], yr[1]), col = adjustcolor(g$col, 0.16), border = NA)
    } else {
      abline(h = 2.71, col = "grey65", lty = 3, lwd = 0.7)
    }
    bounds_v(b_d)
    lines(g$x[, 1], yv, col = g$col, lwd = 0.55)
    box()
    plab(g$L, inside = TRUE)
    if (last) {
      mtext("Depth (m)", side = 1, line = 1.65)
    }
  }
  par(mar = c(0, 5.2, 0, 0.8))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i")
  legend("center",
      c("formation boundary", "Achanarras fish bed (AFB)", "washout / enlarged hole"),
      col = c("grey35", afb_col, adjustcolor("grey82", 0.75)),
      lwd = c(0.9, 1.4, 7), lty = c(3, 1, 1), horiz = TRUE, bty = "n", cex = 0.88, seg.len = 1.6)
})

# Fig. 3: Spectral gamma-ray cross-plots and uranium share of total gamma ray by formation ####
make_figure("Fig03_crossplots", 154, function() {
  set.seed(1)
  layout(matrix(c(1, 2, 3, 4, 5, 5), 3, byrow = TRUE), heights = c(1, 1, 0.22))
  par(oma = c(0, 0, 0, 0))
  ui <- as.integer(L$unit)
  o <- c(sample(which(!(ui %in% c(2, 5)))), sample(which(ui %in% c(2, 5))))
  ptc <- adjustcolor(fm_col[ui], 0.55)
  med_pt <- function(xv, yv, ord = seq_along(fm_names)) {
    for (j in ord) {
      s <- ui == j
      points(median(xv[s], na.rm = TRUE), median(yv[s], na.rm = TRUE),
          pch = 21, bg = fm_col[j], col = "black", cex = 1.35, lwd = 0.85)
    }
  }
  # A (top-left): Total gamma ray vs uranium, showing U as the main carrier of GR variance
  ok_gu <- is.finite(L$GR) & is.finite(L$Uppm) & is.finite(L$CGR) & L$GR > 0
  fit_gu <- lm(Uppm ~ GR, data = L[ok_gu, ])
  r2_u <- 100 * summary(lm(GR ~ Uppm, data = L[ok_gu, ]))$r.squared
  r2_cgr <- 100 * summary(lm(GR ~ CGR, data = L[ok_gu, ]))$r.squared
  par(mar = c(3.1, 3.6, 2.8, 0.9))
  plot(L$GR[o], L$Uppm[o], pch = 16, cex = 0.42, col = ptc[o], xlab = "", ylab = "")
  title(xlab = "Total gamma-ray, GR (API)", line = 1.8)
  title(ylab = "Uranium, U (ppm)", line = 2.3)
  abline(fit_gu, col = "grey20", lwd = 1.2, lty = 2)
  med_pt(L$GR, L$Uppm)
  u <- par("usr")
  bg_text(u[1] + 0.03 * diff(u[1:2]), u[4] - 0.08 * diff(u[3:4]),
      sprintf("GR variance explained:\n  U: %.0f%%", r2_u),
      adj = c(0, 1), cex = 0.88)
  mtext("A", side = 3, adj = 0, line = 0.35, font = 2, cex = 1.15)
  # B (top-right): Single 100% stacked horizontal bar per formation (U vs CGR share of GR variance)
  D <- L[ok_gu, ]
  D$gr_u <- pmax(D$GR - D$CGR, 0)
  u_labs <- c("Eday Marl", "Eday Flagstone", "Lower Eday Sandstone", "upper Orcadia", "lower Orcadia", "Whole record")
  nu <- length(u_labs)
  u_var_pct <- numeric(nu)
  for (j in seq_len(nu)) {
    sub <- if (j == nu) D else D[as.integer(D$unit) == j, ]
    vu <- var(sub$gr_u)
    vc <- var(sub$CGR)
    u_var_pct[j] <- 100 * vu / (vu + vc)
  }
  yy <- rev(seq_len(nu))
  yy[nu] <- 0.75
  par(mar = c(3.1, 7.6, 2.8, 0.9))
  plot(NA, xlim = c(0, 100), ylim = c(0.15, nu + 0.55), xaxs = "i", yaxs = "i", yaxt = "n", xlab = "", ylab = "")
  title(xlab = "Share of total GR variance (%)", line = 1.8)
  bh <- 0.58
  for (j in seq_len(nu)) {
    p_u <- u_var_pct[j]
    p_c <- 100 - p_u
    rect(0, yy[j] - bh / 2, p_u, yy[j] + bh / 2, col = "#b2182b", border = "white", lwd = 0.6)
    rect(p_u, yy[j] - bh / 2, 100, yy[j] + bh / 2, col = "grey84", border = "white", lwd = 0.6)
    if (p_u >= 18) {
      text(p_u / 2, yy[j], sprintf("%.0f%%", p_u), col = "white", font = 2, cex = 0.86)
    } else {
      text(p_u + 1.8, yy[j], sprintf("%.0f%%", p_u), col = "#b2182b", adj = c(0, 0.5), font = 2, cex = 0.84)
    }
    if (p_c >= 11) {
      text(p_u + p_c / 2, yy[j], sprintf("%.0f%%", p_c), col = "grey20", font = 1, cex = 0.84)
    }
  }
  abline(h = 1.38, lty = 3, col = "grey45", lwd = 0.8)
  axis(2, at = yy, labels = u_labs, las = 1, tick = FALSE, cex.axis = 0.9)
  # Legend above panel B
  u <- par("usr")
  legend(u[1] + 8, u[4] + 0.02 * diff(u[3:4]),
      legend = c("Uranium (U)", "Th + K (detrital CGR)"),
      fill = c("#b2182b", "grey84"), border = "grey40",
      horiz = TRUE, bty = "n", xpd = NA, cex = 0.82, x.intersp = 0.35, yjust = 0)
  box()
  mtext("B", side = 3, adj = 0, line = 0.35, font = 2, cex = 1.15)
  # C (bottom-left): Th/U vs Th/K (clay mineralogy and redox regimes)
  par(mar = c(3.1, 3.6, 2.2, 0.9))
  plot(L$ThU[o], (L$Th / L$K)[o], log = "xy", pch = 16, cex = 0.42, col = ptc[o], xlim = c(0.3, 100),
      ylim = c(0.5, 50), xaxs = "i", yaxs = "i", xlab = "", ylab = "", axes = FALSE)
  axis(1, at = c(0.5, 1, 2, 5, 10, 20, 50, 100), labels = c(0.5, 1, 2, 5, 10, 20, 50, 100))
  axis(2, at = c(0.5, 1, 2, 5, 10, 20, 50), labels = c(0.5, 1, 2, 5, 10, 20, 50))
  box()
  title(xlab = "Th/U", line = 1.8)
  title(ylab = "Th/K", line = 2.3)
  fld <- c(28, 12, 3.5, 2)
  abline(h = fld, lty = c(2, 2, 1, 2), lwd = c(0.7, 0.7, 1.3, 0.7), col = "grey25")
  abline(v = c(2, 7), lty = 3, col = "grey25", lwd = 0.9)
  med_pt(L$ThU, L$Th / L$K, ord = c(1, 2, 4, 5, 3))
  text(c(0.78, 3.75, 26), 50, c("fixed U", "mixed", "leached U"), adj = c(0.5, -0.4), xpd = NA, font = 2, cex = 0.92)
  text(95, sqrt(c(50 * 28, 28 * 12, 12 * 3.5, 3.5 * 2, 2 * 0.5)),
      c("heavy Th minerals", "kaolinite", "mixed-layer clay", "illite", "micas, glauconite, feldspar"),
      adj = c(1, 0.5), col = "grey20", cex = 0.88)
  mtext("C", side = 3, adj = 0, line = 0.35, font = 2, cex = 1.15)
  # D (bottom-right): CGR vs authigenic U
  par(mar = c(3.1, 3.6, 2.2, 0.9))
  plot(L$CGR[o], L$Uauth[o], pch = 16, cex = 0.42, col = ptc[o], ylim = c(-6, 20), xlab = "", ylab = "")
  title(xlab = "Computed gamma-ray, CGR (API; U-free)", line = 1.8)
  title(ylab = "Authigenic U = U \u2212 Th/3 (ppm)", line = 2.3)
  abline(h = 0, lwd = 1.3, col = "grey25")
  med_pt(L$CGR, L$Uauth)
  u <- par("usr")
  bg_text(u[2] - 0.015 * diff(u[1:2]), 0.3, "detrital background", adj = c(1, 0), cex = 0.88)
  bg_text(u[1] + 0.025 * diff(u[1:2]), u[4] - 0.08 * diff(u[3:4]),
      sprintf("%.0f%% of samples > 0 ppm (y-axis to 20 ppm)", 100 * xp$uauth_pos), adj = c(0, 1), cex = 0.88)
  mtext("D", side = 3, adj = 0, line = 0.35, font = 2, cex = 1.15)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", c(fm_names, "formation median"), pch = c(rep(16, 5), 21), col = c(fm_col, "black"),
      pt.bg = c(rep(NA, 5), "white"), pt.cex = c(rep(1.3, 5), 1.6), ncol = 3, bty = "n", x.intersp = 0.8, y.intersp = 1.25)
})

# Fig. 4 (Section 4.1): Multi-log PCA biplot, electrofacies clusters (F1-F5) & DEPTH-domain stratigraphy ####
# Strictly in the depth domain (no age model, no orbital filtering and no evolutionary stages before Sections 4.2-5.3)
make_figure("Fig04_pca_facies", 222, function() {
  D <- FI_main$D; ld <- FI_main$ld3; ve <- FI_main$ve; ok_g <- FI_main$ok_g
  fcols <- fac_col
  fnms <- fac_lab_wrap
  ord_bar <- c(6, 5, 4, 3, 2, 1)
  fcols_stk <- fcols[ord_bar]

  layout(matrix(c(1, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7), nrow = 6, byrow = TRUE),
      widths = c(1.0, 1.24), heights = c(2.40, 0.56, 0.62, 0.62, 0.62, 1.62))
  par(oma = c(0, 0, 0, 0))

  # Panel A: Unit-circle 9-log PCA correlation biplot (objective PC1-PC3 labels, no over-interpretation)
  par(mar = c(3.2, 4.4, 1.5, 0.8))
  plot(NA, xlim = c(-1.26, 1.38), ylim = c(-1.12, 1.12), asp = 1,
      xlab = sprintf("PC1 (%.1f%%)", ve[1]),
      ylab = sprintf("PC2 (%.1f%%)", ve[2]))
  th <- seq(0, 2 * pi, length.out = 240)
  lines(cos(th), sin(th), lty = 2, col = "grey78", lwd = 0.8)
  abline(h = 0, v = 0, col = "grey82", lwd = 0.7)
  pc3col <- colorRampPalette(c("#2a78d6", "#d9d8d3", "#eb6834"))(101)
  arrows(0, 0, ld[, 1], ld[, 2], length = 0.055, col = "grey30", lwd = 0.9)
  ci3 <- pmin(pmax(1 + round((ld[, 3] + 1) / 2 * 100), 1), 101)
  points(ld[, 1], ld[, 2], pch = 21, bg = pc3col[ci3], col = "grey15", cex = 1.45, lwd = 0.7)
  vlab <- list("CGR", "Th", "K", expression(sqrt(U)), "RHOB", "NPHI", "PEF", "DT", "ln ILD")
  lp <- data.frame(
    dx  = c( 0.07,  0.06,  0.08,  0.07,  0.07,  0.07,  0.07,  0.07, -0.07),
    dy  = c( 0.03,  0.08, -0.02,  0.05, -0.06, -0.04,  0.07, -0.06,  0.04),
    adj = c( 0.00,  0.00,  0.00,  0.00,  0.00,  0.00,  0.00,  0.00,  1.00)
  )
  for (i in seq_along(vlab)) {
    text(ld[i, 1] + lp$dx[i], ld[i, 2] + lp$dy[i], vlab[[i]], cex = 0.84, adj = c(lp$adj[i], 0.5))
  }
  legend("bottomleft", c("-1", "0", "+1"), pt.bg = pc3col[c(1, 51, 101)], pch = 21, bty = "n",
      inset = c(0.015, 0.01), cex = 0.78, pt.cex = 1.25, title = sprintf("PC3 loading (%.1f%%)", ve[3]), title.cex = 0.78)
  plab("A")

  # Panel B: F1-F6 electrofacies clusters in PC1-PC2 space (excluding washouts)
  par(mar = c(3.2, 3.6, 1.5, 10.6))
  idx_g <- which(ok_g)
  o_pt <- idx_g[order(D$fac[idx_g])]
  pt_alpha <- ifelse(D$fac[o_pt] %in% c(1L, 6L), 0.96, 0.80)
  plot(D$PC1[o_pt], D$PC2[o_pt], pch = 19, cex = 0.38, col = mapply(adjustcolor, fcols[D$fac[o_pt]], pt_alpha),
      xlim = range(D$PC1[ok_g]) * c(1.04, 1.04), ylim = range(D$PC2[ok_g]) * c(1.04, 1.04),
      xlab = "PC1 (nine logs)", ylab = "PC2 (nine logs)")
  abline(h = 0, v = 0, col = "grey85", lwd = 0.7)
  u <- par("usr")
  legend(u[2] + 0.03 * diff(u[1:2]), u[4],
      legend = sprintf("%s (n = %d)", rev(fnms), rev(FI_main$fac_n)),
      pch = 19, col = rev(fcols), pt.cex = 1.35, bty = "n", cex = 0.74, xpd = NA, y.intersp = 1.48)
  plab("B")

  # Row 2: 3-row lithostratigraphic strip in DEPTH (Stage, enclosed Event box, Formation, AFB)
  par(mar = c(0.12, 4.8, 1.25, 0.8))
  strat_panel(b_d, xl_d)

  # Rows 3-5: PC1, PC2, PC3 depth series
  ord_z <- order(D$z)
  zz <- D$z[ord_z]
  pc_specs <- list(
    list(v = D$PC1[ord_z], lab = "PC1", col = "#1b7837", L = "C", yl = c(-4.8, 4.5), yat = c(-4, 0, 4)),
    list(v = D$PC2[ord_z], lab = "PC2", col = "#b2182b", L = "D", yl = c(-3.2, 6.4), yat = c(-2, 0, 2, 4, 6)),
    list(v = D$PC3[ord_z], lab = "PC3", col = "#2166ac", L = "E", yl = c(-4.6, 5.2), yat = c(-4, 0, 4))
  )
  for (j in seq_along(pc_specs)) {
    ps <- pc_specs[[j]]
    par(mar = c(0.22, 4.8, 0.22, 0.8))
    plot(zz, ps$v, type = "n", xlim = xl_d, ylim = ps$yl, xaxs = "i", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    axis(2, at = ps$yat)
    abline(h = 0, col = "grey82", lty = 3, lwd = 0.7)
    bounds_v(b_d, col = "grey55")
    lines(zz, ps$v, col = ps$col, lwd = 0.48)
    mtext(ps$lab, side = 2, line = 2.8, las = 0, cex = 0.90)
    plab(ps$L, inside = TRUE)
    box()
  }

  # Row 6: Panel F - Depth-domain electrofacies stratigraphy (5-m Gaussian moving shares + bottom sample column)
  # Gaussian weights with sd = 5 m / sqrt(12) (same variance as a 5-m equal-weight window), cut at 3 sd
  zw_grid <- seq(xl_d[1], xl_d[2], by = 0.25)
  sd_w <- 5 / sqrt(12)
  ok_f <- !is.na(D$fac_all)
  z_f <- D$z[ok_f]
  f_f <- D$fac_all[ok_f]
  F_depth <- matrix(NA_real_, length(zw_grid), 6)
  for (g in seq_along(zw_grid)) {
    d <- z_f - zw_grid[g]
    w <- exp(-0.5 * (d / sd_w)^2)
    w[abs(d) > 3 * sd_w] <- 0
    if (sum(w > 0) >= 3) {
      for (k in 1:6) {
        F_depth[g, k] <- 100 * sum(w * (f_f == k)) / sum(w)
      }
    }
  }

  par(mar = c(2.9, 4.8, 0.22, 0.8))
  plot(NA, xlim = xl_d, ylim = c(-22, 102), xaxs = "i", yaxs = "i", yaxt = "n", xlab = "", ylab = "")
  axis(2, at = c(0, 25, 50, 75, 100), labels = c("0", "25", "50", "75", "100"))
  mtext("Facies share (%)", side = 2, line = 2.8, las = 0, cex = 0.90)
  mtext("Depth (m)", side = 1, line = 1.75)
  cum_y <- matrix(0, nrow = length(zw_grid), ncol = 7)
  for (j in 1:6) {
    cum_y[, j + 1] <- cum_y[, j] + F_depth[, ord_bar[j]]
  }
  for (j in 1:6) {
    polygon(c(zw_grid, rev(zw_grid)), c(cum_y[, j], rev(cum_y[, j + 1])),
        col = fcols_stk[j], border = NA)
  }
  D_ord <- D[ord_z, ]
  dz_half <- pmin(c(diff(D_ord$z) / 2, 0.08), 0.3)
  ok_c <- !is.na(D_ord$fac_all)
  rect(D_ord$z[ok_c] - dz_half[ok_c], -20, D_ord$z[ok_c] + dz_half[ok_c], -3,
      col = fcols[D_ord$fac_all[ok_c]], border = NA)
  abline(h = -1.5, col = "white", lwd = 2.0); abline(h = -1.5, col = "grey35", lwd = 0.7)
  segments(b_d[c("flag", "sst", "Orcadia")], -22, b_d[c("flag", "sst", "Orcadia")], 102, lty = 3, col = "white", lwd = 1.1)
  segments(b_d[["AFB"]], -22, b_d[["AFB"]], 102, col = afb_col, lwd = 1.5)
  bg_text(xl_d[1] + 0.008 * diff(xl_d), 96, "F", adj = c(0, 1), cex = 1.15, col = "black", font = 2)
  bg_text(xl_d[2] - 0.010 * diff(xl_d), 96,
      "Top: 5-m Gaussian moving share; bottom: sample electrofacies column",
      adj = c(1, 1), cex = 0.78, col = "grey10", pad_x = 0.55, pad_y = 0.42)
  box()
})

# Precompute 405-kyr tracked-ridge extraction & TimeOpt quantile helper for Fig. 5 ####
q95_cols <- function(M, p = 0.95) {
  out <- numeric(ncol(M))
  for (j in seq_len(ncol(M))) {
    out[j] <- quantile(M[, j], p)
  }
  out
}
trk <- cbind(am[, 1], am[, 2])[seq(1, nrow(am), 10), ]
ex405_d <- as.matrix(extract_signal(tracked_cycle_curve = trk, wavelet = URAN_wt, period_up = 1.2, period_down = 0.8,
    add_mean = FALSE, tracked_cycle_period = 405, extract_cycle = 405))

# Fig. 5 (NEW COMBINED AGE-MODEL PLATE, Section 4.2): Stacked TimeOpt (A above B) + Depth CWT & Age Model (C-E) ####
make_figure("Fig05_age_model", 238, function() {
  a <- readRDS(file.path(tos_dir, "calib_shape_minimal_ar1.rds"))
  b <- readRDS(file.path(tos_dir, "calib_shape_minimal_pl.rds"))
  r <- a$res
  n95 <- q95_cols(a$M, 0.95)
  p95 <- q95_cols(b$M, 0.95)
  sr_rng <- range(am[, 3])
  i_pk <- which.min(r$p[r$rate >= 6 & r$rate <= 30]) + sum(r$rate < 6)
  sr_pk <- r$rate[i_pk]
  r2_pk <- r$r2opt[i_pk]

  # 2-col layout: A & B stacked in col 1 (aligned with C-E, leaving generous right whitespace); mean-power+cbar in col 2
  m_lay <- rbind(
    c(1, 0),
    c(2, 0),
    c(3, 0),
    c(4, 0),
    c(5, 6),
    c(7, 8),
    c(9, 0),
    c(10, 0)
  )
  layout(m_lay, widths = c(0.79, 0.21), heights = c(0.84, 0.94, 0.34, 0.48, 0.78, 1.70, 0.62, 0.68))
  par(oma = c(2.4, 0, 0, 0))

  # A: TimeOpt r2_opt vs same-rate red noise (stacked directly above B, aligned to C-E)
  par(mar = c(0.25, 4.6, 1.25, 0))
  yl_to <- c(0, max(c(r$r2opt, n95, p95)) * 1.08)
  plot(r$rate, r$r2opt, type = "n", xlim = c(0, 60), ylim = yl_to, xaxt = "n", xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  rect(sr_rng[1], -1, sr_rng[2], 1, col = adjustcolor(cc[["e405"]], 0.14), border = NA)
  polygon(c(r$rate, rev(r$rate)), c(n95, rep(0, length(n95))), col = "grey85", border = NA)
  abline(v = sr_pk, lty = 3, col = "grey30", lwd = 0.9)
  lines(r$rate, p95, lty = 2, col = cc[["e100"]], lwd = 1.1)
  lines(r$rate, r$r2opt, lwd = 1.55)
  points(sr_pk, r2_pk, pch = 19, cex = 0.75, col = "black")
  text(sr_pk + 0.9, yl_to[2] * 0.82, sprintf("%.1f cm/kyr", sr_pk), adj = c(0, 0.5), font = 2, cex = 0.86, col = "black")
  title(ylab = expression(r[opt]^2), line = 2.6)
  box()
  plab("A", "TimeOpt fit vs red noise")

  # B: TimeOpt same-rate p-value (directly beneath A, sharing x-axis)
  par(mar = c(2.55, 4.6, 1.10, 0))
  plot(r$rate, r$p, type = "n", log = "y", xlim = c(0, 60), ylim = c(0.004, 1), xlab = "", ylab = "", yaxt = "n", xaxs = "i")
  rect(sr_rng[1], 1e-6, sr_rng[2], 10, col = adjustcolor(cc[["e405"]], 0.14), border = NA)
  abline(h = 0.05, lty = 3, col = "grey30")
  abline(v = sr_pk, lty = 3, col = "grey30", lwd = 0.9)
  lines(r$rate, r$p, lwd = 1.2)
  lines(r$rate, b$res$p, col = cc[["e100"]], lty = 2, lwd = 1.0)
  points(sr_pk, r$p[i_pk], pch = 19, cex = 0.75, col = "black")
  axis(2, at = c(0.005, 0.05, 0.5), labels = c("0.005", "0.05", "0.5"), las = 1)
  title(ylab = "Same-rate p", line = 2.6)
  title(xlab = "Mean sedimentation rate (cm/kyr)", line = 1.55)
  box()
  plab("B", "Same-rate significance")

  # Row 3: Shared outside TimeOpt legend (clean 2x2 grid centred under A & B)
  par(mar = c(0.05, 4.6, 0.05, 0)); plot.new()
  legend("center",
      c("record", "AR(1) noise (95th pct.)", "power-law noise (95th pct.)", "405-kyr ridge sed. rate (4.5-17.7 cm/kyr)"),
      lty = c(1, NA, 2, NA), lwd = c(1.55, NA, 1.1, NA), pch = c(NA, 15, NA, 15),
      col = c("black", "grey85", cc[["e100"]], adjustcolor(cc[["e405"]], 0.30)),
      pt.cex = c(1, 1.7, 1, 1.7), ncol = 2, bty = "n", cex = 0.80, x.intersp = 0.7, xpd = NA)

  # Row 3: 3-row stratigraphic strip in depth
  par(mar = c(0.08, 4.6, 1.15, 0))
  strat_panel(b_d, xl_d)

  # Row 4: C (top) - sqrt(U) & tracked 405-kyr ridge in depth + right legend
  par(mar = c(0, 4.6, 0.08, 0))
  yr <- range(URAN[, 2])
  plot(URAN, type = "n", xlim = xl_d, ylim = c(yr[1], yr[2] * 1.1), xaxs = "i", xaxt = "n", xlab = "", ylab = "")
  title(ylab = expression(sqrt(U) ~ "(" * sqrt(ppm) * ")"), line = 2.5)
  bounds_v(b_d)
  lines(URAN, col = "grey45", lwd = 0.45)
  m0 <- mean(URAN[, 2])
  lines(ex405_d[, 1], m0 + 2 * ex405_d[, 2], col = cc[["e405"]], lwd = 1.7)
  plab("C", inside = TRUE)
  par(mar = c(0, 0.5, 0.08, 0.2)); plot.new()
  segments(0.02, 0.78, 0.22, 0.78, col = "grey45", lwd = 0.8)
  text(0.28, 0.78, expression(sqrt(U)), adj = c(0, 0.5), cex = 0.88)
  segments(0.02, 0.54, 0.22, 0.54, col = cc[["e405"]], lwd = 1.7)
  text(0.28, 0.54, "405-kyr ecc.\n(tracked ridge,\nampl. \u00d7 2)", adj = c(0, 1), cex = 0.84, xpd = NA)

  # Row 5: Depth CWT scalogram + Mean power & colourbar
  par(mar = c(0, 4.6, 0, 0))
  yl <- log2(c(0.5, 256))
  zl <- scalogram_img(URAN_wt, ylim = yl, xlim = xl_d, xaxt = "n")
  at <- c(1, 2, 4, 8, 16, 32, 64, 128)
  axis(2, at = log2(at), labels = at)
  title(ylab = "Period (m)", line = 2.6)
  abline(v = b_d[c("flag", "sst", "Orcadia")], lty = 3, col = "white", lwd = 0.9)
  abline(v = b_d[["AFB"]], col = afb_col, lwd = 1.2)
  rat <- c(1, 100 / 405, 30.6 / 405, 19.8 / 405)
  lab <- c("405-kyr ecc. (tracked ridge)", "~100-kyr ecc.", "obliquity (~30.6 kyr)", "precession (~19.8 kyr)")
  for (j in seq_along(rat)) {
    lines(am[, 1], log2(am[, 2] * rat[j]), col = "white", lwd = if (j == 1) { 2.1 } else { 1.15 },
        lty = if (j == 1) { 1 } else { 2 })
    xlab_at <- 2990
    y_lbl <- log2(approx(am[, 1], am[, 2], xlab_at)$y * rat[j]) + 0.34
    dark_pill_text(xlab_at, y_lbl, lab[j], col = "white", adj = c(0, 0.5), cex = 0.88)
  }
  par(mar = c(0, 0.30, 0, 4.5))
  plot(URAN_wt$Power.avg, log2(URAN_wt$Period), type = "l", ylim = yl, yaxs = "i", yaxt = "n", xlab = "", ylab = "",
      lwd = 1, xaxt = "n")
  pw_tk <- pretty(range(URAN_wt$Power.avg), 3)
  pw_tk <- pw_tk[pw_tk > 0 & pw_tk <= max(URAN_wt$Power.avg) * 1.02]
  axis(1, at = pw_tk, mgp = c(1.4, 0.25, 0), tcl = -0.2)
  mtext("Mean power", side = 1, line = 1.2, cex = 0.88)
  pm <- median(am[, 2]) * rat
  abline(h = log2(pm), col = c(cc[["e405"]], "#b34700", cc[["obl"]], cc[["prec"]]), lty = 2, lwd = 1)
  bg_text(par("usr")[2] - 0.03 * diff(par("usr")[1:2]), log2(pm), c("405-kyr", "~100-kyr", "obl.", "prec."),
      adj = c(1, -0.3), cex = 0.82, col = c(cc[["e405"]], "#b34700", cc[["obl"]], cc[["prec"]]))
  cbar_right(zl, off = 0.05, wd = 0.08, cex = 0.86)

  # Row 6: D - Sedimentation rate
  par(mar = c(0, 4.6, 0, 0))
  plot(am[, 1], am[, 3], type = "n", xlim = xl_d, ylim = c(floor(min(am[, 3])) - 1, 20), xaxs = "i", xaxt = "n",
      xlab = "", ylab = "", yaxt = "n")
  axis(2, at = c(4, 8, 12, 16))
  title(ylab = "Sed. rate\n(cm/kyr)", line = 2.3)
  bounds_v(b_d)
  abline(h = sr_mean, lty = 2, col = "grey40")
  lines(am[, 1], am[, 3], lwd = 1.6, col = cc[["e405"]])
  text(3200, sr_mean, sprintf("mean %.1f cm/kyr", sr_mean), adj = c(0, -0.5), col = "grey30", cex = 0.90)
  plab("D", inside = TRUE)

  # Row 7: E - Age-depth curve
  par(mar = c(0.1, 4.6, 0, 0))
  plot(am[, 1], am[, 4], type = "n", xlim = xl_d, ylim = c(0, max(am[, 4]) * 1.06), xaxs = "i", xlab = "", ylab = "",
      yaxt = "n")
  axis(2, at = seq(0, 5000, 1000))
  title(ylab = "Time (kyr)", line = 2.6)
  bounds_v(b_d)
  lines(am[, 1], am[, 4], lwd = 1.6)
  plab("E", inside = TRUE)
  mtext("Depth (m)", side = 1, line = 1.65)
})

# Fig. 6: Astronomical cycles in the tuned square-root uranium record ####
# CWT up to 4096 kyr, so that the ~1.2-Myr and ~2.4-Myr cycles fall inside the period axis
URAN_time_wt_long <- analyze_wavelet(URAN_time, lowerPeriod = 2, upperPeriod = 4096, omega_nr = 10, verbose = FALSE)
# The ~1.2- and ~2.4-Myr cycles are shown only as spectral peaks (bands centred on the mean-power peaks at 1.36 and
# 1.97 Myr, without an astronomical attribution); their band-pass filters are in Supplementary Fig. 6
long_cols <- c("grey40", "grey62")
# Filtered cycles and envelopes are plotted in standard deviations of the sqrt(U) record (sd_U), without rescaling each
# filter, so their amplitudes are not exaggerated relative to the record. The only exception is the 405-kyr component of
# the ~100-kyr envelope (Fig. 6 B, dashed), a phase comparison scaled to the standard deviation of the 405-kyr filter.
sd_U <- sd(FU$x[, 2])
in_sdU <- function(f) f[, 2] / sd_U
f405_env <- FU$f100_h_405[, 2] * sd(FU$f405[, 2]) / sd(FU$f100_h_405[, 2]) / sd_U
# Shifted upwards so that it runs just above the 405-kyr filter (closest approach 0.1 sigma) and both curves stay readable
f405_env_off <- max(in_sdU(FU$f405) - approx(FU$f100_h_405[, 1], f405_env, FU$f405[, 1], rule = 2)$y, na.rm = TRUE) + 0.1
f405_env <- f405_env + f405_env_off
filt_v <- c(in_sdU(FU$f405), in_sdU(FU$f100), in_sdU(FU$f100_h), in_sdU(FU$obl), in_sdU(FU$obl_h), in_sdU(FU$prec),
    in_sdU(FU$prec_h))
# Fig. 6 B-E: one vertical range for sqrt(U) (standardised), the filters and the envelopes; Fig. 9 D-F: one range for
# the filters and envelopes (sqrt(U) is in panel B there)
filt_yl <- range(c(zsc(FU$x[, 2]), filt_v, f405_env), na.rm = TRUE)
filt_yl <- filt_yl + c(-0.05, 0.05) * diff(filt_yl)
filt9_yl <- 1.1 * range(filt_v, na.rm = TRUE)
make_figure("Fig06_cycles_time", 182, function() {
  layout(matrix(c(1, 0, 2, 3, 4, 0, 5, 0, 6, 0, 7, 0), 6, byrow = TRUE), widths = c(1, 0.15),
      heights = c(0.48, 1.45, 0.6, 0.6, 0.6, 0.68))
  par(oma = c(2.6, 0, 0, 4.4))
  par(mar = c(0.3, 5.2, 1.4, 0))
  strat_panel(b_t, xl_t)
  par(mar = c(0.3, 5.2, 0.3, 0))
  yl <- log2(c(5, 4096))
  zl <- scalogram_img(URAN_time_wt_long, ylim = yl, xlim = xl_t, xaxt = "n")
  plab("A", inside = TRUE, col = "white")
  at <- c(5, 10, 20, 40, 100, 200, 405, 1200, 2400)
  axis(2, at = log2(at), labels = at)
  title(ylab = "Period (kyr)", line = 2.6)
  # Spectral bands as in Supplementary Figs 7 and 8: ~100 kyr widened to 60-135 kyr so that it covers the main
  # mean-power peak (88.6 kyr), and the ~200-kyr eccentricity peak (195 kyr) shown at 160-245 kyr; the band-pass
  # filters in B-E are unchanged (~100 kyr: 85-135 kyr)
  bands <- data.frame(lo = c(1900, 1000, 305, 160, 60, 25.6, 12.4), hi = c(3200, 1550, 505, 245, 135, 35.6, 23.8),
      lab = c("~2.4-Myr cycle", "~1.2-Myr cycle", "405-kyr eccentricity", "~200-kyr eccentricity",
          "~100-kyr eccentricity", "obliquity", "precession"),
      col = c(long_cols, cc[["e405"]], "#e7298a", cc[["e100"]], cc[["obl"]], cc[["prec"]]),
      stringsAsFactors = FALSE)
  for (j in seq_len(nrow(bands))) {
    segments(xl_t[1], log2(c(bands$lo[j], bands$hi[j])), xl_t[2], log2(c(bands$lo[j], bands$hi[j])),
        col = adjustcolor("white", 0.6), lty = 3, lwd = 0.7)
    dark_pill_text(xl_t[1] + 0.045 * diff(xl_t), log2(sqrt(bands$lo[j] * bands$hi[j])), bands$lab[j],
        col = "white", adj = c(0, 0.5), cex = 0.92)
  }
  abline(v = b_t[c("flag", "sst", "Orcadia")], lty = 3, col = "white", lwd = 0.9)
  abline(v = b_t[["AFB"]], col = afb_col, lwd = 1.2)
  par(mar = c(0.3, 0.25, 0.3, 0))
  plot(URAN_time_wt_long$Power.avg, log2(URAN_time_wt_long$Period), type = "l", ylim = yl, yaxs = "i", yaxt = "n",
      xlab = "", ylab = "", lwd = 1, xaxt = "n")
  pw6_tk <- pretty(range(URAN_time_wt_long$Power.avg), 3)
  pw6_tk <- pw6_tk[pw6_tk > 0 & pw6_tk <= max(URAN_time_wt_long$Power.avg) * 1.02]
  axis(1, at = pw6_tk, mgp = c(1.4, 0.25, 0), tcl = -0.2)
  mtext("Mean power", side = 1, line = 1.2)
  u <- par("usr")
  rect(u[1], log2(bands$lo), u[2], log2(bands$hi), col = adjustcolor(bands$col, 0.25), border = NA)
  cbar_right(zl)
  zU <- zsc(FU$x[, 2])
  pnl <- function(L, title, yl = c(-4.2, 6.5), last = FALSE, yat = NULL) {
    par(mar = c(if (last) { 0.3 } else { 0.25 }, 5.2, 0.25, 0))
    plot(NA, xlim = xl_t, ylim = yl, xaxs = "i", xaxt = if (last) { "s" } else { "n" }, xlab = "", ylab = "",
        yaxt = if (is.null(yat)) { "s" } else { "n" })
    if (!is.null(yat)) {
      axis(2, at = yat)
    }
    bounds_v(b_t, col = "grey55")
    if (!is.null(title)) {
      plab(L, title, inside = TRUE)
    }
  }
  # B-E share one vertical scale (filt_yl), which holds the standardised sqrt(U) record without clipping
  data_line <- function() lines(FU$x[, 1], zU, col = "grey70", lwd = 0.35)
  # Keys of B-E sit to the right of each panel, outside the plotting area, centred on the panel (B slightly lower, clear of the mean-power axis title of A)
  side_legend <- function(labs, cols, lwds, ltys = 1, yf = 0.5) {
    u <- par("usr")
    legend(u[2] + 0.008 * diff(u[1:2]), u[3] + yf * diff(u[3:4]), yjust = 0.5, legend = labs, col = cols, lwd = lwds, lty = ltys, bty = "n",
        xpd = NA, seg.len = 1.5, x.intersp = 0.5, y.intersp = 1.15, cex = 0.9)
  }
  pnl("B", "405-kyr eccentricity", yl = filt_yl)
  ndc_top <- par("fig")[4]
  data_line()
  lines(FU$f405[, 1], in_sdU(FU$f405), col = cc[["e405"]], lwd = 1.8)
  # Short dashes with short gaps, so that the curve reads as continuous
  # In the ~100-kyr colour (its source), so that it stands apart from the blue 405-kyr filter
  lines(FU$f100_h_405[, 1], f405_env, col = cc[["e100"]], lwd = 1.3, lty = "21")
  side_legend(c(expression(sqrt(U)), "405-kyr ecc.: record", "405-kyr ecc. from", "~100-kyr envelope", "(rescaled, shifted up)"),
      c("grey70", cc[["e405"]], cc[["e100"]], NA, NA), lwds = c(0.8, 1.8, 1.3, NA, NA), ltys = c("solid", "solid", "21", "blank", "blank"),
      yf = 0.3)
  pnl("C", "~100-kyr eccentricity", yl = filt_yl)
  data_line()
  lines(FU$f100[, 1], in_sdU(FU$f100), col = cc[["e100"]], lwd = 0.8)
  lines(FU$f100_h[, 1], in_sdU(FU$f100_h), col = "black", lwd = 1)
  side_legend(c(expression(sqrt(U)), "~100-kyr ecc.", "envelope"), c("grey70", cc[["e100"]], "black"),
      lwds = c(0.8, 1, 1))
  pnl("D", "Obliquity", yl = filt_yl)
  data_line()
  lines(FU$obl[, 1], in_sdU(FU$obl), col = cc[["obl"]], lwd = 0.5)
  lines(FU$obl_h[, 1], in_sdU(FU$obl_h), col = "black", lwd = 0.9)
  side_legend(c(expression(sqrt(U)), "obliquity", "envelope"), c("grey70", cc[["obl"]], "black"), lwds = c(0.8, 1, 1))
  pnl("E", "Precession", yl = filt_yl, last = TRUE)
  data_line()
  lines(FU$prec[, 1], in_sdU(FU$prec), col = cc[["prec"]], lwd = 0.4)
  lines(FU$prec_h[, 1], in_sdU(FU$prec_h), col = "black", lwd = 0.9)
  side_legend(c(expression(sqrt(U)), "precession", "envelope"), c("grey70", cc[["prec"]], "black"), lwds = c(0.8, 1, 1))
  ndc_bot <- par("fig")[3]
  text(grconvertX(0.012, "ndc", "user"), grconvertY((ndc_top + ndc_bot) / 2, "ndc", "user"),
      expression("Standardised amplitude (" * sigma * ")"), srt = 90, xpd = NA)
  mtext("Time (kyr; floating, 0 = top of the record)", side = 1, line = 1.7)
})


# Shared drawing of the time-domain wavelet panels of Fig. 6 and Supplementary Figs 7 and 8 ####
# Bands of the time-domain CWT panels of Supplementary Figs 7 and 8, centred on the mean-power peaks of the tuned
# square-root uranium record: ~100 kyr 60-135 kyr (peak 88.6 kyr, half-power 55-114 kyr), ~1.2 Myr 1.0-1.55 Myr (peak
# 1.36 Myr), ~2.4 Myr 1.9-3.2 Myr (peak 1.97 Myr) and ~200 kyr 160-245 kyr (peak 195 kyr; the ~200-kyr eccentricity
# cycle of Hilgen et al. 2020). The band-pass filters of Fig. 6 are unchanged.
t_bands <- data.frame(lo = c(1900, 1000, 305, 160, 60, 25.6, 12.4), hi = c(3200, 1550, 505, 245, 135, 35.6, 23.8),
    lab = c("~2.4-Myr cycle", "~1.2-Myr cycle", "405-kyr eccentricity", "~200-kyr eccentricity",
        "~100-kyr eccentricity", "obliquity", "precession"),
    col = c(long_cols, cc[["e405"]], "#e7298a", cc[["e100"]], cc[["obl"]], cc[["prec"]]),
    stringsAsFactors = FALSE)
t_ylim <- log2(c(5, 4096))
t_at <- c(5, 10, 20, 40, 100, 200, 405, 1200, 2400)
cwt_time_panel <- function(w, letter, name = NULL, band_labels = TRUE, lab_x = 0.045, lab_cex = 1) {
  zl <- scalogram_img(w, ylim = t_ylim, xlim = xl_t, xaxt = "n")
  axis(2, at = log2(t_at), labels = t_at)
  title(ylab = "Period (kyr)", line = 2.6)
  for (j in seq_len(nrow(t_bands))) {
    segments(xl_t[1], log2(c(t_bands$lo[j], t_bands$hi[j])), xl_t[2], log2(c(t_bands$lo[j], t_bands$hi[j])),
        col = adjustcolor("white", 0.6), lty = 3, lwd = 0.7)
    if (band_labels) {
      dark_pill_text(xl_t[1] + lab_x * diff(xl_t), log2(sqrt(t_bands$lo[j] * t_bands$hi[j])), t_bands$lab[j],
          col = "white", adj = c(0, 0.5), cex = lab_cex)
    }
  }
  abline(v = b_t[c("flag", "sst", "Orcadia")], lty = 3, col = "white", lwd = 0.9)
  abline(v = b_t[["AFB"]], col = afb_col, lwd = 1.2)
  if (!is.null(letter)) {
    mtext(letter, side = 3, adj = 0, line = 0.2, font = 2, cex = 1.15, col = "black")
    if (!is.null(name)) {
      u <- par("usr")
      x_off <- u[1] + strwidth(paste0(letter, "  "), font = 2, cex = 1.15)
      mtext(name, side = 3, adj = 0, line = 0.2, at = x_off, font = 2, cex = 1.0, col = "black")
    }
  } else if (!is.null(name)) {
    mtext(name, side = 3, adj = 0, line = 0.2, font = 2, cex = 1.0, col = "black")
  }
  invisible(zl)
}
t_abbr <- c("~2.4 Myr", "~1.2 Myr", "405-kyr ecc.", "~200-kyr ecc.", "~100-kyr ecc.", "obl.", "prec.")
power_panel <- function(w, letter = NULL, xaxis = TRUE, zl = NULL, band_lab = FALSE) {
  plot(w$Power.avg, log2(w$Period), type = "l", ylim = t_ylim, yaxs = "i", yaxt = "n", xlab = "", ylab = "",
      lwd = 1, xaxt = "n")
  u <- par("usr")
  rect(u[1], log2(t_bands$lo), u[2], log2(t_bands$hi), col = adjustcolor(t_bands$col, 0.25), border = NA)
  lines(w$Power.avg, log2(w$Period), lwd = 1)
  if (band_lab) {
    # White backing keeps the band names readable where the mean-power curve crosses them
    bg_text(u[2] - 0.03 * diff(u[1:2]), log2(sqrt(t_bands$lo * t_bands$hi)), t_abbr, adj = c(1, 0.5), cex = 0.85,
        col = "black")
  }
  pw_p_tk <- pretty(range(w$Power.avg), 3)
  pw_p_tk <- pw_p_tk[pw_p_tk > 0 & pw_p_tk <= max(w$Power.avg) * 1.02]
  axis(1, at = pw_p_tk, mgp = c(1.4, 0.2, 0), tcl = -0.2, cex.axis = 0.9)
  if (xaxis) {
    mtext("Mean power", side = 1, line = 1.2)
  }
  if (!is.null(zl)) {
    cbar_right(zl)
  }
  if (!is.null(letter)) {
    plab(letter)
  }
}

# Supplementary Fig. 8: ~1.2- and ~2.4-Myr cycles band-pass filtered from the tuned square-root uranium record
# and from the corresponding orbital amplitude envelopes (obliquity for ~1.2 Myr; ~100-kyr and 405-kyr eccentricity for ~2.4 Myr) ####
# Taner filters on the bands of the mean-power peaks (1.0-1.55 and 1.9-3.2 Myr; peaks at 1.34 and 2.21 Myr)
f405_env_h <- hilbert(FU$f405, genplot = FALSE, verbose = FALSE)
long_f <- list(
  taner(FU$x, flow = 1 / 1550, fhigh = 1 / 1000, roll = 10^10, xmax = 1 / 500, addmean = FALSE, genplot = FALSE, verbose = FALSE),
  taner(FU$x, flow = 1 / 3200, fhigh = 1 / 1900, roll = 10^10, xmax = 1 / 500, addmean = FALSE, genplot = FALSE, verbose = FALSE)
)
long_am_obl  <- taner(FU$obl_h,  flow = 1 / 1550, fhigh = 1 / 1000, roll = 10^10, xmax = 1 / 500, addmean = FALSE, genplot = FALSE, verbose = FALSE)
long_am_100  <- taner(FU$f100_h, flow = 1 / 3200, fhigh = 1 / 1900, roll = 10^10, xmax = 1 / 500, addmean = FALSE, genplot = FALSE, verbose = FALSE)
long_am_405  <- taner(f405_env_h, flow = 1 / 3200, fhigh = 1 / 1900, roll = 10^10, xmax = 1 / 500, addmean = FALSE, genplot = FALSE, verbose = FALSE)

make_figure("FigS08_long_cycles", 180, function() {
  layout(matrix(1:5, 5), heights = c(0.54, 1.05, 1.05, 1.05, 1.18))
  par(oma = c(2.6, 0, 0, 12.8))
  par(mar = c(0.25, 4.6, 1.4, 0.2))
  strat_panel(b_t, xl_t)
  zU <- zsc(FU$x[, 2])
  yl_u <- range(zU, na.rm = TRUE)
  yl_u <- yl_u + c(-0.06, 0.06) * diff(yl_u)
  am_ex <- 10
  am_y0 <- 5.5
  side_leg <- function(labs, cols, lwds, ltys = 1) {
    u <- par("usr")
    x_in <- grconvertX(u[2], "user", "inches")
    x_leg <- grconvertX(x_in + 0.58, "inches", "user")
    legend(x_leg, mean(u[3:4]), yjust = 0.5, legend = labs, col = cols, lwd = lwds, lty = ltys,
        bty = "n", xpd = NA, seg.len = 1.4, x.intersp = 0.5, y.intersp = 1.25, cex = 0.88)
  }
  am_axis4 <- function(col_ax) {
    tks <- c(-0.2, 0, 0.2)
    axis(4, at = am_y0 + am_ex * tks, labels = sprintf("%.1f", tks),
        col = col_ax, col.ticks = col_ax, col.axis = col_ax, lwd = 0.9)
  }
  pnl_s6 <- function(L, ttl, last = FALSE) {
    par(mar = c(if (last) { 0.3 } else { 0.35 }, 4.6, 1.2, 0.2))
    plot(NA, xlim = xl_t, ylim = yl_u, xaxs = "i", xaxt = if (last) { "s" } else { "n" }, xlab = "", ylab = "")
    bounds_v(b_t, col = "grey55")
    lines(FU$x[, 1], zU, col = "grey28", lwd = 0.75)
    mtext(L, side = 3, adj = 0, line = 0.2, font = 2, cex = 1.15)
    mtext(ttl, side = 3, adj = 0, line = 0.2, at = xl_t[1] + strwidth("A  ", font = 2, cex = 1.15), font = 2, cex = 0.96)
  }
  # A: directly extracted ~1.2- and ~2.4-Myr filters of sqrt(U) in the same plot, vertically separated (unrescaled)
  pnl_s6("A", "~1.2- and ~2.4-Myr cycles from \u221aU")
  ndc_top <- par("fig")[4]
  abline(h = c(4.5, 7.5), col = "grey82", lty = 3, lwd = 0.6)
  lines(long_f[[1]][, 1], 4.5 + long_f[[1]][, 2] / sd_U, col = cc[["obl"]], lwd = 1.9)
  lines(long_f[[2]][, 1], 7.5 + long_f[[2]][, 2] / sd_U, col = cc[["e100"]], lwd = 1.9)
  side_leg(c(expression(sqrt(U)), "~1.2-Myr (+4.5\u03c3)", "~2.4-Myr (+7.5\u03c3)"),
      c("grey28", cc[["obl"]], cc[["e100"]]), c(0.95, 1.9, 1.9))
  # B: obliquity, its Hilbert envelope and the ~1.2-Myr cycle extracted from that envelope (right-hand scale)
  pnl_s6("B", "Obliquity, Hilbert envelope and ~1.2-Myr AM")
  ndc_am_top <- par("fig")[4]
  abline(h = am_y0, col = "grey82", lty = 3, lwd = 0.6)
  lines(FU$obl[, 1], FU$obl[, 2] / sd_U, col = adjustcolor(cc[["obl"]], 0.75), lwd = 0.55)
  lines(FU$obl_h[, 1], FU$obl_h[, 2] / sd_U, col = "black", lwd = 0.95)
  lines(long_am_obl[, 1], am_y0 + am_ex * long_am_obl[, 2] / sd_U, col = cc[["obl"]], lwd = 2.0)
  am_axis4(cc[["obl"]])
  side_leg(c(expression(sqrt(U)), "obliquity", "Hilbert env.", "~1.2-Myr AM", "(right axis)"),
      c("grey28", adjustcolor(cc[["obl"]], 0.85), "black", cc[["obl"]], NA), c(0.95, 0.8, 0.95, 2.0, NA))
  # C: ~100-kyr eccentricity, its Hilbert envelope and the ~2.4-Myr cycle extracted from that envelope (right-hand scale)
  pnl_s6("C", "~100-kyr eccentricity, Hilbert envelope and ~2.4-Myr AM")
  abline(h = am_y0, col = "grey82", lty = 3, lwd = 0.6)
  lines(FU$f100[, 1], FU$f100[, 2] / sd_U, col = adjustcolor(cc[["e100"]], 0.75), lwd = 0.7)
  lines(FU$f100_h[, 1], FU$f100_h[, 2] / sd_U, col = "black", lwd = 0.95)
  lines(long_am_100[, 1], am_y0 + am_ex * long_am_100[, 2] / sd_U, col = cc[["e100"]], lwd = 2.0)
  am_axis4(cc[["e100"]])
  side_leg(c(expression(sqrt(U)), "~100-kyr ecc.", "Hilbert env.", "~2.4-Myr AM", "(right axis)"),
      c("grey28", adjustcolor(cc[["e100"]], 0.85), "black", cc[["e100"]], NA), c(0.95, 0.9, 0.95, 2.0, NA))
  # D: 405-kyr eccentricity, its Hilbert envelope and the ~2.4-Myr cycle extracted from that envelope (right-hand scale)
  pnl_s6("D", "405-kyr eccentricity, Hilbert envelope and ~2.4-Myr AM", last = TRUE)
  abline(h = am_y0, col = "grey82", lty = 3, lwd = 0.6)
  lines(FU$f405[, 1], FU$f405[, 2] / sd_U, col = adjustcolor(cc[["e405"]], 0.75), lwd = 0.9)
  lines(f405_env_h[, 1], f405_env_h[, 2] / sd_U, col = "black", lwd = 0.95)
  lines(long_am_405[, 1], am_y0 + am_ex * long_am_405[, 2] / sd_U, col = cc[["e405"]], lwd = 2.0)
  am_axis4(cc[["e405"]])
  side_leg(c(expression(sqrt(U)), "405-kyr ecc.", "Hilbert env.", "~2.4-Myr AM", "(right axis)"),
      c("grey28", adjustcolor(cc[["e405"]], 0.85), "black", cc[["e405"]], NA), c(0.95, 1.0, 0.95, 2.0, NA))
  ndc_bot <- par("fig")[3]
  text(grconvertX(0.014, "ndc", "user"), grconvertY((ndc_top + ndc_bot) / 2, "ndc", "user"),
      expression("Standardised amplitude (" * sigma * " of " * sqrt(U) * ")"), srt = 90, xpd = NA)
  x_axr <- grconvertX(grconvertX(par("usr")[2], "user", "inches") + 0.44, "inches", "user")
  text(x_axr, grconvertY((ndc_am_top + ndc_bot) / 2, "ndc", "user"),
      expression("Hilbert-envelope AM amplitude (" * sigma * " of " * sqrt(U) * ")"), srt = 90, xpd = NA)
  mtext("Time (kyr; floating, 0 = top of the record)", side = 1, line = 1.7)
})

# Supplementary Fig. 9: wavelet spectra of the accessory spectral gamma-ray proxies (same CWT and layout as Fig. 6) ####
acc_list <- list(list(x = FGR$x, name = expression(bold(sqrt("GR")))), list(x = FUT$x, name = "U/Th"),
    list(x = FTK$x, name = "Th/K"), list(x = linterp(Th_time, genplot = FALSE, verbose = FALSE), name = "Th"),
    list(x = linterp(K_time, genplot = FALSE, verbose = FALSE), name = "K"))
acc_wt <- vector("list", length(acc_list))
for (.i_acc in seq_along(acc_list)) {
  acc_wt[.i_acc] <- list(analyze_wavelet(acc_list[[.i_acc]]$x, lowerPeriod = 2, upperPeriod = 4096, omega_nr = 10,
      verbose = FALSE))
}
make_figure("FigS09_cwt_accessory", 226, function() {
  n <- length(acc_wt)
  m <- matrix(0, n + 1, 2)
  m[1, 1] <- 1
  for (i in seq_len(n)) {
    m[i + 1, ] <- c(2 * i, 2 * i + 1)
  }
  layout(m, widths = c(1, 0.15), heights = c(0.48, rep(1, n)))
  par(oma = c(2.6, 0, 0, 4.4))
  par(mar = c(0.3, 5.2, 1.4, 0))
  strat_panel(b_t, xl_t)
  for (i in seq_len(n)) {
    par(mar = c(if (i == n) { 0.3 } else { 0.7 }, 5.2, 1.15, 0))
    zl <- cwt_time_panel(acc_wt[[i]], LETTERS[i], acc_list[[i]]$name, band_labels = TRUE, lab_cex = 0.78)
    if (i == n) {
      axis(1)
      mtext("Time (kyr; floating, 0 = top of the record)", side = 1, line = 1.7)
    }
    par(mar = c(if (i == n) { 0.3 } else { 0.7 }, 0.25, 1.15, 0))
    power_panel(acc_wt[[i]], xaxis = (i == n), zl = zl, band_lab = FALSE)
  }
})

# Supplementary Fig. 10 (petrophysics): time-domain CWT scalograms of compaction-detrended U-free logs ####
# Proves sustained orbital pacing in Stage 2 (upper Orcadia) and Stage 3c (Eday Marl) directly in raw physical logs
# (D_pet is built once at the top of this script via build_petro_df())

t_pet <- seq(0, floor(max(D_pet$t)), by = 1.5)
ord_pet <- order(D_pet$t)
mk_pet_ts <- function(v, gauge = TRUE) {
  sel <- if (gauge) (!D_pet$wash & is.finite(v)) else is.finite(v)
  y <- approx(D_pet$t[sel], v[sel], t_pet, rule = 2)$y
  cbind(t_pet, (y - mean(y, na.rm = TRUE)) / sd(y, na.rm = TRUE))
}
pet_list <- list(
    list(x = mk_pet_ts(D_pet$dlr_dt, TRUE),   name = expression(bold("Passey " * Delta * "log R (U-free, excluding washouts)"))),
    list(x = mk_pet_ts(D_pet$RHOB_dt, TRUE),  name = "Bulk density, RHOB (detrended, excluding washouts)"),
    list(x = mk_pet_ts(D_pet$DT_dt, TRUE),    name = "Sonic transit time, DT (detrended, excluding washouts)"),
    list(x = mk_pet_ts(D_pet$PEF, TRUE),      name = "Photoelectric factor, PEF (excluding washouts)"),
    list(x = mk_pet_ts(D_pet$CGR, FALSE),     name = "Computed gamma-ray, CGR (U-free)"))
pet_wt <- vector("list", length(pet_list))
for (.i_pet in seq_along(pet_list)) {
  pet_wt[.i_pet] <- list(analyze_wavelet(pet_list[[.i_pet]]$x, lowerPeriod = 4, upperPeriod = 4096, omega_nr = 10,
      verbose = FALSE))
}
make_figure("FigS10_cwt_petrophysics", 226, function() {
  n <- length(pet_wt)
  m <- matrix(0, n + 1, 2)
  m[1, 1] <- 1
  for (i in seq_len(n)) {
    m[i + 1, ] <- c(2 * i, 2 * i + 1)
  }
  layout(m, widths = c(1, 0.15), heights = c(0.48, rep(1, n)))
  par(oma = c(2.6, 0, 0, 4.4))
  par(mar = c(0.3, 5.2, 1.4, 0))
  strat_panel(b_t, xl_t)
  for (i in seq_len(n)) {
    par(mar = c(if (i == n) { 0.3 } else { 0.7 }, 5.2, 1.15, 0))
    zl <- cwt_time_panel(pet_wt[[i]], LETTERS[i], pet_list[[i]]$name, band_labels = TRUE, lab_cex = 0.80)
    if (i == n) {
      axis(1)
      mtext("Time (kyr; floating, 0 = top of the record)", side = 1, line = 1.7)
    }
    par(mar = c(if (i == n) { 0.3 } else { 0.7 }, 0.25, 1.15, 0))
    power_panel(pet_wt[[i]], xaxis = (i == n), zl = zl, band_lab = FALSE)
  }
})

# Supplementary Fig. 7: final age model of well 12/13-1 ####
make_figure("FigS07_age_model", 105, function() {
  layout(matrix(1:2, 2), heights = c(0.3, 1))
  par(oma = c(0, 0, 0, 0.6))
  par(mar = c(0.3, 5.2, 1.4, 0.4))
  strat_panel(b_d, xl_d)
  par(mar = c(3, 5.2, 0.3, 0.4))
  plot(am[, 1], am[, 4], type = "n", xlim = xl_d, ylim = c(0, max(am[, 4]) * 1.04), xaxs = "i", yaxs = "i",
      xlab = "", ylab = "")
  title(xlab = "Depth (m)", line = 1.8)
  title(ylab = "Time (kyr; floating, 0 = top of the record)", line = 2.6)
  bounds_v(b_d, col = "grey55")
  lines(am[, 1], am[, 4], lwd = 2, col = "black")
  bb <- unname(b_d[c("top", "flag", "sst", "Orcadia", "AFB", "base")])
  bb[1] <- max(bb[1], min(am[, 1]))
  bb[6] <- min(bb[6], max(am[, 1]))
  tb <- approx(am[, 1], am[, 4], bb, rule = 2)$y
  dur <- diff(tb)
  mid <- (bb[-1] + bb[-6]) / 2
  tmid <- approx(am[, 1], am[, 4], mid, rule = 2)$y
  # durations above the curve, the lowest unit below it
  for (i in seq_along(dur)) {
    up <- i < length(dur)
    text(mid[i], tmid[i] + if (up) { 0.06 * max(am[, 4]) } else { -0.06 * max(am[, 4]) },
        sprintf("%d kyr", round(dur[i])), adj = if (up) { c(0.5, 0) } else { c(0.5, 1) })
  }
})

# Power decomposition of the depth CWT into astronomical bands, other cycles and red noise ####
# WaverideR::extract_power sums the wavelet power in a band that follows the tracked 405-kyr period curve.
# Only the astronomical period range (15-500 kyr along the tracked 405-kyr period) enters the total, so that
# sub-precession and >500-kyr power do not count as other cycles. Morlet omega_0 = 6 as in the age model;
# omega_0 = 8, 10 and 12, a fixed 1-100 m period range and the time-domain CWT change the shares by less than
# 2-3 percentage points.
# Red noise: the expected power of each period is the mean time-averaged power of 50 red-noise simulations
# (WaverideR::model_red_noise_wt); power up to that level counts as noise, the excess as signal.
astro_bands <- list(e405 = c(405, 330, 500), e100 = c(115, 80, 150), obl = c(34, 26, 45), prec = c(19.5, 15, 24))
astro_span <- c(405, 15, 500)
band_sum <- function(ws, trk, v) {
  extract_power(tracked_period_curve = trk, scalogram = ws, period_up = v[3] / v[1], period_down = v[2] / v[1],
      tracked_cycle_period = 405, extract_cycle_power = v[1])$sum_pwr
}
power_decomposition <- function(wt, rn, trk) {
  N <- numeric(nrow(rn))
  for (i in seq_len(nrow(rn))) {
    N[i] <- mean(rn[i, ])
  }
  S <- pmax(wt$Power - N, 0)
  ws <- wt
  ws$Power <- S
  wn <- wt
  wn$Power <- wt$Power - S
  sums <- data.frame(depth = wt$x)
  for (b in names(astro_bands)) {
    sums[[b]] <- band_sum(ws, trk, astro_bands[[b]])
  }
  sums$noise <- band_sum(wn, trk, astro_span)
  sums$tot <- band_sum(wt, trk, astro_span)
  sums$other <- sums$tot - sums$e405 - sums$e100 - sums$obl - sums$prec - sums$noise
  sums
}
pd_cache <- file.path(res_dir, "wavelet_rednoise_sqrtU.rds")
if (file.exists(pd_cache)) {
  pd_rn <- readRDS(pd_cache)
} else {
  set.seed(405)
  pd_rn <- model_red_noise_wt(wavelet = URAN_wt, n_simulations = 50, run_multicore = FALSE, verbose = FALSE)
  saveRDS(pd_rn, pd_cache)
}
pd <- power_decomposition(URAN_wt, pd_rn, cbind(am[, 1], am[, 2]))
pd$time <- approx(am[, 1], am[, 4], pd$depth, rule = 2)$y
pd_cls <- c("e405", "e100", "obl", "prec", "other", "noise")
pd_lab <- c("405-kyr eccentricity", "~100-kyr eccentricity", "obliquity", "precession", "other cycles",
    "red noise")
pd_col <- c(cc[["e405"]], cc[["e100"]], cc[["obl"]], cc[["prec"]], "grey62", "grey88")
pd_iv <- list("Eday Marl" = c(tops_d[["Eday_marl"]], tops_d[["Eday_flag"]]),
    "Eday Flag." = c(tops_d[["Eday_flag"]], tops_d[["Eday_sst"]]),
    "Eday Sst." = c(tops_d[["Eday_sst"]], tops_d[["Orcadia"]]),
    "upper Orc." = c(tops_d[["Orcadia"]], z_kac),
    "lower Orc." = c(z_kac, max(pd$depth) + 1),
    "whole record" = c(min(pd$depth), max(pd$depth) + 1))
pd_tab <- matrix(NA_real_, length(pd_iv), length(pd_cls), dimnames = list(names(pd_iv), pd_cls))
for (i in seq_along(pd_iv)) {
  sel <- pd$depth >= pd_iv[[i]][1] & pd$depth < pd_iv[[i]][2]
  for (j in seq_along(pd_cls)) {
    pd_tab[i, j] <- sum(pd[sel, pd_cls[j]]) / sum(pd$tot[sel])
  }
}
print(round(100 * pd_tab, 2))
dir.create(file.path(res_dir, "si_tables"), showWarnings = FALSE, recursive = TRUE)
write.csv(round(100 * pd_tab, 1), file.path(res_dir, "si_tables", "fig09G_wavelet_shares.csv"))
pd_sm <- matrix(NA_real_, nrow(pd), length(pd_cls))
k_5m <- 2L * round(5 / median(diff(pd$depth)) / 2) + 1L
for (j in seq_along(pd_cls)) {
  pd_sm[, j] <- runm(pd[[pd_cls[j]]], k_5m) / runm(pd$tot, k_5m)
}
pd_ok <- stats::complete.cases(pd_sm)
pd_ts <- pd[pd_ok, c("depth", "time")]
pd_cum <- matrix(0, sum(pd_ok), length(pd_cls) + 1)
for (j in seq_along(pd_cls)) {
  pd_cum[, j + 1] <- pd_cum[, j] + pd_sm[pd_ok, j]
}

# Supplementary Fig. 17: tuned MTM spectrum and Devonian-window axial precession period P_k ####
make_figure("FigS17_precession_k", 140, function() {
  fr <- c("k+s3" = -18.85, "k+s6" = -26.348, "k+g5" = 4.257452, "k+g2" = 7.452, "k+g4" = 17.916)
  term_period <- function(k, t) {
    1296 / (1296 / k + fr[[t]])
  }
  col_t <- c("k+s3" = "#7570b3", "k+s6" = "#3f3a8c", "k+g5" = "#1b9e77", "k+g2" = "#d95f02", "k+g4" = "#e7298a")
  layout(matrix(1:3, 3), heights = c(0.26, 1.05, 0.78))
  par(oma = c(0, 0, 0, 0))
  # Row 1: dedicated outside legend strip completely above Panel A
  par(mar = c(0, 3.8, 0.2, 1))
  plot.new()
  legend("center", c("spectrum", "AR(1) 90% / 99%", "AstroGeo22, 386 Ma (\u00b14%)", "Zeeden et al. (2023)",
      "peak of best assignment", "peak of other assignments"),
      lty = c(1, 2, 2, 3, NA, NA), col = c("black", "red3", "grey30", "red3", "black", "grey30"),
      pch = c(NA, NA, NA, NA, 25, 25), pt.bg = c(NA, NA, NA, NA, "grey30", "white"),
      ncol = 3, bty = "n", cex = 0.94, seg.len = 2.0)
  # A: multitaper spectrum of the tuned record with the peaks of the best assignment
  sp <- em$spec
  m <- sp$spectra[[1]]
  f <- m[, 1] > 1 / 40 & m[, 1] < 1 / 12
  rel <- function(v) {
    log10(v[f] / m$AR1_fit[f])
  }
  P <- 1 / m[f, 1]
  yr <- range(c(rel(m$Power), 0))
  yr[2] <- yr[2] + 0.16 * diff(yr)
  par(mar = c(3, 3.8, 2.0, 1))
  plot(P, rel(m$Power), type = "n", xlim = c(12, 40), ylim = yr, xaxs = "i", xlab = "", ylab = "")
  title(xlab = "Period (kyr)", line = 1.8)
  title(ylab = expression(log[10] ~ "(power / AR(1) fit)"), line = 2.4)
  for (t in names(fr)) {
    pp <- term_period(k_ag, t)
    rect(pp * (1 - sp$tol), yr[1] - 1, pp * (1 + sp$tol), yr[2] + 1,
        col = adjustcolor(col_t[[t]], 0.2), border = NA)
    segments(pp, yr[1] - 1, pp, yr[2] + 1, col = col_t[[t]], lty = 2, lwd = 0.8)
    segments(term_period(20.70, t), yr[1] - 1, term_period(20.70, t), yr[2] + 1,
        col = "red3", lty = 3, lwd = 0.9)
    mtext(t, side = 3, line = 0.15, at = pp, col = col_t[[t]], font = 2,
        adj = if (t == "k+g2") { 1 } else if (t == "k+g5") { 0 } else { 0.5 })
  }
  lines(P, rel(m$AR1_90_power), col = "red3", lty = 2, lwd = 0.8)
  lines(P, rel(m$AR1_99_power), col = "red3", lty = 3, lwd = 0.8)
  lines(P, rel(m$Power), lwd = 1)
  on_curve <- function(x) {
    approx(1 / m[, 1], log10(m$Power / m$AR1_fit), x)$y
  }
  dy <- 0.046 * diff(yr)
  oth <- NULL
  for (j in seq_along(em$solution_tables)[-1]) {
    a <- em$solution_tables[[j]]
    oth <- rbind(oth, a[!is.na(a$peak), c("term", "peak")])
  }
  oth <- oth[!duplicated(round(oth$peak, 3)) & !(round(oth$peak, 3) %in% round(kt$peak, 3)), ]
  points(oth$peak, on_curve(oth$peak) + dy, pch = 25, bg = "white", col = col_t[oth$term], cex = 0.95, lwd = 1.1)
  points(kt$peak, on_curve(kt$peak) + dy, pch = 25, bg = col_t[kt$term], col = "black", cex = 1.3)
  text(kt$peak, on_curve(kt$peak) + 2.15 * dy, sprintf("%.1f", kt$peak), font = 2, cex = 0.94)
  plab("A")
  # B: k within the 19.5-23.5 kyr Devonian window
  b <- emk["both", ]
  pool <- em_mp$k_ranges[em_mp$k_ranges$what == "obliquity + precession", ]
  R <- data.frame(lab = c(sprintf("obliquity (%d)", emk["obl", "options"]),
      sprintf("precession (%d)", emk["prec", "options"]),
      sprintf("obliquity + precession (%d)", emk["both", "options"]),
      "best single assignment",
      "pooled with GR and U/Th"),
      k = c(emk["obl", "k"], emk["prec", "k"], b$k, em$k[["k"]], pool$k),
      sd = c(emk["obl", "sd"], emk["prec", "sd"], b$sd, em$k[["sd"]], pool$sd),
      col = c("grey25", "#56b4e9", "#0072b2", "#e69f00", "#888888"), stringsAsFactors = FALSE)
  ny <- nrow(R)
  yy <- rev(seq_len(ny))
  xr <- range(c(k_ag_rng, 20.70, R$k - 2 * R$sd, R$k + 2 * R$sd)) + c(-0.15, 0.15)
  par(mar = c(3, 12, 1.8, 1))
  plot(NA, xlim = xr, ylim = c(0.4, ny + 0.6), yaxt = "n", xlab = "", ylab = "", yaxs = "i")
  title(xlab = expression("Axial precession period P"[k] * " (kyr)"), line = 1.8)
  rect(k_ag_rng[1], -9, k_ag_rng[2], 99, col = "grey88", border = NA)
  abline(v = k_ag, lty = 2, col = "grey25")
  abline(v = 20.70, lty = 3, col = "red3", lwd = 1.1)
  segments(R$k - 2 * R$sd, yy, R$k + 2 * R$sd, yy, lwd = 1, col = R$col)
  segments(R$k - R$sd, yy, R$k + R$sd, yy, lwd = 4, col = R$col, lend = 1)
  points(R$k, yy, pch = 21, bg = "white", col = R$col, cex = 1.1, lwd = 1.3)
  axis(2, at = yy, labels = R$lab, las = 1, tick = FALSE, cex.axis = 0.92)
  box()
  plab("B", "19.5-23.5 kyr window")
})

# Fig. 7: 405-kyr phase synthesis linking multi-log water balance, electrofacies & U-free INPEFA tracts ####
make_figure("Fig07_phase_synthesis", 224, function() {
  fcols <- fac_col
  fnm_s <- fac_lab_compact
  stc   <- c(FSST = "#e8a33d", LST = "#f3d77a", TST = "#7fb07f", HST = "#5b8fc7")
  sfc   <- c(SB = "#d23c3c", T = "#2a78d6", MFS = "#1f8a4c")
  ord_bar <- c(6, 5, 4, 3, 2, 1)

  layout(matrix(1:9, ncol = 1), heights = c(0.54, 1.31, 0.24, 1.31, 0.26, 0.66, 1.24, 1.04, 1.16))
  par(oma = c(0, 0, 0, 0))

  # Row 1: 3-row stratigraphic header strip (no premature Stages 1-3 before Discussion Section 5.3)
  par(mar = c(0.15, 4.8, 1.28, 0.8))
  strat_panel(b_t, xl_t)

  # Row 2: Panel A - 5.4-Myr 405-kyr overlay (sqrt(U) vs U-free multi-log composite & U-free Delta-log-R; strict gauge-hole QC)
  par(mar = c(0.28, 4.8, 1.45, 0.8))
  plot(NA, xlim = xl_t, ylim = c(-3.1, 3.1), xaxs = "i", xaxt = "n", xlab = "", ylab = "405-kyr z-score")
  rect(c(-50, max(xl_t) - 250), -5, c(250, max(xl_t) + 50), 5, col = adjustcolor("grey86", 0.55), border = NA)
  abline(h = 0, col = "grey75", lty = 3, lwd = 0.7)
  bounds_v(b_t, col = "grey55")
  lines(FI_main$dlr405[, 1], zsc(FI_main$dlr405[, 2]), col = "#d95f02", lwd = 1.5, lty = 2)
  lines(FI_main$wb405[, 1],  zsc(FI_main$wb405[, 2]),  col = "#2166ac", lwd = 1.75)
  lines(FI_main$u405[, 1],   zsc(FI_main$u405[, 2]),   col = "#b2182b", lwd = 1.95)
  box()
  plab("A", "405-kyr water-balance proxies (excluding washouts)")

  # Row 3: Outside legend for Panel A (full width, xpd = NA so never clipped!)
  par(mar = c(0, 0.2, 0, 0.2)); plot.new()
  legend("center",
      c(expression("405-kyr " * sqrt(U) * " (anoxia)"),
        "405-kyr U-free composite",
        expression("405-kyr " * Delta * "log R (U-free)"),
        "edge zone (250 kyr)"),
      col = c("#b2182b", "#2166ac", "#d95f02", adjustcolor("grey86", 0.85)),
      lwd = c(1.95, 1.75, 1.5, 7), lty = c(1, 1, 2, 1), horiz = TRUE, bty = "n", cex = 0.80, seg.len = 1.4, xpd = NA)

  # Row 4: Panel B - 5.4-Myr 4th-order U-free multi-log composite INPEFA, ~100-kyr envelope & drying limbs
  par(mar = c(2.65, 4.8, 1.15, 0.8))
  plot(NA, xlim = xl_t, ylim = c(-3.3, 3.0), xaxs = "i", xlab = "", ylab = "z-score")
  mtext("Time (kyr; floating, 0 = top of the record)", side = 1, line = 1.65)
  Z4 <- FI_main$Z4; t2_bt <- FI_main$t2_bt
  for (k in seq_len(nrow(Z4) - 1)) {
    if (Z4$type[k] == "max") {
      tb <- t2_bt[Z4$i[k]]; tt <- t2_bt[Z4$i[k + 1]]
      rect(min(tb, tt), -5, max(tb, tt), 5, col = adjustcolor("#f3d77a", 0.48), border = NA)
    }
  }
  rect(c(-50, max(xl_t) - 250), -5, c(250, max(xl_t) + 50), 5, col = adjustcolor("grey86", 0.55), border = NA)
  abline(h = 0, col = "grey75", lty = 3, lwd = 0.7)
  sf4 <- FI_main$sf4
  abline(v = sf4$t[sf4$s == "SB"], col = sfc["SB"], lwd = 1.0)
  bounds_v(b_t, col = "grey55")
  lines(FI_main$u100_e405[, 1], zsc(FI_main$u100_e405[, 2]), col = "#2166ac", lwd = 1.50)
  lines(FI_main$u405[, 1],      zsc(FI_main$u405[, 2]),      col = "#b2182b", lwd = 1.40, lty = 2)
  lines(t2_bt,                  zsc(FI_main$I4_ild),         col = "grey10",  lwd = 2.0)
  box()
  plab("B", "4th-order INPEFA (U-free multi-log composite) & 405-kyr sequences")

  # Row 5: Outside legend for Panel B (short crisp labels + xpd = NA so never clipped!)
  par(mar = c(0, 0.2, 0.05, 0.2)); plot.new()
  legend("center",
      c("INPEFA (U-free comp.)", "405-kyr env. (~100-kyr)", expression("405-kyr " * sqrt(U)),
        "drying (SB to T)", "SB (drying onset)"),
      col = c("grey10", "#2166ac", "#b2182b", adjustcolor("#f3d77a", 0.85), sfc["SB"]),
      lwd = c(2.0, 1.50, 1.40, 7, 1.2), lty = c(1, 1, 2, 1, 1), horiz = TRUE, bty = "n", cex = 0.74, seg.len = 1.15, xpd = NA)

  # Rows 6-9: Panel C - 4 vertically locked tracks on one 405-kyr eccentricity phase axis (0 -> 360 deg forward in time)
  ph <- 0:360
  infl_box <- function() rect(c(60, 240), -9, c(120, 300), 9, col = adjustcolor("grey88", 0.72), border = NA)
  rmar <- 13.0

  # C1: Idealised 405-kyr eccentricity cosine & circular-mean INPEFA sequence surfaces
  par(mar = c(0.22, 4.8, 2.25, rmar))
  plot(ph, cos(ph * pi / 180), type = "n", xlim = c(0, 360), ylim = c(-1.25, 1.25),
      xaxs = "i", xaxt = "n", yaxt = "n", xlab = "", ylab = "Ecc.")
  infl_box()
  lines(ph, cos(ph * pi / 180), lwd = 1.9, col = "#d6604d")
  # Space MFS/SB labels subtly if close (SB ~ 36 deg, MFS ~ 27 deg)
  s_adj <- c(SB = 0.0, T = 0.5, MFS = 1.0)
  for (s in c("SB", "T", "MFS")) {
    m <- FI_main$sf_ph_u4[s, "mean"]
    abline(v = m, col = sfc[s], lwd = 1.7, lty = c(SB = 1, T = 2, MFS = 3)[s])
    mtext(s, side = 3, line = 0.14, at = m, adj = s_adj[s], col = sfc[s], cex = 0.80, font = 2)
  }
  box()
  mtext("C", side = 3, adj = 0, line = 1.15, font = 2, cex = 1.15, at = grconvertX(par("fig")[1] + 0.004, "ndc", "user"))
  mtext("Mean 405-kyr cycle (logs, electrofacies & U-free tracts)", side = 3, adj = 0, line = 1.20,
      at = grconvertX(par("fig")[1] + 0.028, "ndc", "user"))
  u <- par("usr")
  legend(u[2] + 0.025 * diff(u[1:2]), mean(u[3:4]), yjust = 0.5,
      c("SB (drying onset)", "T (transg. turn)", "MFS (highstand)"),
      col = sfc[c("SB", "T", "MFS")], lwd = 1.7, lty = c(1, 2, 3), bty = "n", cex = 0.73, xpd = NA, seg.len = 1.35)

  # C2: Clean ribbon-free, dot-free circular-mean multi-log water-balance curves
  par(mar = c(0.22, 4.8, 0.18, rmar))
  vm <- FI_main$vm405
  plot(NA, xlim = c(0, 360), ylim = c(-0.78, 1.12), xaxs = "i", xaxt = "n", xlab = "", ylab = "Logs (z)")
  infl_box()
  abline(h = 0, col = "grey65", lty = 3, lwd = 0.7)
  abline(v = 180, col = "grey60", lty = 2, lwd = 0.7)
  lines(vm$grid, vm$ThK$mean,   col = "#7570b3", lwd = 1.5, lty = 1)
  lines(vm$grid, vm$nRHOB$mean, col = "#2166ac", lwd = 1.75, lty = 1)
  lines(vm$grid, vm$dlr$mean,   col = "#d95f02", lwd = 1.75, lty = 2)
  lines(vm$grid, vm$U$mean,     col = "#b2182b", lwd = 2.1, lty = 1)
  text(8,   1.00, "wet / anoxic / expanded", adj = c(0, 0.5), cex = 0.78, col = "grey25", font = 3)
  text(180, -0.66, "arid / dense / contracted", adj = c(0.5, 0.5), cex = 0.78, col = "grey25", font = 3)
  box()
  u <- par("usr")
  legend(u[2] + 0.025 * diff(u[1:2]), mean(u[3:4]), yjust = 0.5,
      c(expression(sqrt(U) * " (anoxia)"), expression(Delta * "log R (U-free)"),
        "\u2212RHOB (U-free)", "ln(Th/K)"),
      col = c("#b2182b", "#d95f02", "#2166ac", "#7570b3"),
      lwd = c(2.1, 1.75, 1.75, 1.5), lty = c(1, 2, 1, 1),
      bty = "n", cex = 0.76, xpd = NA, seg.len = 1.45, y.intersp = 1.12)

  # C3: Electrofacies (F1-F5) stacked proportion bars in 30-deg phase bins
  bins30 <- seq(0, 360, 30)
  par(mar = c(0.32, 4.8, 0.18, rmar))
  plot(NA, xlim = c(0, 360), ylim = c(0, 1), xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n", xlab = "", ylab = "Facies")
  axis(2, at = c(0, 0.5, 1), labels = c("0", "0.5", "1"))
  M_fac <- FI_main$fs_u[, ord_bar] / 100
  cumf <- t(apply(M_fac, 1, cumsum))
  lof <- cbind(0, cumf[, -6])
  for (k in 1:6) {
    rect(bins30[-13], lof[, k], bins30[-1], cumf[, k], col = fcols[ord_bar[k]], border = "white", lwd = 0.35)
  }
  box()
  u <- par("usr")
  legend(u[2] + 0.025 * diff(u[1:2]), u[4] + 0.06,
      rev(fnm_s),
      fill = rev(fcols), border = "grey40", bty = "n", cex = 0.69, xpd = NA, y.intersp = 0.85)

  # C4: 4th-order uranium-free ln ILD systems tracts stacked proportion bars in 30-deg phase bins
  par(mar = c(3.2, 4.8, 0.28, rmar))
  plot(NA, xlim = c(0, 360), ylim = c(0, 1), xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n", xlab = "", ylab = "Tracts")
  axis(2, at = c(0, 0.5, 1), labels = c("0", "0.5", "1"))
  axis(1, at = seq(0, 360, 90), labels = c("0\u00b0 (max)", "90\u00b0 (fall)", "180\u00b0 (min)", "270\u00b0 (rise)", "360\u00b0 (max)"))
  mtext("405-kyr eccentricity phase (0\u00b0 = anoxia/eccentricity max; forward in time)", side = 1, line = 1.95)
  M_tr <- FI_main$tr_u / 100
  cumt <- t(apply(M_tr, 1, cumsum))
  lot <- cbind(0, cumt[, -4])
  for (k in 1:4) {
    rect(bins30[-13], lot[, k], bins30[-1], cumt[, k], col = stc[k], border = "white", lwd = 0.35)
  }
  box()
  u <- par("usr")
  legend(u[2] + 0.025 * diff(u[1:2]), u[4] + 0.04,
      c("HST (wet)", "TST (transg.)", "LST (arid)", "FSST (drying)"),
      fill = rev(stc), border = "grey40", bty = "n", cex = 0.69, xpd = NA, y.intersp = 0.90)
})

# Fig. 9 (file Fig09_events): The two event intervals on the same time scale (>3191 m harmonised + electrofacies Panel H) ####
make_figure("Fig09_events", 234, function() {
  ivs <- list(c(0, b_t[["Orcadia"]]), c(t_kac, max(URAN_time[, 1])))
  wd <- c(diff(ivs[[1]]), diff(ivs[[2]]))
  rows <- c(0.50, 0.76, 0.76, 0.86, 0.82, 0.82, 0.92, 0.98)
  layout(matrix(seq_len(2 * length(rows)), ncol = 2), widths = wd / sum(wd), heights = rows)
  par(oma = c(2.7, 4.6, 3.1, 13.2))
  # Panel H: 40-kyr Gaussian moving electrofacies shares (sd 40 / sqrt(12) kyr, as in SI Fig. 15 C) & sample column
  D_ev <- FI_main$D[order(FI_main$D$t), ]
  dt_ev <- pmin(c(diff(D_ev$t) / 2, 0.8), 4)
  fcols_ev <- fac_col
  ord_ev <- c(6, 5, 4, 3, 2, 1)
  fnm_ev <- rev(fac_lab_compact)
  tw_ev <- FI_main$tw_grid
  F_ev <- FI_main$F_time
  F_ev_cum <- matrix(0, nrow(F_ev), 7)
  for (j in 1:6) {
    F_ev_cum[, j + 1] <- F_ev_cum[, j] + F_ev[, ord_ev[j]]
  }
  u_rng <- c(0, 10.6)
  map_f <- function(v, flim) u_rng[1] + (v - flim[1]) / diff(flim) * diff(u_rng)
  right_f_axis <- function(flim, tks, col_ax = "grey20") {
    axis(4, at = map_f(tks, flim), labels = tks, col = col_ax, col.ticks = col_ax, col.axis = col_ax, lwd = 0.85)
    mtext(expression("Amp. (" * sqrt(ppm) * ")"), side = 4, line = 2.0, col = col_ax, las = 0, cex = 0.86)
  }
  side_leg8 <- function(labs, cols, lwds = NULL, fills = NULL, ltys = 1, dx_in = 0.56) {
    u <- par("usr")
    x_in <- grconvertX(u[2], "user", "inches")
    x_leg <- grconvertX(x_in + dx_in, "inches", "user")
    if (!is.null(fills)) {
      legend(x_leg, mean(u[3:4]), yjust = 0.5, legend = labs, fill = fills, border = "grey40",
          bty = "n", xpd = NA, cex = 0.86, y.intersp = 1.18)
    } else {
      legend(x_leg, mean(u[3:4]), yjust = 0.5, legend = labs, col = cols, lwd = lwds, lty = ltys,
          bty = "n", xpd = NA, seg.len = 1.35, x.intersp = 0.45, y.intersp = 1.2, cex = 0.86)
    }
  }
  panel_hdr <- function(L, title) {
    mtext(L, side = 3, adj = 0, line = 0.18, font = 2, cex = 1.1)
    if (!is.null(title)) {
      u <- par("usr")
      x_off <- u[1] + strwidth(paste0(L, "  "), font = 2, cex = 1.1)
      mtext(title, side = 3, adj = 0, line = 0.18, at = x_off, font = 2, cex = 0.96)
    }
  }
  ttl1 <- c("Eday Group", "Stage 1: basal/anoxic Orcadia")
  ttl2 <- c("(Taghanic Crisis interval)", "(>3191 m; AFB / Ka\u010d\u00e1k horizon)")
  yl_d <- c(-2.1, 2.3)
  yl_e <- c(-1.05, 1.15)
  yl_f <- c(-1.35, 1.45)
  for (ci in 1:2) {
    lim <- ivs[[ci]]
    first <- ci == 1
    pnl <- function(yl, lab, L, title, xaxt = "n", yat = NULL) {
      par(mar = c(0.3, if (first) { 0 } else { 0.75 }, 1.15, if (first) { 0.75 } else { 0 }))
      plot(NA, xlim = lim, ylim = yl, xaxs = "i", xaxt = xaxt,
          yaxt = if (first && is.null(yat)) { "s" } else { "n" }, xlab = "", ylab = "")
      if (first && !is.null(yat)) {
        axis(2, at = yat)
      }
      abline(v = b_t[c("flag", "sst", "Orcadia")], lty = 3, col = "grey40", lwd = 0.8)
      if (!first) {
        abline(v = b_t[["AFB"]], col = afb_col, lwd = 1.2)
      }
      if (first) {
        mtext(lab, side = 2, line = 2.5, las = 0)
        panel_hdr(L, title)
      }
      box()
    }
    par(mar = c(0.3, if (first) { 0 } else { 0.75 }, 0.35, if (first) { 0.75 } else { 0 }))
    strat_panel(b_t, lim, labels = first)
    u <- par("usr")
    ctext(mean(lim), u[4] + 0.56 * diff(u[3:4]), ttl1[ci], font = 2, cex = 0.98)
    text(mean(lim),  u[4] + 0.22 * diff(u[3:4]), ttl2[ci], font = 2, cex = 0.92, xpd = NA)
    if (first) {
      mtext("A", side = 3, adj = 0, line = 0.18, font = 2, cex = 1.1)
    }
    uu <- in_lim(FU$x, lim)
    ttl_u <- expression(bold("Uranium (") * bold(sqrt(U)) * bold(")"))
    pnl(u_rng, expression(sqrt(U) ~ "(" * sqrt(ppm) * ")"), "B", ttl_u, yat = c(0, 2, 4, 6, 8, 10))
    lines(uu[, 1], uu[, 2], col = "black", lwd = 0.65)
    tk <- in_lim(FTK$x, lim)
    pnl(c(1.2, 7.6), "Th/K", "C", "Detrital ratio (Th/K)", yat = c(2, 4, 6))
    lines(tk[, 1], tk[, 2], col = "#2166ac", lwd = 0.65)
    # D: Precession (left axis: raw sqrt(U); right axis: filtered amplitude in sqrt(ppm))
    pnl(u_rng, expression(sqrt(U) ~ "(" * sqrt(ppm) * ")"), "D", "Precession", yat = c(0, 5, 10))
    if (!first) {
      ndc_f_top <- par("fig")[4]
    }
    lines(uu[, 1], uu[, 2], col = "grey55", lwd = 0.55)
    f <- in_lim(FU$prec, lim)
    h <- in_lim(FU$prec_h, lim)
    lines(f[, 1], map_f(f[, 2], yl_d), col = cc[["prec"]], lwd = 0.55)
    lines(h[, 1], map_f(h[, 2], yl_d), col = "black", lwd = 0.85)
    if (!first) {
      right_f_axis(yl_d, c(-2, -1, 0, 1, 2), col_ax = cc[["prec"]])
      side_leg8(c(expression(sqrt(U) ~ "(left)"), "precession", "envelope"),
          c("grey55", cc[["prec"]], "black"), lwds = c(0.85, 1.0, 1.0))
    }
    # E: Obliquity (left axis: raw sqrt(U); right axis: filtered amplitude in sqrt(ppm))
    pnl(u_rng, expression(sqrt(U) ~ "(" * sqrt(ppm) * ")"), "E", "Obliquity", yat = c(0, 5, 10))
    lines(uu[, 1], uu[, 2], col = "grey55", lwd = 0.55)
    f <- in_lim(FU$obl, lim)
    h <- in_lim(FU$obl_h, lim)
    lines(f[, 1], map_f(f[, 2], yl_e), col = cc[["obl"]], lwd = 0.7)
    lines(h[, 1], map_f(h[, 2], yl_e), col = "black", lwd = 0.9)
    if (!first) {
      right_f_axis(yl_e, c(-1, 0, 1), col_ax = cc[["obl"]])
      side_leg8(c(expression(sqrt(U) ~ "(left)"), "obliquity", "envelope"),
          c("grey55", cc[["obl"]], "black"), lwds = c(0.85, 1.0, 1.0))
    }
    # F: Eccentricity (left axis: raw sqrt(U); right axis: filtered amplitude in sqrt(ppm))
    pnl(u_rng, expression(sqrt(U) ~ "(" * sqrt(ppm) * ")"), "F", "Eccentricity", yat = c(0, 5, 10))
    if (!first) {
      ndc_f_bot <- par("fig")[3]
    }
    lines(uu[, 1], uu[, 2], col = "grey55", lwd = 0.55)
    f <- in_lim(FU$f100, lim)
    h <- in_lim(FU$f100_h, lim)
    f4 <- in_lim(FU$f405, lim)
    lines(f[, 1], map_f(f[, 2], yl_f), col = cc[["e100"]], lwd = 0.8)
    lines(h[, 1], map_f(h[, 2], yl_f), col = "black", lwd = 0.85)
    lines(f4[, 1], map_f(f4[, 2], yl_f), col = cc[["e405"]], lwd = 1.8)
    if (!first) {
      right_f_axis(yl_f, c(-1, 0, 1), col_ax = "grey20")
      side_leg8(c(expression(sqrt(U) ~ "(left)"), "~100-kyr ecc.", "envelope", "405-kyr ecc."),
          c("grey55", cc[["e100"]], "black", cc[["e405"]]), lwds = c(0.85, 1.0, 1.0, 1.8))
    }
    # G: Share of wavelet power (legend outside right, clear of AFB red line)
    pnl(c(0, 100), "Wavelet share (%)", "G", "Share of wavelet power", xaxt = "n", yat = c(0, 50, 100))
    sel <- pd_ts$time >= lim[1] & pd_ts$time <= lim[2]
    tt <- pd_ts$time[sel]
    for (j in seq_along(pd_cls)) {
      polygon(c(tt, rev(tt)), 100 * c(pd_cum[sel, j], rev(pd_cum[sel, j + 1])), col = pd_col[j], border = NA)
    }
    abline(v = b_t[c("flag", "sst", "Orcadia")], lty = 3, col = "grey20", lwd = 0.8)
    if (!first) {
      abline(v = b_t[["AFB"]], col = afb_col, lwd = 1.2)
      pd_lab_short <- c("405-kyr ecc.", "~100-kyr ecc.", "obliquity", "precession", "other cycles", "red noise")
      side_leg8(pd_lab_short, cols = NULL, fills = pd_col, dx_in = 0.12)
    }
    box()
    # H: Electrofacies in time (40-kyr Gaussian moving share above the sample-by-sample column)
    pnl(c(-24, 100), "Facies (%)", "H", "Electrofacies", xaxt = "n", yat = c(0, 50, 100))
    if (first) {
      axis(1, at = c(0, 500, 1000, 1500))
    } else {
      axis(1, at = 3000, labels = FALSE)
      axis(1, at = c(3500, 4000, 4500, 5000))
    }
    sel_f <- tw_ev >= lim[1] & tw_ev <= lim[2] & complete.cases(F_ev_cum)
    tf <- tw_ev[sel_f]
    for (j in 1:6) {
      polygon(c(tf, rev(tf)), c(F_ev_cum[sel_f, j], rev(F_ev_cum[sel_f, j + 1])),
          col = fcols_ev[ord_ev[j]], border = NA)
    }
    ok_ev <- D_ev$t >= lim[1] & D_ev$t <= lim[2] & !is.na(D_ev$fac_all)
    rect(D_ev$t[ok_ev] - dt_ev[ok_ev], -22, D_ev$t[ok_ev] + dt_ev[ok_ev], -3,
        col = fcols_ev[D_ev$fac_all[ok_ev]], border = NA)
    abline(h = -1.5, col = "white", lwd = 1.8); abline(h = -1.5, col = "grey35", lwd = 0.7)
    abline(v = b_t[c("flag", "sst", "Orcadia")], lty = 3, col = "white", lwd = 0.9)
    if (!first) {
      abline(v = b_t[["AFB"]], col = afb_col, lwd = 1.2)
      side_leg8(fnm_ev, cols = NULL, fills = fcols_ev[ord_ev], dx_in = 0.12)
    }
    box()
  }
  mtext("Time (kyr; floating, 0 = top of the record)", side = 1, line = 1.8, outer = TRUE)
})

# Supplementary Fig. 18: illustrative Earth-Moon comparison ####
make_figure("FigS18_earthmoon_illustrative", 92, function() {
  layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.22))
  par(oma = c(0, 0, 0, 0))
  ages <- seq(0, 560, by = 2)
  A <- WaverideR::astrogeo22(ages)
  c22 <- pc$set == "cyclo22"
  tid <- grepl("rhythmite|tidal", pc$set) | grepl("tidal", pc$observable)
  pcl <- ifelse(c22, "#2a78d6", ifelse(tid, "#e69f00", "#b2182b"))
  pph <- ifelse(c22, 16, ifelse(tid, 15, 17))
  b <- emk["both", ]
  cur <- function(y, ylo, yhi, py, psd, conv, ylab, L) {
    v <- c(conv(b$k), conv(b$k - b$sd), conv(b$k + b$sd), conv(b$k - 2 * b$sd), conv(b$k + 2 * b$sd))
    par(mar = c(3, 3.6, 1.8, 0.8))
    yl <- range(c(ylo, yhi, v), na.rm = TRUE)
    plot(NA, xlim = c(0, 580), ylim = yl, xaxs = "i", xlab = "", ylab = "")
    title(xlab = "Age (Ma)", line = 1.8)
    title(ylab = ylab, line = 2.4)
    polygon(c(ages, rev(ages)), c(ylo, rev(yhi)), col = adjustcolor("grey40", 0.25), border = NA)
    lines(ages, y, lwd = 2, col = "grey20")
    ok <- is.finite(py)
    arrows(pc$age_ma[ok], (py - psd)[ok], pc$age_ma[ok], (py + psd)[ok], angle = 90, code = 3, length = 0.012,
        col = pcl[ok], lwd = 0.8)
    points(pc$age_ma[ok], py[ok], pch = pph[ok], col = pcl[ok], cex = 0.75)
    segments(386, v[4], 386, v[5], col = "#0072b2", lwd = 1.2)
    segments(386, v[2], 386, v[3], col = "#0072b2", lwd = 4, lend = 1)
    points(386, v[1], pch = 23, bg = "#0072b2", col = "black", cex = 1.5)
    plab(L)
  }
  kk <- 1296 / pc$k_arcsec
  ksd <- kk * pc$k_sd / pc$k_arcsec
  cur(A$a_RE, A$a_min_RE, A$a_max_RE, pc$a_RE, pc$a_sd, function(k) em_state(k)$a_RE,
      expression("Earth\u2013Moon distance (R"[E] * ")"), "A")
  cur(A$lod_h, A$lod_min_h, A$lod_max_h, pc$lod_h, pc$lod_sd, function(k) em_state(k)$lod_solar_h,
      "Length of solar day (h)", "B")
  cur(1296 / A$p_arcsec, 1296 / A$p_max_arcsec, 1296 / A$p_min_arcsec, kk, ksd, identity,
      expression("Axial precession period P"[k] * " (kyr)"), "C")
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", c("AstroGeo22 (Farhat et al. 2022) and range", "12/13-1 in 19.5\u201323.5 kyr window (illustrative)",
      "cyclostratigraphy used by AstroGeo22", "tidal rhythmites", "published since AstroGeo22"),
      col = c("grey20", "black", "#2a78d6", "#e69f00", "#b2182b"), lty = c(1, NA, NA, NA, NA),
      lwd = c(2, NA, NA, NA, NA), pch = c(NA, 23, 16, 15, 17), pt.bg = c(NA, "#0072b2", NA, NA, NA),
      ncol = 3, bty = "n", cex = 0.88)
})
