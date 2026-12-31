# Well 11/25-2 ST1: 405-kyr ridge tracking on the NDR gamma-ray log (Supplementary Fig. 19) ####
# Input: data/raw/11_25-_2_jwl_JWL_FILE_304169562.las (GR = merged ISF-BHC runs, 0.5-ft sampling), measured depth.
# Depth relation: depths of Andrews et al. (2016) + 57.4 m = log measured depth (r = 0.99 against curves digitised from
# their figs 5, 7 and 8). Base: breccia from 3703.9 m (well report, core 1) above metamorphic quartzite (excluded).
# AFB: Marshall et al. (2019, table 2) top Achanarras 3486.9 m subsea = 3534.5 m measured depth.
# Method as for well 12/13-1 (R/01_age_model.R): interactive 405-kyr ridge tracking (WaverideR::track_period(), saved in
# data/well_11-25-2/11-25-2_tracked_405_manual.csv), refined with WaverideR::completed_series (0.8-1.2x), smoothed with
# astrochron::noLow (span 0.05) and converted to time with WaverideR::curve2time (405 kyr). Sensitivity runs test raw,
# spike-clipped and log-transformed GR, wider snapping windows (0.7-1.3x) and LOWESS spans (0.03-0.10), plus a forced
# track following the subgroup cycle thicknesses of Andrews et al. (2016).
# Run from the repository root: Rscript R/06_well_11-25-2.R
# Output: results/well_11-25-2/ (rerun of data/well_11-25-2/ and astronomical test of the tuned record).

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

# Interactive tracking in RStudio (uncomment to re-pick interactively on the sqrt(GR) scalogram):
# X0 <- linterp(cbind(md[ok], sqrt(d$GR[ok])), 0.2, genplot = FALSE, verbose = FALSE)
# wt0 <- analyze_wavelet(X0, dj = 1/100, lowerPeriod = 1, upperPeriod = 512, verbose = FALSE, omega_nr = 6)
# tr <- track_period(wt0, astro_cycle = 405, lowerPeriod = 30, upperPeriod = 300)
# write.csv(tr, file.path(data_dir, "well_11-25-2", "11-25-2_tracked_405_manual.csv"), row.names = FALSE)

# Load the saved tracked 405-kyr period (m) curve
tr <- read.csv(file.path(data_dir, "well_11-25-2", "11-25-2_tracked_405_manual.csv"))

run <- function(v, tracked_curve = tr[, c("depth", "period")], p_up = 1.2, p_down = 0.8, span = 0.05) {
  X <- linterp(cbind(md[ok], v), 0.2, genplot = FALSE, verbose = FALSE)
  wt <- analyze_wavelet(X, dj = 1/100, lowerPeriod = 1, upperPeriod = 512, verbose = FALSE, omega_nr = 6)
  cs <- completed_series(scalogram = wt, tracked_curve = tracked_curve, period_up = p_up,
      period_down = p_down, extrapolate = TRUE, genplot = FALSE)
  sm <- noLow(cs, smooth = span, output = 2, genplot = FALSE, verbose = FALSE)
  tm <- curve2time(tracked_cycle_curve = sm, tracked_cycle_period = 405, genplot = FALSE)
  age <- function(z) approx(tm[, 1], tm[, 2], z, rule = 2)$y
  list(X = X, sm = sm, age = age, afb_top = round(age(tops[["AFB"]]) - age(tops[["Mey"]])))
}

gr <- d$GR[ok]
fin <- run(sqrt(gr))
am <- data.frame(depth_md_m = fin$X[, 1], time_kyr = round(fin$age(fin$X[, 1]) - fin$age(tops[["AFB"]]), 1),
    period_405_m = round(approx(fin$sm[, 1], fin$sm[, 2], fin$X[, 1], rule = 2)$y, 2))
am$sed_rate_cm_kyr <- round(am$period_405_m / 4.05, 2)
write.csv(am, file.path(out_dir, "well_11-25-2ST1_age_model_NDR.csv"), row.names = FALSE)

# Sensitivity runs across GR transforms, completed_series snapping tolerances and LOWESS spans
sens <- data.frame(
    var = c("sqrtGR", "rawGR", "clippedsqrtGR", "logGR", "tol_0.7_1.3", "lowess_0.03", "lowess_0.10"),
    afb_top = c(
      fin$afb_top,
      run(gr)$afb_top,
      run(sqrt(pmin(gr, quantile(gr, 0.99))))$afb_top,
      run(log(gr))$afb_top,
      run(sqrt(gr), p_up = 1.3, p_down = 0.7)$afb_top,
      run(sqrt(gr), span = 0.03)$afb_top,
      run(sqrt(gr), span = 0.10)$afb_top
    )
)
write.csv(sens, file.path(out_dir, "well_11-25-2ST1_sensitivity_NDR.csv"), row.names = FALSE)
print(sens)

# Forced Andrews et al. (2016) cycle-thickness check (1 lithological cycle = 19.9 kyr precession)
sg <- data.frame(top = c(2840, 3182, 3360, 3474, 3645) + 57.4, cyc = c(6.05, 8.05, 6.33, 10.6, 10.6))
z_and <- seq(min(md[ok]), max(md[ok]), by = 10)
p_and <- sapply(z_and, function(zz) sg$cyc[max(which(sg$top <= zz))] * 405 / 19.9)
and_run <- run(sqrt(gr), tracked_curve = data.frame(depth = z_and, period = p_and))
cat(sprintf("Forced Andrews et al. (2016) cycle-thickness track: AFB -> top Mey = %d kyr\n", and_run$afb_top))

# Astronomical tests of the tuned record (as for well 12/13-1)
Ut <- linterp(cbind(fin$age(fin$X[, 1]), fin$X[, 2]), 1, genplot = FALSE, verbose = FALSE)
r <- WaverideR::test_tuned(Ut, plot = FALSE, verbose = FALSE, n_surr = 20, constraints = NULL)
saveRDS(r, file.path(out_dir, "well_11-25-2ST1_test_tuned.rds"))
print(r$k_ranges)
print(r$am)
