# Final age model of well 12/13-1: tracked 405-kyr eccentricity ridge in the depth CWT of square-root uranium ####
# Pure WaverideR / astrochron workflow (Arts 2023; Meyers 2014):
#   1. Interactively track the 405-kyr ridge on the depth CWT (Morlet, omega_0 = 6) of sqrt(U) using
#      WaverideR::track_period(), saved in data/12-13-1_tracked_405_manual.csv (columns: depth, period, sedrate).
#   2. Snap each depth step to the nearest local wavelet-power maximum within 0.8-1.2 times the tracked period and
#      linearly interpolate across ridge gaps with WaverideR::completed_series().
#   3. Smooth the snapped period curve with a LOWESS filter (span 0.05; astrochron::noLow).
#   4. Convert depth to floating time assigning 405 kyr per tracked period (WaverideR::curve2time).
# Run from the repository root: Rscript R/01_age_model.R
# Output: results/age_model/12-13-1_age_model_rerun.csv (matches data/12-13-1_age_model_final_full.csv).

source(file.path("R", "00_setup.R"))
suppressMessages({
  library(astrochron)
  library(WaverideR)
})
out_dir <- file.path(res_dir, "age_model")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Square-root uranium on its native 0.1524-m (0.5-ft) grid from the top of the Eday Marl Formation (2744.4 m)
URAN <- sqrtU_1213(2744.4)

# Depth CWT (Morlet wavelet, omega_0 = 6)
wt <- analyze_wavelet(URAN, lowerPeriod = 0.5, upperPeriod = 512, omega_nr = 6, verbose = FALSE)

# Interactive tracking in RStudio (uncomment to pick or inspect the 405-kyr ridge interactively;
# pass add_lines = tr[, c("depth", "period")] to overlay the saved tracked period curve):
# tr <- track_period(wt, astro_cycle = 405, lowerPeriod = 8, upperPeriod = 150)
# write.csv(tr, file.path(data_dir, "12-13-1_tracked_405_manual.csv"), row.names = FALSE)

# Load the saved tracked 405-kyr period (m) curve
tr <- read.csv(file.path(data_dir, "12-13-1_tracked_405_manual.csv"))

# Refine with completed_series (0.8-1.2x window), smooth with LOWESS (span 0.05) and convert to floating time
cs <- completed_series(scalogram = wt, tracked_curve = tr[, c("depth", "period")],
    period_up = 1.2, period_down = 0.8, extrapolate = TRUE, genplot = FALSE)
sm <- noLow(cs, smooth = 0.05, output = 2, genplot = FALSE, verbose = FALSE)
tm <- curve2time(tracked_cycle_curve = sm, tracked_cycle_period = 405, genplot = FALSE)

# Assemble depth, floating time, sedimentation rate and tracked 405-kyr period on the native 0.1524-m grid
p405 <- approx(sm[, 1], sm[, 2], URAN[, 1], rule = 2)$y
am <- data.frame(depth_m = URAN[, 1], time_kyr = approx(tm[, 1], tm[, 2], URAN[, 1], rule = 2)$y,
    sed_rate_cm_kyr = 100 * p405 / 405, period_405_m = p405)
am$time_kyr <- am$time_kyr - am$time_kyr[1]
write.csv(am, file.path(out_dir, "12-13-1_age_model_rerun.csv"), row.names = FALSE)

pub <- read.csv(file.path(data_dir, "12-13-1_age_model_final_full.csv"))
if (nrow(pub) == nrow(am)) {
  af_new <- function(z) approx(am$depth_m, am$time_kyr, z, rule = 2)$y
  af_pub <- function(z) approx(pub$depth_m, pub$time_kyr, z, rule = 2)$y
  cat(sprintf("rerun vs archived age model: total %.1f / %.1f kyr, max |dt| %.1f kyr (RMS %.1f kyr)\n",
      max(am$time_kyr), max(pub$time_kyr), max(abs(am$time_kyr - pub$time_kyr)),
      sqrt(mean((am$time_kyr - pub$time_kyr)^2))))
  cat(sprintf("AFB -> base Eday Marl: %.0f / %.0f kyr | AFB -> top Orcadia: %.0f / %.0f kyr | rate: %.1f-%.1f cm/kyr\n",
      af_new(tops_1213["AFB"]) - af_new(tops_1213["Eday_flag"]),
      af_pub(tops_1213["AFB"]) - af_pub(tops_1213["Eday_flag"]),
      af_new(tops_1213["AFB"]) - af_new(tops_1213["Orcadia"]),
      af_pub(tops_1213["AFB"]) - af_pub(tops_1213["Orcadia"]),
      min(am$sed_rate_cm_kyr), max(am$sed_rate_cm_kyr)))
}
