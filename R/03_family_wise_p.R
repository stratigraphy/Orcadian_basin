# Family-wise p-value of the TimeOpt noise calibrations (minimum-p method) ####
# For both the constant-rate (calib_shape_const_*.rds) and minimal-tuning rate-history (calib_shape_minimal_*.rds)
# calibrations, the lowest same-rate p over the trial rates is compared with the lowest same-rate p of every noise
# series (each noise series judged against the other noise series at the same rate). The family-wise p is the share
# of noise series whose lowest same-rate p is at least as low as that of the record. Rates below rate_min are left
# out, because record and noise fits are close to zero there; the manuscript value uses rate_min = 3 cm/kyr.
# The record's p is ranked among n + 1 values and each noise series' p among n, so the record's p is scaled by
# (n + 1) / n before the comparison; otherwise ties (e.g. both at the lowest possible p) would not be counted.
# Run from the repository root: Rscript R/03_family_wise_p.R
# Output: results/timeopt_noise/family_wise_p.csv

source(file.path("R", "00_setup.R"))
in_dir <- file.path(res_dir, "timeopt_noise")

fw_p <- function(a, rate_min) {
  M <- a$M
  r <- a$res
  ok <- r$rate >= rate_min
  n <- nrow(M)
  pn <- matrix(NA_real_, n, sum(ok))
  cols <- which(ok)
  for (jj in seq_along(cols)) {
    j <- cols[jj]
    for (i in seq_len(n)) {
      pn[i, jj] <- (sum(M[-i, j] >= M[i, j]) + 1) / n
    }
  }
  minp_noise <- numeric(n)
  for (i in seq_len(n)) {
    minp_noise[i] <- min(pn[i, ])
  }
  minp_obs <- min(r$p[ok])
  data.frame(rate_min = rate_min, best_rate = r$rate[ok][which.min(r$p[ok])], p_same_rate = minp_obs,
      p_family_wise = mean(minp_noise <= minp_obs * (n + 1) / n + 1e-12))
}

out <- NULL
for (shape in c("const", "minimal")) {
  for (noise in c("ar1", "pl")) {
    f <- file.path(in_dir, paste0("calib_shape_", shape, "_", noise, ".rds"))
    if (!file.exists(f)) next
    a <- readRDS(f)
    for (rm in c(1, 3, 5)) {
      out <- rbind(out, cbind(shape = shape, noise = noise, fw_p(a, rm)))
    }
  }
}
print(out, row.names = FALSE, digits = 3)
write.csv(out, file.path(in_dir, "family_wise_p.csv"), row.names = FALSE)
