# Is the precession constant k of the tuned square-root uranium record set by the data or by the search window? ####
# The axial precession period P_k (20.80 +/- 0.97 kyr in WaverideR 0.7.0; 21.27 +/- 0.46 kyr in WaverideR 0.6.0,
# obliquity + precession) comes from WaverideR::test_tuned: significant
# MTM peaks of the tuned record are assigned to k+s3, k+s6, k+g5, k+g2 and k+g4 within a search window
# k = 19.5-23.5 kyr, and all consistent assignments in play are combined. This script
#   1. moves the window (18.5-22.5 and 20.5-24.5 kyr), widens it (17.5-25.5 kyr) and slides a 4-kyr window in steps of
#      0.25 kyr: pull = shift of k / shift of the window centre (1 = follows the window, 0 = set by the data);
#   2. runs the same pipeline on noise without astronomical signal (null test): AR(1) and power-law noise with the
#      lag-1 autocorrelation or the spectral slope of the square-root uranium depth series, simulated in depth and put
#      on time with the same age model (405-kyr ridge), for the same four windows.
# Run from the repository root: Rscript R/04_k_window_test.R [n_ar1 = 10000] [n_pl = 10000] [cores = 2] [null_windows = manuscript]
#   null_windows = "manuscript" runs the null test in the 19.5-23.5 kyr window only; "all" runs it in all four windows.
# Output: results/k_window_test/ (k_window_test.rds and csv tables; SI 6 and Supplementary Fig. 17)
source(file.path("R", "00_setup.R"))
suppressPackageStartupMessages({
  library(astrochron)
  library(WaverideR)
})
a <- commandArgs(TRUE)
out_dir <- file.path(res_dir, "k_window_test")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
n_ar1 <- 10000
n_pl <- 10000
cores <- 2
null_windows <- "manuscript"
if (length(a) >= 1) {
  n_ar1 <- as.integer(a[1])
}
if (length(a) >= 2) {
  n_pl <- as.integer(a[2])
}
if (length(a) >= 3) {
  cores <- as.integer(a[3])
}
if (length(a) >= 4) {
  null_windows <- a[4]
}
# inputs: the square-root uranium depth series and the final age model (depth, time)
URAN <- sqrtU_1213(2744.4)
amod <- read.csv(file.path(data_dir, "12-13-1_age_model_final_full.csv"))
am <- cbind(depth = amod$depth_m, time = amod$time_kyr)
if (nrow(URAN) != nrow(am) || max(abs(URAN[, 1] - am[, "depth"])) > 1e-6) {
  stop("sqrt(U) depths and age-model depths differ")
}
windows <- data.frame(window = c("19.5-23.5 (manuscript)", "18.5-22.5 (down 1)", "20.5-24.5 (up 1)",
    "17.5-25.5 (wide)"), lo = c(19.5, 18.5, 20.5, 17.5), hi = c(23.5, 22.5, 24.5, 25.5), stringsAsFactors = FALSE)
slide_lo <- seq(17, 21, by = 0.25)

# one run of test_tuned: k per group, best solution and number of solutions
run_k <- function(x, lo, hi) {
  r <- NULL
  invisible(capture.output(r <- tryCatch(WaverideR::test_tuned(x, plot = FALSE, verbose = FALSE, constraints = NULL,
      n_surr = 2, k_search = c(lo, hi)), error = function(e) NULL)))
  out <- c(k_both = NA, sd_both = NA, k_prec = NA, sd_prec = NA, k_obl = NA, sd_obl = NA, k_best = NA,
      n_best = 0, n_solutions = 0, n_inplay = NA, pass = 0)
  if (is.null(r)) {
    return(out)
  }
  kr <- r$k_ranges
  if (!is.null(kr)) {
    for (j in seq_len(nrow(kr))) {
      if (kr$what[j] == "obliquity + precession") {
        out["k_both"] <- kr$k[j]
        out["sd_both"] <- kr$sd[j]
        out["k_best"] <- kr$k_best[j]
        out["n_inplay"] <- kr$options[j]
      }
      if (kr$what[j] == "precession") {
        out["k_prec"] <- kr$k[j]
        out["sd_prec"] <- kr$sd[j]
      }
      if (kr$what[j] == "obliquity") {
        out["k_obl"] <- kr$k[j]
        out["sd_obl"] <- kr$sd[j]
      }
    }
  }
  if (!is.null(r$solutions) && nrow(r$solutions) > 0) {
    out["n_solutions"] <- nrow(r$solutions)
    out["n_best"] <- r$solutions$n[1]
  }
  out["pass"] <- as.numeric(grepl("^PASS", r$k_status))
  out
}

# Observed record: four windows and the sliding window ####
x_obs <- cbind(am[, "time"], URAN[, 2])
obs <- NULL
for (i in seq_len(nrow(windows))) {
  v <- run_k(x_obs, windows$lo[i], windows$hi[i])
  obs <- rbind(obs, data.frame(window = windows$window[i], lo = windows$lo[i], hi = windows$hi[i],
      centre = (windows$lo[i] + windows$hi[i]) / 2, t(v)))
}
obs$pull_vs_manuscript <- NA
for (i in 2:3) {
  obs$pull_vs_manuscript[i] <- (obs$k_both[i] - obs$k_both[1]) / (obs$centre[i] - obs$centre[1])
}
slide <- NULL
for (i in seq_along(slide_lo)) {
  v <- run_k(x_obs, slide_lo[i], slide_lo[i] + 4)
  slide <- rbind(slide, data.frame(lo = slide_lo[i], hi = slide_lo[i] + 4, centre = slide_lo[i] + 2, t(v)))
}
fit <- lm(k_both ~ centre, data = slide[!is.na(slide$k_both), ])
# all consistent assignments in the wide window (17.5-25.5 kyr), ranked by number of terms and spectral strength
r_wide <- NULL
invisible(capture.output(r_wide <- WaverideR::test_tuned(x_obs, plot = FALSE, verbose = FALSE, constraints = NULL,
    n_surr = 2,
    k_search = c(17.5, 25.5))))
sol_wide <- r_wide$solutions[, c("option", "k", "sd", "what", "terms", "n", "strength")]
write.csv(sol_wide, file.path(out_dir, "k_window_solutions_wide.csv"), row.names = FALSE)
cat("Five-term solutions in the wide window (kyr):", paste(sprintf("%.2f", sort(sol_wide$k[sol_wide$n == 5])),
    collapse = ", "), "\n")
cat("Observed record:\n")
print(obs[, c("window", "k_both", "sd_both", "k_prec", "k_obl", "k_best", "n_best", "n_inplay", "n_solutions",
    "pull_vs_manuscript")], right = FALSE)
cat("Sliding 4-kyr window: slope of k against window centre =", round(coef(fit)[2], 3), "\n")
write.csv(obs, file.path(out_dir, "k_window_observed.csv"), row.names = FALSE)
write.csv(slide, file.path(out_dir, "k_window_sliding.csv"), row.names = FALSE)

# Null test: noise in depth, put on time with the same age model ####
z <- as.numeric(scale(URAN[, 2]))
n <- length(z)
rho <- cor(z[-1], z[-n])
# spectral slope of the depth series (periodogram, log-log fit below the Nyquist / 2)
P <- Mod(fft(z))^2
f <- (0:(n - 1)) / n
q <- f > 0 & f < 0.25
beta <- -coef(lm(log(P[q]) ~ log(f[q])))[2]
cat("AR(1) rho at 0.1524 m =", round(rho, 4), "; power-law slope beta =", round(beta, 3), "\n")
sim_ar1 <- function(seed) {
  set.seed(seed)
  e <- rnorm(n)
  y <- numeric(n)
  y[1] <- e[1]
  for (i in 2:n) {
    y[i] <- rho * y[i - 1] + sqrt(1 - rho^2) * e[i]
  }
  y
}
sim_pl <- function(seed) {
  set.seed(seed)
  m <- 2 * n
  ff <- (0:(m - 1)) / m
  ff[ff > 0.5] <- 1 - ff[ff > 0.5]
  amp <- numeric(m)
  amp[ff > 0] <- ff[ff > 0]^(-beta / 2)
  X <- amp * complex(real = rnorm(m), imaginary = rnorm(m))
  y <- Re(fft(X, inverse = TRUE))[1:n]
  as.numeric(scale(y))
}
jobs <- list()
for (s in seq_len(n_ar1)) {
  jobs[[length(jobs) + 1]] <- list(type = "AR1", seed = 1000 + s)
}
for (s in seq_len(n_pl)) {
  jobs[[length(jobs) + 1]] <- list(type = "power law", seed = 1000000 + s)
}
# windows used in the null test
if (null_windows == "manuscript") {
  null_win <- windows[1, , drop = FALSE]
} else {
  null_win <- windows
}
null_job <- function(job) {
  if (job$type == "AR1") {
    y <- sim_ar1(job$seed)
  } else {
    y <- sim_pl(job$seed)
  }
  x <- cbind(am[, "time"], y)
  rows <- NULL
  for (i in seq_len(nrow(null_win))) {
    v <- run_k(x, null_win$lo[i], null_win$hi[i])
    rows <- rbind(rows, data.frame(type = job$type, seed = job$seed, window = null_win$window[i], lo = null_win$lo[i],
        hi = null_win$hi[i], t(v)))
  }
  rows
}
cl <- parallel::makePSOCKcluster(cores)
invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages({
  library(astrochron)
  library(WaverideR)
})))
parallel::clusterExport(cl, c("am", "null_win", "run_k", "n", "rho", "beta", "sim_ar1", "sim_pl"))
t0 <- Sys.time()
res <- parallel::parLapply(cl, jobs, null_job)
parallel::stopCluster(cl)
cat("null runs:", length(jobs), "x", nrow(null_win), "windows,", format(Sys.time() - t0), "\n")
null <- do.call(rbind, res)
write.csv(null, file.path(out_dir, "k_window_null.csv"), row.names = FALSE)

# Summary of the null test per noise type and window ####
summ <- NULL
for (ty in unique(null$type)) {
  for (i in seq_len(nrow(null_win))) {
    d <- null[null$type == ty & null$window == null_win$window[i], ]
    o <- obs[obs$window == null_win$window[i], ]
    kb <- d$k_both[!is.na(d$k_both)]
    summ <- rbind(summ, data.frame(type = ty, window = null_win$window[i], n_sim = nrow(d),
        share_pass = mean(d$pass), share_with_k_both = mean(!is.na(d$k_both)),
        k_both_median = median(kb), k_both_lo95 = unname(quantile(kb, 0.025)),
        k_both_hi95 = unname(quantile(kb, 0.975)), sd_both_median = median(d$sd_both, na.rm = TRUE),
        n_best_median = median(d$n_best), share_n_best_ge_obs = mean(d$n_best >= o$n_best),
        share_within_obs_1sd = mean(abs(d$k_both - o$k_both) <= o$sd_both, na.rm = TRUE) *
        mean(!is.na(d$k_both)),
        obs_k_both = o$k_both, obs_n_best = o$n_best, window_centre = (null_win$lo[i] + null_win$hi[i]) / 2))
  }
}
for (v in names(summ)) {
  if (is.numeric(summ[[v]])) {
    summ[[v]] <- signif(summ[[v]], 4)
  }
}
write.csv(summ, file.path(out_dir, "k_window_null_summary.csv"), row.names = FALSE)
print(summ, right = FALSE)
saveRDS(list(obs = obs, slide = slide, sol_wide = sol_wide, null = null, summ = summ, rho = rho, beta = beta),
    file.path(out_dir, "k_window_test.rds"))
