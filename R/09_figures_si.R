# Supplementary Figures 2-6, 11-16 and 19 and Supplementary Tables 1-2 of Arts et al. (well 12/13-1) ####
# Supplementary Figs 7-10, 17 and 18 are drawn by R/08_figures_main.R; Supplementary Fig. 1 by R/10_figure_s1_wells.R;
# Supplementary Fig. 20 by R/11_fig01_and_si20_maps.R; Supplementary Fig. 21 by R/13_fig_s21_electrofacies_audit.R.
# Run from the repository root: Rscript R/09_figures_si.R  (or Rscript R/run_all_figures.R --editable)
# Output: PNG (600 dpi), editable SVG (svglite) and vector PDF (cairo_pdf) in figures/, tables in results/si_tables/.

source(file.path("R", "00_setup.R"))
source(file.path("R", "figure_helpers.R"))
suppressMessages({
  library(astrochron)
  library(WaverideR)
})
fig_cache <- file.path(large_dir, "figure_objects.RData")
need_file(fig_cache, paste("Download figure_objects.RData from the Zenodo data record (README.md)",
                            "or run R/08_figures_main.R."))
load(fig_cache)
sync_kac_boundary(environment(), z_kac_val = 3191.0)
tab_dir <- file.path(res_dir, "si_tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# Helper graphics of the Supplementary figures
cc["hprec"] <- "#c51b7d"
ink <- "#1a1a1a"
ink2 <- "#5a5a5a"
data_col <- "grey58"
pt_col <- setNames(fm_col, c("Eday Marl", "Eday Flag.", "Eday Sst.", "upper Orcadia", "lower Orcadia"))
r1d <- function(v) round(v, -1)
set_par <- function(...) par(las = 1, tcl = -0.22, mgp = c(1.8, 0.4, 0), cex.axis = 0.9,
    cex.lab = 0.95, lwd = 0.8, bty = "o", ...)
panel_lab <- function(l, line = 0.25, adj = 0) mtext(l, side = 3, adj = adj, line = line, font = 2, cex = 1.05)
scalogram_v <- function(w, xlab = "", ylab = "Period (kyr)", at = c(4, 16, 64, 256, 1024), ylim = NULL, ...) {
  Z <- sqrt(t(w$Power))
  q <- quantile(Z, c(0.02, 0.995), na.rm = TRUE)
  Z[Z > q[2]] <- q[2]
  Z[Z < q[1]] <- q[1]
  y <- log2(w$Period)
  if (is.null(ylim)) {
    ylim <- range(y)
  }
  image(w$x, y, Z, col = hcl.colors(100, "viridis"), useRaster = TRUE, ylim = ylim,
      xaxs = "i", yaxs = "i", xlab = xlab, ylab = ylab, yaxt = "n", ...)
  axis(2, at = log2(at), labels = at)
  polygon(c(w$coi.1, rev(w$coi.1)), c(w$coi.2, rep(max(y) + 10, length(w$coi.2))),
      col = adjustcolor("white", 0.55), border = NA)
  box()
  invisible(unname(q))
}

# Supplementary Fig. 2: spectral gamma-ray cross-plots ####
make_si_figure("FigS02_crossplots", 7.4, function() {
  set.seed(1)
  layout(matrix(1:9, 3, byrow = TRUE))
  set_par(mar = c(3.2, 3.4, 1.5, 0.6))
  ptc <- adjustcolor(pt_col[as.integer(L$unit)], 0.42)
  o <- sample(nrow(L))
  xy <- list(c("GR", "K", "GR (API)", "K (%)"), c("GR", "Uppm", "GR (API)", "U (ppm)"), c("GR", "Th", "GR (API)",
      "Th (ppm)"),
      c("K", "Uppm", "K (%)", "U (ppm)"), c("K", "Th", "K (%)", "Th (ppm)"), c("Uppm", "Th", "U (ppm)", "Th (ppm)"),
      c("ThK", "Uppm", "ln(Th/K)", "U (ppm)"), c("CGR", "NDsep", "CGR (API)", "Neutron-density separation"), c("GR",
          "CGR", "GR (API)", "CGR (API)"))
  for (j in seq_along(xy)) {
    a <- xy[[j]]
    plot(L[[a[1]]][o], L[[a[2]]][o], pch = 16, cex = 0.25, col = ptc[o], xlab = a[3], ylab = a[4])
    panel_lab(LETTERS[j], adj = 0, line = 0.25)
  }
})

# Supplementary Fig. 3: lithology cross-plots (outside bottom legend, readable labels) ####
make_si_figure("FigS03_lithology", 4.25, function() {
  set.seed(1)
  layout(matrix(c(1, 2, 3, 4, 4, 4), nrow = 2, byrow = TRUE), heights = c(1, 0.25))
  set_par(mar = c(3.2, 3.6, 1.6, 0.6))
  ptc <- adjustcolor(pt_col[as.integer(L$unit)], 0.42)
  o <- sample(nrow(L))
  fld <- c(28, 12, 3.5, 2)
  plot(L$K[o], L$Th[o], pch = 16, cex = 0.25, col = ptc[o], xlim = c(0, 5), ylim = c(0, 20), xaxs = "i", yaxs = "i",
      xlab = "K (%)", ylab = "Th (ppm)")
  for (r in fld) {
    abline(0, r, lty = ifelse(r == 3.5, 1, 2), lwd = ifelse(r == 3.5, 1.4, 0.7), col = ink2)
  }
  text(3.75, 17.5, "mixed-layer\nclay", cex = 0.78, col = ink2, adj = c(0.5, 0.5))
  text(4.88, 4.9 * sqrt(3.5 * 2), "illite", cex = 0.82, col = ink2, adj = c(1, 0.5))
  text(4.88, 4.9 * 1.2, "micas, feldspar", cex = 0.82, col = ink2, adj = c(1, 0.5))
  text(1.30, 19.0, "kaolinite", cex = 0.78, col = ink2, adj = c(0.5, 0.5))
  panel_lab("A")
  plot(L$NPHI[o], L$RHOB[o], pch = 16, cex = 0.25, col = ptc[o], xlim = c(-0.05, 0.35), ylim = c(3.0, 2.3),
      xlab = "Neutron porosity (v/v)",
      ylab = expression(rho[b] ~ "(g/cm"^3*")"))
  mx <- list(sandstone = c(-0.035, 2.65), limestone = c(0, 2.71), dolomite = c(0.02, 2.87))
  mx_lab_s <- c(sandstone = "sst", limestone = "lst", dolomite = "dol")
  for (m in names(mx)) {
    p0 <- mx[[m]]
    slp <- (p0[2] - 1) / (1 - p0[1])
    segments(p0[1], p0[2], p0[1] + 0.4, p0[2] - 0.4 * slp, lty = 2, col = ink2, lwd = 0.7)
    ly <- 2.345
    lx <- p0[1] + (p0[2] - ly) / slp
    if (m == "sandstone") {
      text(lx - 0.008, ly, mx_lab_s[[m]], cex = 0.78, col = ink2, font = 3, adj = c(1, 0.5))
    } else {
      text(lx + 0.006, ly, mx_lab_s[[m]], cex = 0.78, col = ink2, font = 3, adj = c(0, 0.5))
    }
  }
  points(-0.002, 2.98, pch = 4, cex = 1.1, lwd = 1.5)
  text(-0.002, 2.98, "anhydrite", pos = 4, cex = 0.84)
  panel_lab("B")
  plot(L$Umaa[o], L$rhomaa[o], pch = 16, cex = 0.25, col = ptc[o], xlim = c(2, 17), ylim = c(3.05, 2.5),
      xlab = expression(U[maa] ~ "(barns/cm"^3*")"),
      ylab = expression(rho[maa] ~ "(g/cm"^3*")"))
  mn <- rbind(quartz = c(4.8, 2.65), calcite = c(13.8, 2.71), dolomite = c(9.0, 2.87), anhydrite = c(14.9, 2.98))
  polygon(mn[1:3, 1], mn[1:3, 2], border = ink2, lty = 2)
  points(mn, pch = 4, lwd = 1.5)
  text(mn, rownames(mn), pos = c(3, 3, 1, 1), cex = 0.84)
  panel_lab("C")
  par(mar = c(0, 0.2, 0, 0.2))
  plot.new()
  legend("center", fm_names, pch = 16, col = fm_col, pt.cex = 1.4, bty = "n", ncol = 3, cex = 0.84, x.intersp = 0.65, y.intersp = 1.15)
})

# Supplementary Fig. 4: multi-scale rolling-window correlation of square-root uranium ####
make_si_figure("FigS04_mrca", 8.5, function() {
  mlab_u <- c(sqrtGR = "\u221aGR", CGR = "CGR", sqrtU = "\u221aU", Th = "Th", K = "K", UTh = "U/Th", lnThK = "ln(Th/K)",
      RHOB = "RHOB", NPHI = "NPHI", PEF = "PEF", DT = "DT", logILD = "log ILD", SP = "SP")
  layout(rbind(c(1:6, 13), c(7:12, 13)), widths = c(rep(1, 6), 0.68))
  set_par(oma = c(0, 3.4, 0, 0))
  yl <- rev(range(mz))
  bnd <- b_d[c("flag", "sst", "Orcadia", "AFB")]
  mr_col <- colorRampPalette(c("#2b1cff", "#8f88ff", "white", "#ffc97a", "#ff9800"))(101)
  # 95% significance of r per window: two-sided t test with the effective number of points of two autocorrelated
  # series, n_eff = n (1 - a1 b1) / (1 + a1 b1), a1 and b1 = lag-1 autocorrelations of the two logs
  mdz <- median(diff(mz))
  lag1 <- function(v) {
    v <- v - mean(v)
    sum(v[-1] * v[-length(v)]) / sum(v^2)
  }
  n_win <- 2 * round(mr_win / mdz / 2) + 1
  r_crit <- function(a1, b1) {
    n_eff <- pmax(n_win * (1 - a1 * b1) / (1 + a1 * b1), 3)
    tq <- qt(0.975, n_eff - 2)
    tq / sqrt(n_eff - 2 + tq^2)
  }
  for (j in seq_along(mr_U)) {
    par(mar = c(2.8, 0.35, 2.0, 0.35))
    M <- mr_U[[j]]
    image(mr_win, mz[mr_sub], t(M), col = mr_col, zlim = c(-1, 1), ylim = yl, yaxs = "i", useRaster = TRUE,
        xlab = "Window (m)", ylab = "", yaxt = if (j %in% c(1, 7)) { "s" } else { "n" })
    rc <- r_crit(lag1(mlogs$sqrtU), lag1(mlogs[[names(mr_U)[j]]]))
    Z <- abs(M) - matrix(rc, nrow(M), ncol(M), byrow = TRUE)
    Z[!is.finite(Z)] <- -1
    contour(mr_win, mz[mr_sub], t(Z), levels = 0, add = TRUE, drawlabels = FALSE, lwd = 0.5)
    abline(h = bnd, lty = 3, col = "grey30")
    mtext(paste("\u221aU vs", mlab_u[names(mr_U)[j]]), side = 3, line = 0.15, cex = 0.82)
    panel_lab(LETTERS[j], line = 1.0)
  }
  mtext("Depth (m)", side = 2, outer = TRUE, line = 2.4, cex = 0.92, las = 0)
  par(mai = c(2.5, 0.06, 2.3, 0.42))
  zz <- seq(-1, 1, length.out = 101)
  image(1, zz, matrix(zz, 1), col = mr_col, xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  axis(4, at = seq(-1, 1, 0.5))
  mtext("r", side = 3, line = 0.3, cex = 0.9)
})

# Supplementary Fig. 5: mean rolling-window correlation of all log pairs ####
make_si_figure("FigS05_mrca_matrix", 8.0, function() {
  mlab_u <- c(sqrtGR = "\u221aGR", CGR = "CGR", sqrtU = "\u221aU", Th = "Th", K = "K", UTh = "U/Th", lnThK = "ln(Th/K)",
      RHOB = "RHOB", NPHI = "NPHI", PEF = "PEF", DT = "DT", logILD = "log ILD", SP = "SP")
  mr_col <- colorRampPalette(c("#2b1cff", "#8f88ff", "white", "#ffc97a", "#ff9800"))(101)
  layout(matrix(c(1, 2, 5, 3, 4, 5), 2, byrow = TRUE), widths = c(1, 1, 0.22))
  set_par(mar = c(4.6, 4.6, 1.8, 0.3))
  nl <- names(mlogs)
  np <- length(nl)
  for (w in c(1, 5, 20, 50)) {
    R <- diag(np)
    dimnames(R) <- list(nl, nl)
    for (i in seq_len(nrow(mpairs))) {
      R[mpairs[i, 1], mpairs[i, 2]] <- R[mpairs[i, 2], mpairs[i, 1]] <- mr_mean[as.character(w), i]
    }
    Rl <- R[2:np, 1:(np - 1)]
    Rl[upper.tri(Rl)] <- NA
    m1 <- np - 1
    image(1:m1, 1:m1, t(Rl[m1:1, ]), col = mr_col, zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "")
    axis(1, at = 1:m1, labels = mlab_u[nl[1:m1]], las = 2, cex.axis = 0.92, lwd = 0)
    axis(2, at = m1:1, labels = mlab_u[nl[2:np]], las = 1, cex.axis = 0.92, lwd = 0)
    mtext(sprintf("%g-m windows", w), side = 3, line = 0.25, cex = 0.95)
    panel_lab(LETTERS[match(w, c(1, 5, 20, 50))], line = 0.25, adj = 0)
  }
  par(mai = c(2.1, 0.06, 2.1, 0.44))
  zz <- seq(-1, 1, length.out = 101)
  image(1, zz, matrix(zz, 1), col = mr_col, xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  axis(4, at = seq(-1, 1, 0.5), cex.axis = 0.9)
  mtext("r", side = 3, line = 0.35, cex = 0.92)
}, w = 7.4)

# Shared compaction-detrended gauge-hole dataset (single source of truth in R/figure_helpers.R) ####
D_si <- build_petro_df(L, las_2, raw_dir, las_1213)

# Precompute SI Fig. 6D 405-kyr filters once outside draw() for fast multi-format export ####
q_si <- function(...) suppressMessages(suppressWarnings(...))
tn_si_ml <- function(x, lo, hi, roll = 10^10, xmax = 1/50)
  q_si(taner(x, flow = 1/hi, fhigh = 1/lo, roll = roll, xmax = xmax, addmean = FALSE, genplot = FALSE, verbose = FALSE))
t1_s6 <- seq(0, floor(max(D_si$t)), by = 1)
ok_u_s6   <- is.finite(D_si$U)
u_t1_s6   <- cbind(t1_s6, approx(D_si$t[ok_u_s6], D_si$U[ok_u_s6], t1_s6, rule = 2)$y)
ok_dlr_s6 <- !D_si$wash & !D_si$ngt_bad & is.finite(D_si$dlr_dt)
dlr_t1_s6 <- cbind(t1_s6, approx(D_si$t[ok_dlr_s6], D_si$dlr_dt[ok_dlr_s6], t1_s6, rule = 2)$y)
f4_u_s6   <- tn_si_ml(u_t1_s6, 305, 505)[, 2];   f4_u_s6   <- f4_u_s6 / sd(f4_u_s6)
f4_dlr_s6 <- tn_si_ml(dlr_t1_s6, 305, 505)[, 2]; f4_dlr_s6 <- f4_dlr_s6 / sd(f4_dlr_s6)

# Supplementary Fig. 6: petrophysical QC (3068.8 m splice), compaction trends & uranium-free Passey Delta-log-R ####
make_si_figure("FigS06_qc_compaction_dlr", 9.15, function() {
  cBlue <- "#2166ac"; cRed <- "#b2182b"; cOrg <- "#d95f02"
  layout(matrix(c(1, 2, 3, 4, 5, 5, 6, 6, 7, 7, 8, 8), nrow = 6, byrow = TRUE),
         heights = c(1.20, 0.18, 1.02, 0.26, 0.96, 0.16))
  set_par(mgp = c(2.1, 0.45, 0), cex.axis = 0.92, cex.lab = 0.96)

  # Panel A: 3068.8 m splice & caliper
  par(mar = c(3.2, 4.2, 3.0, 1.0))
  rat_raw <- D_si$CGR_raw / D_si$CGR_calc
  plot(rat_raw, D_si$z, type = "l", lwd = 1.1, col = cBlue, ylim = rev(range(D_si$z)), xlim = c(0.77, 1.03),
       xlab = "Raw CGR / (4Th + 16K)", ylab = "Measured depth (m)", yaxs = "i")
  abline(h = 3068.8, col = cRed, lwd = 1.5, lty = 2)
  text(1.02, 3048, "Splice: 3068.8 m\n(+12.6% step)", col = cRed, adj = c(1, 0), cex = 0.80, font = 2)
  text(1.02, 2845, "12.25-in run\n(0.847)", col = cBlue, adj = c(1, 0.5), cex = 0.80)
  text(0.78, 3260, "8.5-in run\n(0.954)", col = cBlue, adj = c(0, 0.5), cex = 0.80)
  par(new = TRUE)
  plot(D_si$CALI, D_si$z, type = "l", lwd = 0.5, col = adjustcolor("grey45", 0.8),
       ylim = rev(range(D_si$z)), xlim = c(6, 18), axes = FALSE, xlab = "", ylab = "", yaxs = "i")
  axis(3, at = c(8, 12, 16), col = "grey40", col.axis = "grey35")
  mtext("Caliper (in)", side = 3, line = 1.5, cex = 0.88, col = "grey35")
  panel_lab("A", line = 1.7, adj = 0)

  # Panel B: Compaction drift in constant-clay mudstones (curved all-well + within-Orcadia linear >= 2971.8 m)
  par(mar = c(3.2, 3.6, 3.0, 1.0))
  mud <- D_si$mud; orc_m <- mud & D_si$z >= tops_d["Orcadia"]
  plot(D_si$DT[mud], D_si$z[mud], pch = 16, cex = 0.44, col = adjustcolor(cBlue, 0.50),
       ylim = rev(range(D_si$z)), xlim = c(50, 78), xlab = "Sonic DT (\u00b5s/ft)", ylab = "", yaxs = "i")
  abline(h = c(tops_d["Eday_flag"], tops_d["Eday_sst"], tops_d["Orcadia"], z_kac), lty = 3, col = "grey45")
  abline(h = tops_d["AFB"], col = afb_col, lwd = 0.9)
  text(77.5, c(2795, 2888, 2950, 3082, 3260),
       c("Eday Marl", "Eday Flag.", "L. Eday Sst.", "Stage 2 (shoaling)", "Stage 1 (anoxic)"),
       adj = c(1, 0.5), cex = 0.72, col = "grey30", font = 3)
  zg_all <- seq(min(D_si$z[mud]), max(D_si$z[mud]), length.out = 200)
  zg_orc <- seq(min(D_si$z[orc_m]), max(D_si$z[orc_m]), length.out = 100)
  m_dt_q <- lm(DT ~ z + I(z^2), data = D_si[mud, ])
  m_dt_o <- lm(DT ~ z, data = D_si[orc_m, ])
  lines(predict(m_dt_q, newdata = data.frame(z = zg_all)), zg_all, col = cBlue, lwd = 2.2)
  lines(predict(m_dt_o, newdata = data.frame(z = zg_orc)), zg_orc, col = "#08306b", lwd = 1.9, lty = 2)
  par(new = TRUE)
  plot(D_si$lnILD[mud], D_si$z[mud], pch = 16, cex = 0.44, col = adjustcolor(cOrg, 0.50),
       ylim = rev(range(D_si$z)), xlim = c(1.5, 6.2), axes = FALSE, xlab = "", ylab = "", yaxs = "i")
  m_r_q <- lm(lnILD ~ z + I(z^2), data = D_si[mud, ])
  m_r_o <- lm(lnILD ~ z, data = D_si[orc_m, ])
  lines(predict(m_r_q, newdata = data.frame(z = zg_all)), zg_all, col = cOrg, lwd = 2.2)
  lines(predict(m_r_o, newdata = data.frame(z = zg_orc)), zg_orc, col = "#8c2d04", lwd = 1.9, lty = 2)
  axis(3, at = c(2, 3, 4, 5, 6), col = cOrg, col.axis = cOrg)
  mtext("ln(ILD, \u03a9 m)", side = 3, line = 1.5, cex = 0.88, col = cOrg)
  panel_lab("B", line = 1.7, adj = 0)

  # Row 2: Dedicated outside legends below A & B
  par(mar = c(0, 0.3, 0, 0.3)); plot.new()
  legend("center", c("Raw CGR/(4Th+16K)", "Caliper (washouts)"), col = c(cBlue, "grey45"),
         lwd = c(1.8, 1.2), bty = "n", horiz = TRUE, cex = 0.84)
  par(mar = c(0, 0.1, 0, 0.1)); plot.new()
  legend("center",
         c("DT curved",
           sprintf("Orcadia lin. (\u2212%.2f/100m)", abs(100*coef(m_dt_o)[2])),
           "ln ILD curved",
           sprintf("Orcadia lin. (+%.2f/100m)", 100*coef(m_r_o)[2])),
         col = c(cBlue, "#08306b", cOrg, "#8c2d04"), lwd = c(2.2, 1.9, 2.2, 1.9),
         lty = c(1, 2, 1, 2), bty = "n", ncol = 2, cex = 0.70, x.intersp = 0.45, seg.len = 1.5)

  # Row 3 (Panel C): Detrended Passey Delta-log-R vs sqrt(U) with high-contrast formation colours
  par(mar = c(3.1, 4.2, 1.8, 1.0))
  ok_f <- D_si$fine_ok & is.finite(D_si$dlr_dt) & is.finite(D_si$U)
  hc_col <- c("#1b9e77", "#6a3d9a", "#d99200", "#737373", "#1a1a1a")
  ids <- sample(which(ok_f))
  plot(D_si$U[ids], D_si$dlr_dt[ids], pch = 16, cex = 0.56,
       col = adjustcolor(hc_col[as.integer(D_si$unit[ids])], 0.78),
       xlim = c(0, 11.5), ylim = c(-0.3, 1.9),
       xlab = "Square-root uranium, \u221aU (\u221appm)", ylab = "Detrended \u0394log R")
  lm_dlr_u <- lm(dlr_dt ~ U, data = D_si[ok_f, ])
  abline(lm_dlr_u, col = "white", lwd = 3.4)
  abline(lm_dlr_u, col = cRed, lwd = 2.0, lty = 2)
  panel_lab("C", line = 0.25, adj = 0)

  # Row 4: Outside 5-formation legend below Panel C
  par(mar = c(0, 0.2, 0, 0.2)); plot.new()
  legend("center", fm_names, pch = 16, col = hc_col, pt.cex = 1.45, bty = "n", ncol = 3, cex = 0.82, x.intersp = 0.65, y.intersp = 1.15)

  # Row 5 (Panel D): 5.4-Myr time-domain 405-kyr overlay of Delta-log-R vs sqrt(U)
  par(mar = c(3.1, 4.2, 1.8, 1.0))
  plot(t1_s6, f4_u_s6, type = "l", col = cRed, lwd = 1.8, xaxs = "i", ylim = c(-2.6, 2.6),
       xlab = "Time (kyr, floating; 0 = top of record)", ylab = "405-kyr z-score")
  abline(h = 0, col = "grey75", lty = 3)
  abline(v = b_t[c("flag", "sst", "Orcadia")], lty = 3, col = "grey45")
  abline(v = b_t[["AFB"]], col = afb_col, lwd = 1.2)
  lines(t1_s6, f4_dlr_s6, col = cOrg, lwd = 1.8, lty = 2)
  panel_lab("D", line = 0.25, adj = 0)
  # Row 6: Dedicated outside legend below Panel D
  par(mar = c(0, 0.2, 0, 0.2)); plot.new()
  legend("center", c("405-kyr \u221aU (anoxia)", "405-kyr \u0394log R (U-free)", "Achanarras fish bed (AFB)"),
         col = c(cRed, cOrg, afb_col), lwd = c(2.0, 2.0, 1.5), lty = c(1, 2, 1), bty = "n", horiz = TRUE,
         cex = 0.80, x.intersp = 0.50, seg.len = 1.6)
}, w = 7.4)

# Supplementary Fig. 11: accessory proxies with ~100-kyr and 405-kyr filters (outside top legend) ####
make_si_figure("FigS11_proxies_time", 7.4, function() {
  layout(matrix(1:5, ncol = 1), heights = c(0.24, 1, 1, 1, 1))
  set_par(oma = c(2.6, 0, 0.2, 0))
  par(mar = c(0, 3.8, 0.1, 0.8))
  plot.new()
  legend("center", c("tuned series", "~100-kyr ecc.", "405-kyr ecc."),
      col = c("grey65", cc[["e100"]], cc[["e405"]]), lwd = c(0.9, 1.3, 1.8), bty = "n", horiz = TRUE, cex = 0.96)
  bnd <- b_t[c("flag", "sst", "Orcadia")]
  p_list <- list(list(F = FU, lab = "\u221aU", L = "A"),
      list(F = FGR, lab = "\u221aGR", L = "B"),
      list(F = FUT, lab = "U/Th", L = "C"),
      list(F = FTK, lab = "Th/K", L = "D"))
  for (k in seq_along(p_list)) {
    p <- p_list[[k]]
    x <- p$F$x
    m <- mean(x[, 2])
    last <- k == 4
    par(mar = c(if (last) { 0.6 } else { 0.35 }, 3.8, 1.25, 0.8))
    plot(x, type = "l", col = "grey65", lwd = 0.35, xaxs = "i", xaxt = if (last) { "s" } else { "n" }, xlab = "",
        ylab = p$lab)
    abline(v = bnd, lty = 3, col = "grey45")
    abline(v = b_t[["AFB"]], col = afb_col, lwd = 1)
    lines(p$F$f100[, 1], m + p$F$f100[, 2], col = cc[["e100"]], lwd = 0.85)
    lines(p$F$f405[, 1], m + p$F$f405[, 2], col = cc[["e405"]], lwd = 1.5)
    panel_lab(p$L, line = 0.2, adj = 0)
  }
  mtext("Time (kyr, floating; 0 = top of record)", side = 1, line = 1.6, outer = TRUE, cex = 0.94)
})

# Precompute 405-kyr lag-1 & rate filters once outside draw() for SI Fig. 12 ####
f405_lr_s12 <- tn_si_ml(cbind(g1, l_r), 305, 505)[, 2]
f405_sr_s12 <- tn_si_ml(cbind(g1, s_r), 305, 505)[, 2]

# Supplementary Fig. 12: null-model tests of lag-1 and DYNOT noise (consistent A-D headers & outside legends) ####
make_si_figure("FigS12_lag1_dynot", 8.8, function() {
  layout(matrix(1:8, ncol = 1), heights = c(0.24, 1, 0.24, 1, 0.24, 1, 0.24, 1.05))
  set_par(oma = c(2.6, 0, 0.1, 0.5), mgp = c(2.7, 0.42, 0), cex.axis = 0.92, cex.lab = 0.96)

  par(mar = c(0.05, 4.6, 0.30, 3.2)); plot.new()
  text(0, 0.35, "A", font = 2, cex = 1.18, adj = c(0, 0.5), col = ink)
  legend("right", "405-kyr ridge sedimentation rate", col = ink, lwd = 1.4, bty = "n", horiz = TRUE, cex = 0.88)

  par(mar = c(0.45, 4.6, 0.1, 3.2))
  plot(g1, s_r, type = "s", lwd = 1.3, xaxt = "n", xlab = "", ylab = "Rate (cm/kyr)", xaxs = "i")

  # Dedicated header + outside legend strip for Panel B
  par(mar = c(0.05, 4.6, 0.35, 3.2)); plot.new()
  text(0, 0.35, "B", font = 2, cex = 1.18, adj = c(0, 0.5), col = ink)
  legend("right", c("tuned \u221aU", "depth-noise null"),
      col = c(ink, "grey55"), lwd = 1.6, bty = "n", horiz = TRUE, cex = 0.88)

  par(mar = c(0.45, 4.6, 0.1, 3.2))
  plot(g1, l_r, type = "l", lwd = 1.0, xaxt = "n", xlab = "", ylab = "Lag-1", ylim = range(c(l_r, l_n)), xaxs = "i")
  lines(g1, l_n, col = "grey55", lwd = 1.0)

  # Dedicated header + outside legend strip for Panel C
  par(mar = c(0.05, 4.6, 0.35, 3.2)); plot.new()
  text(0, 0.35, "C", font = 2, cex = 1.18, adj = c(0, 0.5), col = ink)
  legend("right", c("405-kyr lag-1 (left)", "inverted 405-kyr sed. rate (right)"),
      col = c(ink, "grey55"), lwd = 1.6, bty = "n", horiz = TRUE, cex = 0.80, x.intersp = 0.45, seg.len = 1.4)

  par(mar = c(0.45, 4.6, 0.1, 3.2))
  plot(g1, f405_lr_s12, type = "l", lwd = 1.2, xaxt = "n", xlab = "", ylab = "405-kyr lag-1", xaxs = "i")
  par(new = TRUE)
  plot(g1, -f405_sr_s12, type = "l", col = "grey55", lwd = 1.2, axes = FALSE, xlab = "", ylab = "", xaxs = "i")
  axis(4, col = "grey55", col.axis = "grey45")
  mtext("Inv. 405-kyr rate", side = 4, line = 2.0, cex = 0.78, col = "grey45", las = 0)

  # Dedicated header + outside legend strip for Panel D
  par(mar = c(0.05, 4.6, 0.35, 3.2)); plot.new()
  text(0, 0.35, "D", font = 2, cex = 1.18, adj = c(0, 0.5), col = ink)
  legend("right", c("observed", "null mean", "95% null", ">95%", "<5%"),
      col = c(ink, "grey40", "grey85", adjustcolor("darkorange", 0.75), adjustcolor("steelblue", 0.65)),
      lwd = c(1.5, 1.2, 7, 7, 7), lty = c(1, 2, 1, 1, 1), bty = "n", horiz = TRUE,
      cex = 0.76, x.intersp = 0.42, seg.len = 1.3)

  par(mar = c(0.6, 4.6, 0.1, 3.2))
  lo <- dyn_null[, 3]; hi <- dyn_null[, 4]; v <- dyn_real
  plot(dyn_grid, v, type = "n", ylim = range(c(v, lo, hi)), xlab = "", ylab = "DYNOT noise", xaxs = "i")
  polygon(c(dyn_grid, rev(dyn_grid)), c(lo, rev(hi)), col = "grey85", border = NA)
  polygon(c(dyn_grid, rev(dyn_grid)), c(hi, rev(pmax(v, hi))), col = adjustcolor("darkorange", 0.75), border = NA)
  polygon(c(dyn_grid, rev(dyn_grid)), c(lo, rev(pmin(v, lo))), col = adjustcolor("steelblue", 0.65), border = NA)
  lines(dyn_grid, dyn_null[, 2], col = "grey40", lty = 2, lwd = 0.9)
  lines(dyn_grid, v, lwd = 1.1)
  abline(v = b_t[c("flag", "sst", "Orcadia", "AFB")], lty = 3, col = "grey45")
  mtext("Time (kyr, floating)", side = 1, line = 1.6, cex = 0.94, outer = TRUE)
})

# Precompute 7-log stage-by-stage wavelet power (Morlet omega_0 = 8) once outside draw() for SI Fig. 14 ####
zfun_si <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
s1_s14 <- D_si[D_si$z > z_kac & !D_si$wash & !D_si$ngt_bad, ]
s3_s14 <- D_si[D_si$z > tops_d["Eday_flag"] & D_si$z <= tops_d["Eday_sst"] & !D_si$wash & !D_si$ngt_bad, ]
t1_s14 <- seq(0, floor(max(D_si$t)), by = 1)
bar_logs_s14 <- c("U", "dlr_dt", "K", "CGR", "DT_dt", "RHOB_dt", "PEF")
stg_t_s14 <- list("Stage 1\n(anoxic Orc.)"    = c(t_kac, max(t1_s14)),
                  "Stage 2\n(shoaling Orc.)"  = c(b_t[["Orcadia"]], t_kac),
                  "Stage 3b\n(Eday Flagstone)" = c(b_t[["flag"]], b_t[["sst"]]),
                  "Stage 3c\n(Eday Marl)"      = c(0, b_t[["flag"]]))
P_prec_s14 <- matrix(NA_real_, length(bar_logs_s14), length(stg_t_s14),
                     dimnames = list(bar_logs_s14, names(stg_t_s14)))
P_405_s14  <- P_prec_s14
pad_logs_s14 <- c("dlr_dt", "DT_dt", "RHOB_dt", "PEF")
for (nm in bar_logs_s14) {
  sel <- if (nm %in% pad_logs_s14) (!D_si$wash & is.finite(D_si[[nm]])) else is.finite(D_si[[nm]])
  y <- approx(D_si$t[sel], D_si[[nm]][sel], t1_s14, rule = 2)$y
  x2 <- cbind(t1_s14, zfun_si(y))[seq(1, length(t1_s14), by = 2), ]
  wt <- q_si(analyze_wavelet(x2, lowerPeriod = 10, upperPeriod = 700, omega_nr = 8, verbose = FALSE))
  bp_p <- colMeans(wt$Power[wt$Period >= 15 & wt$Period <= 23, , drop = FALSE])
  bp_4 <- colMeans(wt$Power[wt$Period >= 305 & wt$Period <= 505, , drop = FALSE])
  for (sn in names(stg_t_s14)) {
    ii <- wt$x >= stg_t_s14[[sn]][1] & wt$x <= stg_t_s14[[sn]][2]
    P_prec_s14[nm, sn] <- mean(bp_p[ii]) / mean(bp_p)
    P_405_s14[nm, sn]  <- mean(bp_4[ii]) / mean(bp_4)
  }
}

# Supplementary Fig. 14: Stage 1 vs 3b compaction-adjusted boxplots & full 7-log stage power ####
make_si_figure("FigS14_stage_regimes_power", 9.0, function() {
  s1 <- s1_s14; s3 <- s3_s14; P_prec <- P_prec_s14; P_405 <- P_405_s14
  m <- rbind(c(1, 2, 3, 4, 5), rep(6, 5), rep(7, 5), rep(8, 5), rep(9, 5))
  layout(m, heights = c(1.02, 0.16, 1.12, 1.12, 0.18))
  set_par(oma = c(0, 0.65, 0.3, 0.15), mgp = c(1.85, 0.40, 0), cex.axis = 0.86, cex.lab = 0.88)

  cS1 <- "#4d4d4d"; cS3 <- "#8c6bb1"
  bx_specs <- list(
    list(v = "DT_dt",   yl = "DT (\u00b5s/ft)\n(detrended)",  lim = c(50, 74),    at = c(50, 60, 70)),
    list(v = "CGR",     yl = "CGR\n(API)",                    lim = c(48, 122),   at = c(60, 90, 120)),
    list(v = "RHOB_dt", yl = "RHOB (g/cm\u00b3)\n(detrended)",lim = c(2.58, 2.84),at = c(2.6, 2.7, 2.8)),
    list(v = "dlr_dt",  yl = "\u0394log R\n(detrended)",      lim = c(-0.2, 1.55),at = c(0, 0.5, 1.0, 1.5)),
    list(v = "Uppm",    yl = "Uranium\n(ppm)",                lim = c(0, 14),     at = c(0, 5, 10))
  )
  for (j in seq_along(bx_specs)) {
    sp <- bx_specs[[j]]
    par(mar = c(2.1, 4.1, 2.7, 0.35))
    v1 <- s1[[sp$v]]; v3 <- s3[[sp$v]]
    boxplot(list(v1, v3), col = c(adjustcolor(cS1, 0.72), adjustcolor(cS3, 0.78)),
            border = c(cS1, "#54278f"), outline = FALSE, ylim = sp$lim, yaxt = "n", xaxt = "n",
            ylab = sp$yl, cex.axis = 0.84, cex.lab = 0.86)
    axis(1, at = 1:2, labels = FALSE)
    mtext(c("S1", "S3b"), side = 1, at = c(1, 2), line = 0.50, cex = 0.78, col = ink)
    axis(2, at = sp$at, cex.axis = 0.84)
    m1 <- median(v1, na.rm = TRUE); m3 <- median(v3, na.rm = TRUE)
    fmt_m <- if (sp$v == "RHOB_dt") "%.3f" else if (sp$v == "dlr_dt" || sp$v == "Uppm") "%.2f" else "%.1f"
    mtext(sprintf("%s vs %s", sprintf(fmt_m, m1), sprintf(fmt_m, m3)), side = 3, line = 0.20, cex = 0.78, col = ink)
    if (j == 1) {
      mtext("A   Stage 1 (anoxic Orcadia) vs Stage 3b (Eday Flagstone), excluding washouts",
            side = 3, adj = 0, line = 1.45, font = 2, cex = 0.86, col = ink, xpd = NA)
    }
  }
  par(mar = c(0, 0.2, 0, 0.2)); plot.new()
  legend("center", c(sprintf("Stage 1: basal/anoxic Orcadia (>3191 m, n = %d)", nrow(s1)),
                     sprintf("Stage 3b: Eday Flagstone / Taghanic (n = %d)", nrow(s3))),
         fill = c(adjustcolor(cS1, 0.72), adjustcolor(cS3, 0.78)), border = c(cS1, "#54278f"),
         bty = "n", horiz = TRUE, cex = 0.88)

  bcols <- c("#b2182b", "#d95f02", "#1b7837", "#74c476", "#6baed6", "#2166ac", "#636363")
  blabs <- c("\u221aU (anoxia)", "\u0394log R (organic)", "K (illite/clay)", "CGR (detrital)",
             "DT (sonic)", "RHOB (density)", "PEF (carbonate)")
  draw_full_bars <- function(M, lab, ttl, ymax) {
    par(mar = c(3.2, 4.2, 2.0, 0.8))
    bp <- barplot(M, beside = TRUE, space = c(0.16, 1.3), col = bcols, border = "white", ylim = c(0, ymax),
                  ylab = "Relative power\n(1.0 = well mean)", cex.names = 0.90, cex.axis = 0.90, mgp = c(2.2, 0.85, 0))
    abline(h = 1, lty = 2, col = "grey40", lwd = 1.0)
    rect(mean(c(bp[7, 1], bp[1, 2])), 0.03, mean(c(bp[7, 2], bp[1, 3])), ymax * 0.96,
         border = "#1b7837", lty = 2, lwd = 1.1, col = adjustcolor("#1b7837", 0.06))
    yv <- as.numeric(M) + ymax * 0.036
    yv <- ifelse(abs(yv - 1.0) < ymax * 0.035, 1.0 + ymax * 0.040, yv)
    text(as.numeric(bp), yv, sprintf("%.2f", as.numeric(M)), cex = 0.56, col = ink)
    mtext(paste0(lab, "   ", ttl), side = 3, adj = 0, line = 0.35, font = 2, cex = 0.94, col = ink)
  }
  draw_full_bars(P_prec, "B", "Precession-band power (15-23 kyr, Morlet \u03c90 = 8) across raw logs by stage", 3.65)
  draw_full_bars(P_405,  "C", "405-kyr eccentricity power (305-505 kyr, Morlet \u03c90 = 8) across raw logs by stage", 5.85)

  par(mar = c(0, 0.2, 0, 0.2)); plot.new()
  legend("center", blabs, fill = bcols, border = NA, bty = "n", ncol = 4, cex = 0.88)
}, w = 7.4)

# Shared electrofacies + multi-order INPEFA objects (single source of truth in R/figure_helpers.R) ####
FI_obj <- build_facies_inpefa_obj(D_si, am, z_s12 = z_kac)
fac_col_si <- fac_col
fac_lab_si <- fac_lab_full

# Precompute SI Fig. 13 unwrapped phases once outside draw() ####
D_s13 <- FI_obj$D
t1_s13 <- seq(0, floor(max(D_s13$t)), by = 1)
mk1_s13 <- function(v) { sel <- is.finite(v); cbind(t1_s13, approx(D_s13$t[sel], v[sel], t1_s13, rule = 2)$y) }
u405_s13 <- tn_si_ml(mk1_s13(D_s13$U), 305, 505)
uprc_s13 <- tn_si_ml(mk1_s13(D_s13$U), 15, 23, roll = 10^6, xmax = 1/10)
ph_unwrap_s13 <- function(tser, vser) {
  okp <- is.finite(vser); tser <- tser[okp]; vser <- vser[okp]
  ex <- which(diff(sign(diff(vser))) != 0) + 1
  et <- tser[ex]; ev <- ifelse(diff(sign(diff(vser)))[ex - 1] < 0, 0, 180)
  oo <- order(-et); et <- et[oo]; ev <- ev[oo]
  cu <- ev[1]; for (k in 2:length(ev)) cu[k] <- cu[k - 1] + ifelse(ev[k] == ev[k - 1], 360, 180)
  function(t) approx(-et, cu, -t)$y
}
cu4_s13  <- ph_unwrap_s13(u405_s13[, 1], u405_s13[, 2])(D_s13$t)
cyc4_s13 <- floor(cu4_s13 / 360)
ph4_s13  <- cu4_s13 %% 360
ph2_s13  <- ph_unwrap_s13(uprc_s13[, 1], uprc_s13[, 2])(D_s13$t) %% 360

# Supplementary Fig. 13: Clean data-bound 30-deg phase stacks (A-B: 405-kyr vs ~20-kyr logs; C: 405-kyr electrofacies per stage) ####
make_si_figure("FigS13_water_balance_stacks", 9.1, function() {
  D <- D_s13; cyc4 <- cyc4_s13; ph4 <- ph4_s13; ph2 <- ph2_s13; zfun <- zfun_si
  in_all <- D$t >= 250 & D$t <= max(D$t) - 250 & !D$wash & !D$ngt_bad & is.finite(ph4)

  bins <- seq(0, 360, by = 30); mids <- bins[-1] - 15
  g360 <- seq(0, 360, by = 2)

  pspecs <- list(
    list(v = "U",       lab = "\u221aU (anoxia)",     col = "#b2182b", col_neg = "#f4c2c2"),
    list(v = "RHOB_dt", lab = "RHOB (density)",       col = "#2166ac", col_neg = "#bdd7e7"),
    list(v = "Th",      lab = "Th (immobile clay)",   col = "#6a51a3", col_neg = "#d9d0eb"),
    list(v = "K",       lab = "K (mobile / illite)",  col = "#1b7837", col_neg = "#c7e9c0")
  )
  fcols <- fac_col_si
  ord_bar <- c(6, 5, 4, 3, 2, 1)

  m_lay <- rbind(
    c(1, 1, 1, 2, 2, 2),
    c(3, 3, 3, 4, 4, 4),
    c(5, 5, 5, 6, 6, 6),
    c(7, 7, 7, 8, 8, 8),
    rep(9, 6),
    c(10, 10, 11, 11, 12, 12),
    rep(13, 6)
  )
  layout(m_lay, heights = c(1.0, 1.0, 1.0, 1.24, 0.30, 1.50, 0.40))
  set_par(mgp = c(2.05, 0.42, 0), cex.axis = 0.86, cex.lab = 0.90)

  draw_bar_panel <- function(ph_v, y_v, sp, is_left, is_top, is_bot, yl) {
    bm <- as.numeric(tapply(y_v, cut(ph_v, bins, include.lowest = TRUE), mean, na.rm = TRUE))
    rad <- mids * pi / 180
    fit <- lm(bm ~ cos(rad) + sin(rad))
    cf <- coef(fit)
    yhat <- cf[1] + cf[2] * cos(g360 * pi / 180) + cf[3] * sin(g360 * pi / 180)

    par(mar = c(if (is_bot) 3.3 else 0.35, if (is_left) 4.6 else 3.0, if (is_top) 2.1 else 0.28, if (is_left) 0.7 else 1.2))
    plot(NA, xlim = c(0, 360), ylim = yl, xaxs = "i", xaxt = "n", xlab = "",
         ylab = if (is_left) paste0(sp$lab, "\n(z-score)") else "")
    rect(120, -10, 240, 10, col = adjustcolor("#f3d77a", 0.24), border = NA)
    abline(v = 180, col = "grey65", lty = 2, lwd = 0.75)
    bcol <- ifelse(bm >= 0, adjustcolor(sp$col, 0.78), sp$col_neg)
    rect(bins[-13] + 2.5, 0, bins[-1] - 2.5, bm, col = bcol, border = sp$col, lwd = 0.7)
    abline(h = 0, col = "grey25", lwd = 0.85)
    lines(g360, yhat, col = "grey10", lwd = 1.65)
    if (is_top) {
      mtext(if (is_left) "A   405-kyr eccentricity" else "B   ~20-kyr precession",
            side = 3, adj = 0, line = 0.45, font = 2, cex = 0.94, col = ink)
    }
    if (is_bot) {
      axis(1, at = seq(0, 360, 90),
           labels = c("0\u00b0\n(max)", "90\u00b0\n(fall)", "180\u00b0\n(min)", "270\u00b0\n(rise)", "360\u00b0\n(max)"),
           padj = 0.55)
      mtext(if (is_left) "405-kyr phase (0\u00b0 = anoxia max)" else "Precession phase (0\u00b0 = anoxia max)",
            side = 1, line = 2.35, cex = 0.88)
    }
    box()
  }

  for (r in seq_along(pspecs)) {
    sp <- pspecs[[r]]
    zv <- zfun(D[[sp$v]][in_all])
    c_means <- ave(zv, cyc4[in_all], FUN = function(x) mean(x, na.rm = TRUE))
    zv_c <- zv - c_means
    yl4 <- if (sp$v == "U") c(-0.75, 1.05) else c(-0.48, 0.48)
    yl2 <- c(-0.26, 0.30)
    draw_bar_panel(ph4[in_all], zv_c, sp, TRUE,  r == 1, r == 4, yl4)
    draw_bar_panel(ph2[in_all], zv,   sp, FALSE, r == 1, r == 4, yl2)
  }

  par(mar = c(0.15, 0.2, 0.15, 0.2)); plot.new()
  legend("center",
         c("30\u00b0 bin mean > 0", "30\u00b0 bin mean < 0", "arid (120\u00b0-240\u00b0)", "1st-harmonic fit"),
         pch = c(22, 22, 22, NA), pt.bg = c("grey42", "grey86", adjustcolor("#f3d77a", 0.55), NA),
         col = c("grey20", "grey45", NA, "grey10"), pt.cex = c(1.38, 1.38, 1.38, NA),
         lwd = c(NA, NA, NA, 1.65), lty = c(NA, NA, NA, 1),
         horiz = TRUE, bty = "n", cex = 0.78, x.intersp = 0.65, seg.len = 1.4, xpd = NA)

  stg_defs <- list(
    list(nm = "Stage 1: anoxic (5.8 cyc)",   mask = D$z > z_kac & !D$wash & !is.na(D$fac) & is.finite(ph4)),
    list(nm = "Stage 2: shoaling (3.5 cyc)", mask = D$z >= tops_d["Orcadia"] & D$z <= z_kac & !D$wash & !is.na(D$fac) & is.finite(ph4)),
    list(nm = "Stage 3: Eday Gp (3.9 cyc)",  mask = D$z < tops_d["Orcadia"] & !D$wash & !is.na(D$fac) & is.finite(ph4))
  )
  bins_s <- seq(0, 360, by = 45)
  for (j in seq_along(stg_defs)) {
    sd_i <- stg_defs[[j]]
    m <- sd_i$mask
    tb <- table(cut(ph4[m], bins_s, include.lowest = TRUE), factor(D$fac[m], 1:6))
    rs <- rowSums(tb)
    M <- 100 * prop.table(tb, 1)[, ord_bar]
    M[!is.finite(M)] <- 0
    cumf <- t(apply(M, 1, cumsum))
    lof <- cbind(0, cumf[, -6])
    par(mar = c(3.2, if (j == 1) 4.6 else 1.4, 2.7, if (j == 3) 1.2 else 0.6))
    plot(NA, xlim = c(0, 360), ylim = c(0, 100), xaxs = "i", yaxs = "i", xaxt = "n",
         yaxt = if (j == 1) "s" else "n", xlab = "",
         ylab = if (j == 1) "Electrofacies\n(%)" else "")
    for (k in 1:6) {
      has_d <- rs > 0
      if (any(has_d)) {
        rect(bins_s[-length(bins_s)][has_d], lof[has_d, k], bins_s[-1][has_d], cumf[has_d, k],
             col = fcols[ord_bar[k]], border = "white", lwd = 0.5)
      }
    }
    abline(v = 180, col = "white", lty = 2, lwd = 1.0)
    axis(1, at = seq(0, 360, 90), labels = c("0\u00b0", "90\u00b0", "180\u00b0", "270\u00b0", "360\u00b0"),
         cex.axis = 0.78, gap.axis = 0)
    mtext("405-kyr phase", side = 1, line = 1.85, cex = 0.84)
    mtext(sd_i$nm, side = 3, line = 0.25, cex = 0.82, font = 2, col = ink)
    if (j == 1) {
      mtext("C   405-kyr electrofacies across all three evolutionary stages", side = 3, adj = 0, line = 1.35, font = 2, cex = 0.94, col = ink, xpd = NA)
    }
    box()
  }

  # Row 7: F1-F5 electrofacies legend (objective log-response names, 2 clean rows)
  par(mar = c(0, 0.2, 0, 0.2)); plot.new()
  legend("center", rev(fac_lab_si),
         pch = 22, pt.bg = fcols[ord_bar], col = "grey30", pt.cex = 1.45,
         ncol = 3, bty = "n", cex = 0.80, xpd = NA)
}, w = 7.4)

# Shared house-style 4-row stratigraphic header strip (delegates to shared strat_panel4 in figure_helpers.R!)
draw_strat_hdr_si <- function(xlim, panel_lab_txt, t_s12, mar_l = 5.6, mar_r = 1.0, ttl_cex = 0.88) {
  par(mar = c(0.12, mar_l, 1.55, mar_r))
  strat_panel4(b_t, xlim = xlim, x_s12 = t_s12, labels = TRUE, afb = TRUE,
               lab_cex = 0.74, s1_lab = "Stage 1 (anoxic)", box_cex = 0.68)
  mtext(panel_lab_txt, side = 3, adj = 0, line = 0.45, font = 2, cex = ttl_cex, col = ink)
}

# Supplementary Fig. 15: Electrofacies astronomical stacking & temporal stratigraphy ####
make_si_figure("FigS15_electrofacies_stratigraphy", 8.2, function() {
  D <- FI_obj$D; t1 <- FI_obj$t1; t_s12 <- FI_obj$t_s12
  layout(matrix(c(1, 2, 3, 3, 4, 4, 5, 5), nrow = 4, byrow = TRUE),
         heights = c(1.05, 0.22, 0.62, 1.62))
  set_par(mgp = c(2.15, 0.42, 0), cex.axis = 0.90, cex.lab = 0.94)

  fcols <- fac_col_si # F1..F6
  ord_bar <- c(6, 5, 4, 3, 2, 1)
  fcols_stk <- fcols[ord_bar]
  draw_fac_stack <- function(M, lab, ttl, cv_res, show_y = TRUE) {
    par(mar = c(3.2, if (show_y) 4.4 else 2.2, 1.9, 0.9))
    bp <- barplot(t(M[, ord_bar]), col = fcols_stk, border = "white", space = 0.05,
                  ylim = c(0, 100), xaxt = "n", yaxt = if (show_y) "s" else "n",
                  ylab = if (show_y) "Electrofacies share (%)" else "")
    x0 <- bp[1] - 0.525; x1 <- bp[length(bp)] + 0.525
    xt <- seq(x0, x1, length.out = 5)
    axis(1, at = xt, labels = c("0\u00b0\n(max)", "90\u00b0\n(fall)", "180\u00b0\n(min)", "270\u00b0\n(rise)", "360\u00b0\n(max)"),
         padj = 0.55, cex.axis = 0.85)
    abline(v = xt[3], col = "white", lty = 2, lwd = 1.2)
    mtext("405-kyr phase (0\u00b0 = anoxia max)", side = 1, line = 2.35, cex = 0.88, col = ink)
    mtext(paste0(lab, "  ", ttl), side = 3, adj = 0, line = 0.35, font = 2, cex = 0.92, col = ink)
  }
  draw_fac_stack(FI_obj$fs_u, "A", "405-kyr \u221aU cycle", FI_obj$cv_u, TRUE)
  draw_fac_stack(FI_obj$fs_e, "B", "~100-kyr envelope", FI_obj$cv_e, FALSE)
  # Outside 5-facies legend (objective log-response names)
  par(mar = c(0.05, 0.2, 0.05, 0.2)); plot.new()
  legend("center", rev(fac_lab_si),
         fill = fcols_stk, border = "grey40", bty = "n", ncol = 3, cex = 0.82)

  # Full 4-row stratigraphic header strip + spacious Panel C
  fm_edges <- c(0, b_t[["flag"]], b_t[["sst"]], b_t[["Orcadia"]], t_s12, max(t1))
  draw_strat_hdr_si(c(0, max(t1)),
                    "C  Temporal electrofacies stratigraphy (bottom: 405-kyr cycle of E[F])",
                    t_s12 = t_s12, mar_l = 5.4, mar_r = 1.0, ttl_cex = 0.74)
  par(mar = c(3.4, 5.4, 0.14, 1.0))
  plot(NA, xlim = c(0, max(t1)), ylim = c(-25, 101), xaxs = "i", yaxs = "i", yaxt = "n",
       xlab = "Time (kyr, floating; 0 = top of record)", ylab = "Temporal facies share (%)")
  axis(2, at = c(0, 25, 50, 75, 100), labels = c("0", "25", "50", "75", "100"))
  cum_y <- matrix(0, nrow = length(FI_obj$tw_grid), ncol = 7)
  for (j in 1:6) {
    cum_y[, j + 1] <- cum_y[, j] + FI_obj$F_time[, ord_bar[j]]
  }
  for (j in 1:6) {
    polygon(c(FI_obj$tw_grid, rev(FI_obj$tw_grid)), c(cum_y[, j], rev(cum_y[, j + 1])),
            col = fcols_stk[j], border = NA)
  }
  D_ord <- D[order(D$t), ]
  dt_half <- pmin(c(diff(D_ord$t) / 2, 0.8), 4)
  ok_c <- !is.na(D_ord$fac_all)
  rect(D_ord$t[ok_c] - dt_half[ok_c], -23, D_ord$t[ok_c] + dt_half[ok_c], -3,
       col = fcols[D_ord$fac_all[ok_c]], border = NA)
  fe_sc <- -13 + 8.5 * (FI_obj$fexp_405[, 2] / max(abs(FI_obj$fexp_405[, 2]), na.rm = TRUE))
  lines(FI_obj$fexp_405[, 1], fe_sc, col = "white", lwd = 2.8)
  lines(FI_obj$fexp_405[, 1], fe_sc, col = "#b2182b", lwd = 1.4)
  abline(h = -1.5, col = "white", lwd = 2.0); abline(h = -1.5, col = "grey45", lwd = 0.75)
  segments(fm_edges[2:5], -25, fm_edges[2:5], 101, lty = 3, col = "white", lwd = 1.2)
  segments(b_t[["AFB"]], -25, b_t[["AFB"]], 101, col = afb_col, lwd = 1.6)
  box()
}, w = 7.4)

# Supplementary Fig. 16: Multi-order INPEFA reversal scan & sequence stratigraphy ####
make_si_figure("FigS16_inpefa_hierarchy", 9.3, function() {
  t1 <- FI_obj$t1; t2_bt <- FI_obj$t2_bt; t_s12 <- FI_obj$t_s12
  fm_edges <- c(0, b_t[["flag"]], b_t[["sst"]], b_t[["Orcadia"]], t_s12, max(t1))
  layout(matrix(1:5, ncol = 1), heights = c(1.25, 0.30, 0.64, 2.55, 0.36))
  set_par(mgp = c(2.15, 0.42, 0), cex.axis = 0.90, cex.lab = 0.94)

  # Panel A: Spacious INPEFA reversal-threshold scan with wide coloured order bands!
  par(mar = c(3.4, 5.6, 1.9, 1.0))
  plot(NA, xlim = range(FI_obj$rels), ylim = c(45, 2600), log = "y", xaxs = "i",
       xlab = "INPEFA reversal threshold (fraction of curve range)", ylab = "Median cycle duration (kyr)", yaxt = "n")
  axis(2, at = c(50, 100, 200, 405, 1000, 2400), labels = c("50", "100", "200", "405", "1000", "2400"))
  rect(0, 75,  1, 155,  col = adjustcolor("#d95f02", 0.21), border = NA)
  rect(0, 310, 1, 535,  col = adjustcolor("#2166ac", 0.21), border = NA)
  rect(0, 900, 1, 1700, col = adjustcolor("#4d4d4d", 0.20), border = NA)
  abline(h = c(100, 200, 405, 1200, 2400), lty = 3, col = c("#a63603", "grey55", "#08519c", "grey30", "grey55"))
  text(0.335, c(108, 210), c("5th-order (~100-kyr ecc.)", "~200-kyr ecc."),
       adj = c(1, 0.5), cex = 0.86, font = 2, col = c("#8c2d04", "grey35"))
  text(0.025, c(412, 1260), c("4th-order (405-kyr ecc.)", "3rd-order (~1.2 Myr / fm-scale)"),
       adj = c(0, 0.5), cex = 0.86, font = 2, col = c("#08519c", "grey20"))
  for (j in seq_along(FI_obj$scan_specs)) {
    sp <- FI_obj$scan_specs[[j]]
    lines(FI_obj$rels, FI_obj$scan_curves[[j]], col = sp$colr, lwd = sp$lwd, lty = sp$lty)
  }
  mtext("A  INPEFA reversal-threshold hierarchy scan",
        side = 3, adj = 0, line = 0.40, font = 2, cex = 0.90, col = ink)
  # Outside legend for Panel A
  par(mar = c(0.05, 0.2, 0.05, 0.2)); plot.new()
  legend("center", sapply(FI_obj$scan_specs, `[[`, "nm"),
         col = sapply(FI_obj$scan_specs, `[[`, "colr"), lwd = sapply(FI_obj$scan_specs, `[[`, "lwd"),
         lty = sapply(FI_obj$scan_specs, `[[`, "lty"), bty = "n", ncol = 3, cex = 0.84)

  # Full 4-row stratigraphic header strip + ultra-spacious Panel B (multi-order INPEFA sequence stratigraphy)
  draw_strat_hdr_si(c(0, max(t1)),
                    "B  Multi-order INPEFA sequence stratigraphy (uranium-free multi-log composite)",
                    t_s12 = t_s12, mar_l = 5.6)
  par(mar = c(3.4, 5.6, 0.14, 1.0))
  plot(NA, xlim = c(0, max(t1)), ylim = c(-0.08, 9.50), xaxs = "i", yaxs = "i", yaxt = "n",
       xlab = "Time (kyr, floating; 0 = top of record)", ylab = "")
  stc <- c(FSST = "#e8a33d", LST = "#f3d77a", TST = "#7fb07f", HST = "#5b8fc7")
  sfc <- c(SB = "#d23c3c", T = "#2a78d6", MFS = "#1f8a4c")

  sf4 <- FI_obj$tr4_ild$sf; sf4$t <- t2_bt[sf4$i]
  I4_sc <- 7.75 + 1.32 * (FI_obj$I4_ild / max(abs(FI_obj$I4_ild), na.rm = TRUE))
  abline(h = c(6.05, 4.95, 1.58), col = "grey60", lwd = 0.75)
  segments(sf4$t[sf4$s == "T"],   6.05, sf4$t[sf4$s == "T"],   9.50, col = sfc["T"],   lwd = 1.05, lty = 2)
  segments(sf4$t[sf4$s == "MFS"], 6.05, sf4$t[sf4$s == "MFS"], 9.50, col = sfc["MFS"], lwd = 1.15, lty = 3)
  lines(t2_bt, I4_sc, col = ink, lwd = 1.2)

  rle_tr <- rle(ifelse(is.na(FI_obj$tr4_ild$st), "NA", FI_obj$tr4_ild$st))
  ends_tr <- cumsum(rle_tr$lengths); starts_tr <- ends_tr - rle_tr$lengths + 1
  for (k in seq_along(rle_tr$values)) {
    vv <- rle_tr$values[k]
    if (vv %in% names(stc)) {
      t_a <- t2_bt[starts_tr[k]]; t_b <- t2_bt[ends_tr[k]]
      rect(min(t_a, t_b), 5.05, max(t_a, t_b), 5.95, col = stc[vv], border = NA)
    }
  }

  ext_z <- function(Z) {
    if (Z$i[1] > 1) Z <- rbind(data.frame(i = 1, type = ifelse(Z$type[1] == "max", "min", "max")), Z)
    if (tail(Z$i, 1) < length(t2_bt)) Z <- rbind(Z, data.frame(i = length(t2_bt), type = ifelse(tail(Z$type, 1) == "max", "min", "max")))
    Z
  }
  tri_h <- function(Z, y0, hh = 0.44) {
    for (k in seq_len(nrow(Z) - 1)) {
      tb <- t2_bt[Z$i[k]]; tt <- t2_bt[Z$i[k + 1]]
      if (Z$type[k] == "max") {
        polygon(c(tb, tt, tt), c(y0, y0 - hh, y0 + hh), col = adjustcolor("#e8a33d", 0.85), border = "white", lwd = 0.5)
      } else {
        polygon(c(tb, tb, tt), c(y0 - hh, y0 + hh, y0), col = adjustcolor("#5b8fc7", 0.85), border = "white", lwd = 0.5)
      }
    }
  }
  tri_h(ext_z(FI_obj$Z3), 4.35, hh = 0.44)
  tri_h(ext_z(FI_obj$Z4), 3.25, hh = 0.44)
  tri_h(ext_z(FI_obj$Z5), 2.15, hh = 0.44)

  lines(FI_obj$u405[, 1], 1.15 + 0.28 * (FI_obj$u405[, 2] / max(abs(FI_obj$u405[, 2]))), col = "#2a78d6", lwd = 1.7)
  lines(FI_obj$u100[, 1], 0.40 + 0.30 * (FI_obj$u100[, 2] / max(abs(FI_obj$u100[, 2]))), col = "#d95f02", lwd = 1.0)
  abline(h = c(0.40, 1.15), col = "grey82", lty = 3, lwd = 0.65)

  segments(sf4$t[sf4$s == "SB"], 0, sf4$t[sf4$s == "SB"], 9.50, col = adjustcolor(sfc["SB"], 0.85), lwd = 1.2)
  segments(fm_edges[2:5], 0, fm_edges[2:5], 9.50, lty = 3, col = "grey35", lwd = 0.90)
  segments(b_t[["AFB"]], 0, b_t[["AFB"]], 9.50, col = "#8b0000", lwd = 1.65, lty = 2)
  bg_text(b_t[["AFB"]] - 42, 9.05, "AFB", cex = 0.74, col = "#8b0000", adj = c(1, 0.5), font = 2,
          bg = adjustcolor("white", 0.90), pad_x = 0.4, pad_y = 0.25)

  ylabs_e <- c("INPEFA\n(U-free\ncomp.)", "Lacustrine\ntracts", "3rd order\n(>405 kyr)",
               "4th order\n(405 kyr)", "5th order\n(~100 kyr)", "405-kyr \u221aU", "~100-kyr \u221aU")
  yat_e   <- c(7.75, 5.50, 4.35, 3.25, 2.15, 1.15, 0.40)
  for (ii in seq_along(yat_e)) {
    mtext(ylabs_e[ii], side = 2, at = yat_e[ii], las = 1, line = 0.45, cex = 0.74, col = ink)
  }
  box()

  # Outside legend for Panel B
  par(mar = c(0.05, 0.2, 0.05, 0.2)); plot.new()
  legend("center",
         c("FSST (drying)", "LST (arid)", "TST (transg.)", "HST (wet)",
           "SB (drying onset)", "T (transg.)", "MFS (highstand)", "Drying limb",
           "Deepening limb", "405-kyr \u221aU", "~100-kyr \u221aU", "AFB"),
         col = c(stc["FSST"], stc["LST"], stc["TST"], stc["HST"],
                 sfc["SB"], sfc["T"], sfc["MFS"], "#e8a33d",
                 "#5b8fc7", "#2a78d6", "#d95f02", "#8b0000"),
         lwd = c(7, 7, 7, 7, 1.7, 1.6, 1.7, 7, 7, 1.9, 1.5, 1.7),
         lty = c(1, 1, 1, 1, 1, 2, 3, 1, 1, 1, 1, 2),
         bty = "n", ncol = 4, cex = 0.78, x.intersp = 0.60)
}, w = 7.4)

# Precompute well 11/25-2 ST1 405-kyr filters once outside draw() for SI Fig. 19 ####
w2_age_s19 <- function(z) approx(w2am$depth_md_m, w2am$time_kyr, z, rule = 2)$y
age_at_s19 <- function(zd) approx(am[, 1], am[, 4], zd, rule = 2)$y
t1_s19 <- am[, 4] - age_at_s19(tops_d["AFB"])
t2_s19 <- w2_age_s19(W2[, 1]) - w2_age_s19(w2_tops[["AFB"]])
u1_s19 <- linterp(cbind(t1_s19, zfun_si(URAN[, 2])), 1, genplot = FALSE, verbose = FALSE)
u2_s19 <- linterp(cbind(t2_s19, zfun_si(W2[, 2])), 1, genplot = FALSE, verbose = FALSE)
g1405_s19 <- q_si(taner(u1_s19, flow = 1 / 500, fhigh = 1 / 330, roll = 10^6, genplot = FALSE, verbose = FALSE))
g2405_s19 <- q_si(taner(u2_s19, flow = 1 / 500, fhigh = 1 / 330, roll = 10^6, genplot = FALSE, verbose = FALSE))

# Supplementary Fig. 19: marker-bed duration check with well 11/25-2 ST1 (dedicated outside legend strip) ####
make_si_figure("FigS19_well_11-25-2", 8.6, function() {
  w2_age_fn <- w2_age_s19; age_at_fn <- age_at_s19
  layout(matrix(1:5, 5), heights = c(0.85, 1.65, 0.24, 1.35, 1.2))
  set_par(mgp = c(1.9, 0.38, 0))
  xl2 <- range(W2[, 1])
  wb <- w2_tops[c("Ham", "Lath", "AFB")]
  par(mar = c(0.3, 3.8, 1.6, 4.4))
  plot(W2, type = "l", lwd = 0.4, col = data_col, xlim = xl2, xaxs = "i", xaxt = "n", xlab = "",
       ylab = expression(sqrt("GR") ~ "(" * sqrt("API") * ")"))
  rect(w2_tops[["AFB"]], -10, w2_tops[["AFB"]] + 12, 100, col = adjustcolor("#56b4e9", 0.3), border = NA)
  abline(v = wb, lty = 3, col = "grey40")
  at_sg <- (c(w2_tops[["Mey"]], wb) + c(wb, max(W2[, 1]))) / 2
  at_sg[3] <- at_sg[3] - 10
  mtext(c("Mey", "Ham-Scarfskerry", "Latheron", "Robbery Head-Lybster"), side = 3,
      at = at_sg, line = 0.15, cex = 0.78)
  panel_lab("A", line = 0.2, adj = 0)
  par(mar = c(3.2, 3.8, 0, 4.4))
  zl <- scalogram_v(w2_wt, xlab = "Measured depth (m), well 11/25-2 ST1", ylab = "Period (m)", at = c(2, 4, 8, 16, 32, 64,
      128, 256))
  abline(v = wb, lty = 3, col = "white")
  for (k in list(c(1, 1), c(100 / 405, 2), c(19.8 / 405, 2))) {
    lines(w2am$depth_md_m, log2(w2am$period_405_m * k[1]), col = "white", lty = k[2],
        lwd = if (k[1] == 1) { 2 } else { 1.2 })
  }
  cbar_right(zl)
  par(mar = c(0.05, 3.8, 0.30, 0.8)); plot.new()
  text(0, 0.35, "B", font = 2, cex = 1.18, adj = c(0, 0.5), col = ink)
  legend("right", c("12/13-1 \u221aU and 405-kyr ecc.", "11/25-2 ST1 \u221aGR and 405-kyr ecc."),
      col = c(ink, cc["e405"]), lwd = 1.8, bty = "n", horiz = TRUE, cex = 0.90)
  par(mar = c(3.1, 3.8, 0.15, 0.8))
  plot(u1_s19, type = "l", lwd = 0.3, col = "grey60", xlim = c(-3600, 1800), ylim = c(-4, 12),
      xlab = "Time relative to AFB (kyr; negative = younger)", ylab = "Standardised", yaxt = "n")
  lines(u2_s19[, 1], u2_s19[, 2] + 6, lwd = 0.3, col = adjustcolor(cc["e405"], 0.55))
  lines(g1405_s19[, 1], g1405_s19[, 2], lwd = 1.6, col = ink)
  lines(g2405_s19[, 1], g2405_s19[, 2] + 6, lwd = 1.6, col = cc["e405"])
  abline(v = 0, col = afb_col, lwd = 1.2)
  abline(v = age_at_fn(tops_d["Orcadia"]) - age_at_fn(tops_d["AFB"]), lty = 2)
  abline(v = w2_age_fn(w2_tops[["Mey"]]) - w2_age_fn(w2_tops[["AFB"]]), lty = 2, col = cc["e405"])
  par(mar = c(3.1, 17, 1.3, 3.2))
  dd <- c(`Kelly (1992) reading, 12/13-1` = (tops_d[["AFB"]] - tops_d[["Orcadia"]]) / 38 * 100,
      `TimeOpt optimum, 12/13-1` = sm["T", "afb_orc"],
      `laminae-calibrated cycle count, 11/25-2 ST1` = 97 * 19.8,
      `tracked 405-kyr ridge, 11/25-2 ST1` = w2_dur[["afb_top"]],
      `final model, 12/13-1` = afb_orc_1213)
  cl <- c(rep("grey55", 2), "grey25", cc[["e405"]], ink)
  plot(dd / 1000, seq_along(dd), xlim = c(0, 4), ylim = c(0.5, length(dd) + 0.5), pch = c(1, 1, 2, 16, 16),
      col = cl, cex = 1.3, yaxt = "n", xlab = "Duration from AFB to top Orcadia Fm / Mey Subgroup (Myr)", ylab = "")
  w2sens_cur <- read.csv(file.path(data_dir, "well_11-25-2", "well_11-25-2ST1_sensitivity_NDR.csv"))
  w2_all_cur <- range(w2sens_cur$afb_top)
  segments(w2_all_cur[1] / 1000, 4, w2_all_cur[2] / 1000, 4, col = cc["e405"], lwd = 2.2)
  arrows(97 * 19.8 / 1000, 3, 3.85, 3, length = 0.06, col = "grey25", lty = 2)
  axis(2, at = seq_along(dd), labels = names(dd), las = 1, cex.axis = 0.86, tick = FALSE)
  panel_lab("C", line = 0.25, adj = 0)
})

# Supplementary Table 1: summary metrics of the nine age models (matches SI Table 1 numbering!) ####
lab_disp <- sm$label
lab_disp <- gsub("w0 = ", "\u03c90 = ", lab_disp)
lab_disp <- sub("power ridge \\(final\\)", "with condensed cycle (final)", lab_disp)
lab_disp <- sub(", manual( \\(previous\\))?$", ", without condensed cycle", lab_disp)
lab_disp <- sub(" \\(first track\\)", ", alternative path", lab_disp)
tb_am <- data.frame(
    `Age model` = lab_disp,
    `Total (kyr)` = r1d(sm$dur),
    `AFB-Marl (kyr)` = r1d(sm$afb_marl),
    `AFB-Orc. (kyr)` = r1d(sm$afb_orc),
    `P_k (19.5-23.5 kyr)` = sprintf("%.2f \u00b1 %.2f", sm$k, sm$k_sd),
    Peaks = paste0(sm$peaks, "/9"),
    `AM 405` = sprintf("%.2f", sm$am405),
    `AM 100` = sprintf("%.2f", sm$am100),
    check.names = FALSE
)
write.csv(tb_am, file.path(tab_dir, "TableS1_age_models.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# Supplementary Table 2: sedimentation rate, band-averaged power and DYNOT noise per interval (matches SI Table 2!) ####
tb_bp <- data.frame(
    Interval = c("Eday Marl Fm", "Eday Flagstone Fm", "Lower Eday Sandstone",
        "Stage 2: shoaling upper Orcadia (2972-3191 m)", "Stage 1: basal/anoxic Orcadia (>3191 m)"),
    `Rate (cm/kyr)` = sprintf("%.1f", sr_iv),
    `Prec.` = sprintf("%.2f", bp_tab[, "prec"]),
    `Obl.` = sprintf("%.2f", bp_tab[, "obl"]),
    `DYNOT` = sprintf("%.2f", dyn_tab[, "real"]),
    `Null mean` = sprintf("%.2f", dyn_tab[, "null"]),
    `>95% null (%)` = sprintf("%d", round(100 * dyn_tab[, "frac_above"])),
    `<5% null (%)` = sprintf("%d", round(100 * dyn_tab[, "frac_below"])),
    check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE
)
write.csv(tb_bp, file.path(tab_dir, "TableS2_band_power_dynot.csv"), row.names = FALSE, fileEncoding = "UTF-8")
