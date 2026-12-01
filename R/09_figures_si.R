# Supplementary Figures 2-5, 7-10, 12 and 13 and Supplementary Tables 1-2 of Arts et al. (well 12/13-1) ####
# Supplementary Figs 6 and 11 are drawn by R/08_figures_main.R; Supplementary Fig. 1 (well screening) is included
# as an image in figures/.
# Run from the repository root: Rscript R/09_figures_si.R
# Inputs: the figure-object cache (data_large/figure_objects.RData; run R/08_figures_main.R first to rebuild it when
# absent). Output: PNG (300 dpi) and LZW TIFF in figures/, tables as CSV in results/si_tables/. The figures carry
# Unicode symbols, so they are written with bitmap devices only.

source(file.path("R", "00_setup.R"))
suppressMessages({
  library(astrochron)
  library(WaverideR)
})
fig_cache <- file.path(large_dir, "figure_objects.RData")
need_file(fig_cache, paste("Download figure_objects.RData from the Zenodo data record (README.md)",
                            "or run R/08_figures_main.R."))
load(fig_cache)
tab_dir <- file.path(res_dir, "si_tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# Devices: 7.2-inch wide bitmaps, 12-pt base font, as rendered in the Supplementary material
make_si_figure <- function(name, h, draw, w = 7.2) {
  for (ext in c(".png", ".tif")) {
    f <- file.path(fig_dir, paste0(name, ext))
    if (file.exists(f) && !suppressWarnings(file.remove(f))) {
      stop(f, " is open in another program. Close it and run again.")
    }
    if (ext == ".png") {
      png(f, width = w, height = h, units = "in", res = 300, pointsize = 12, bg = "white")
    } else {
      tiff(f, width = w, height = h, units = "in", res = 300, pointsize = 12, compression = "lzw", bg = "white")
    }
    draw()
    invisible(dev.off())
  }
  cat("written:", name, "\n")
  invisible(name)
}

# Helper graphics of the Supplementary figures
cc <- c(e405 = "#2166ac", e100 = "#d6604d", obl = "#1b7837", prec = "#762a83", hprec = "#c51b7d", long = "#8c6d00")
ink <- "#1a1a1a"
ink2 <- "#5a5a5a"
data_col <- "grey58"
fm_names <- c("Eday Marl", "Eday Flagstone", "Eday Sandstone", "upper Orcadia", "lower Orcadia")
fm_col <- c("#1b9e77", "#2a78d6", "#e69f00", "#bdbdbd", "#4d4d4d")
pt_col <- setNames(fm_col, c("Eday Marl", "Eday Flag.", "Eday Sst.", "upper Orcadia", "lower Orcadia"))
afb_col <- "#d7191c"
r1d <- function(v) round(v, -1)
set_par <- function(...) par(las = 1, tcl = -0.22, mgp = c(1.7, 0.38, 0), cex.axis = 0.78,
    cex.lab = 0.84, lwd = 0.8, bty = "o", ...)
panel_lab <- function(l, line = 0.25, adj = 0) mtext(l, side = 3, adj = adj, line = line, font = 2, cex = 0.88)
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
}

# Supplementary Fig. 2: spectral gamma-ray cross-plots ####
make_si_figure("FigS02_crossplots", 7.0, function() {
  set.seed(1)
  layout(matrix(1:9, 3, byrow = TRUE))
  set_par(mar = c(3, 3.2, 1.1, 0.6))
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
    legend("topleft", sprintf("\u03c1 = %.2f", cor(L[[a[1]]], L[[a[2]]], method = "spearman", use = "pair")),
        bty = "n", cex = 0.72, inset = c(0.02, 0))
    panel_lab(LETTERS[j], adj = 0.96, line = -1.1)
  }
})

# Supplementary Fig. 3: lithology cross-plots ####
make_si_figure("FigS03_lithology", 3.4, function() {
  set.seed(1)
  layout(matrix(1:3, 1))
  set_par(mar = c(3.2, 3.4, 1.6, 0.6))
  ptc <- adjustcolor(pt_col[as.integer(L$unit)], 0.42)
  o <- sample(nrow(L))
  fld <- c(28, 12, 3.5, 2)
  plot(L$K[o], L$Th[o], pch = 16, cex = 0.25, col = ptc[o], xlim = c(0, 5), ylim = c(0, 20), xaxs = "i", yaxs = "i",
      xlab = "K (%)", ylab = "Th (ppm)")
  for (r in fld) {
    abline(0, r, lty = ifelse(r == 3.5, 1, 2), lwd = ifelse(r == 3.5, 1.4, 0.7), col = ink2)
  }
  mid_r <- c(sqrt(12 * 3.5), sqrt(3.5 * 2), 1.2)
  lab_r <- c("mixed-layer clay", "illite", "micas, feldspar")
  for (k in 1:3) {
    x0 <- min(4.9, 19.4 / mid_r[k])
    text(x0, mid_r[k] * x0, lab_r[k], cex = 0.55, col = ink2, adj = c(1, 0.5))
  }
  text(1.05, 19.4, "kaolinite", cex = 0.55, col = ink2, adj = c(1, 0.5))
  panel_lab("A")
  plot(L$NPHI[o], L$RHOB[o], pch = 16, cex = 0.25, col = ptc[o], xlim = c(-0.05, 0.35), ylim = c(3.0, 2.3),
      xlab = "Neutron porosity (v/v)",
      ylab = expression(rho[b] ~ "(g/cm"^3*")"))
  mx <- list(sandstone = c(-0.035, 2.65), limestone = c(0, 2.71), dolomite = c(0.02, 2.87))
  for (m in names(mx)) {
    p0 <- mx[[m]]
    segments(p0[1], p0[2], p0[1] + 0.4, p0[2] - 0.4 * (p0[2] - 1) / (1 - p0[1]), lty = 2, col = ink2, lwd = 0.7)
  }
  points(-0.002, 2.98, pch = 4, cex = 1, lwd = 1.5)
  text(-0.002, 2.98, "anhydrite", pos = 4, cex = 0.55)
  legend("bottomright", names(pt_col), pch = 16, col = pt_col, bty = "n", cex = 0.58)
  panel_lab("B")
  plot(L$Umaa[o], L$rhomaa[o], pch = 16, cex = 0.25, col = ptc[o], xlim = c(2, 17), ylim = c(3.05, 2.5),
      xlab = expression(U[maa] ~ "(barns/cm"^3*")"),
      ylab = expression(rho[maa] ~ "(g/cm"^3*")"))
  mn <- rbind(quartz = c(4.8, 2.65), calcite = c(13.8, 2.71), dolomite = c(9.0, 2.87), anhydrite = c(14.9, 2.98))
  polygon(mn[1:3, 1], mn[1:3, 2], border = ink2, lty = 2)
  points(mn, pch = 4, lwd = 1.5)
  text(mn, rownames(mn), pos = c(3, 3, 1, 1), cex = 0.58)
  panel_lab("C")
})

# Supplementary Fig. 4: multi-scale rolling-window correlation of square-root uranium ####
make_si_figure("FigS04_mrca", 8.5, function() {
  mlab_u <- c(sqrtGR = "\u221aGR", CGR = "CGR", sqrtU = "\u221aU", Th = "Th", K = "K", UTh = "U/Th", lnThK = "ln(Th/K)",
      RHOB = "RHOB", NPHI = "NPHI", PEF = "PEF", DT = "DT", logILD = "log ILD", SP = "SP")
  layout(rbind(c(1:6, 13), c(7:12, 13)), widths = c(rep(1, 6), 0.42))
  set_par(oma = c(0, 3.4, 0, 0))
  yl <- rev(range(mz))
  bnd <- b_d[c("flag", "sst", "Orcadia", "AFB")]
  mr_col <- colorRampPalette(c("#2b1cff", "#8f88ff", "white", "#ffc97a", "#ff9800"))(101)
  for (j in seq_along(mr_U)) {
    par(mar = c(2.8, 0.35, 2.0, 0.35))
    M <- mr_U[[j]]
    image(mr_win, mz[mr_sub], t(M), col = mr_col, zlim = c(-1, 1), ylim = yl, yaxs = "i", useRaster = TRUE,
        xlab = "Window (m)", ylab = "", yaxt = if (j %in% c(1, 7)) { "s" } else { "n" })
    contour(mr_win, mz[mr_sub], t(M), levels = 0, add = TRUE, drawlabels = FALSE, lwd = 0.5)
    abline(h = bnd, lty = 3, col = "grey30")
    mtext(paste("\u221aU vs", mlab_u[names(mr_U)[j]]), side = 3, line = 0.15, cex = 0.56)
    panel_lab(LETTERS[j], line = 0.85)
  }
  mtext("Depth (m)", side = 2, outer = TRUE, line = 2.2, cex = 0.75, las = 0)
  par(mar = c(26, 0.6, 22, 2.4))
  zz <- seq(-1, 1, length.out = 101)
  image(1, zz, matrix(zz, 1), col = mr_col, xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  axis(4, at = seq(-1, 1, 0.5))
  mtext("r", side = 3, line = 0.3, cex = 0.75)
})

# Supplementary Fig. 5: mean rolling-window correlation of all log pairs ####
make_si_figure("FigS05_mrca_matrix", 7.2, function() {
  mlab_u <- c(sqrtGR = "\u221aGR", CGR = "CGR", sqrtU = "\u221aU", Th = "Th", K = "K", UTh = "U/Th", lnThK = "ln(Th/K)",
      RHOB = "RHOB", NPHI = "NPHI", PEF = "PEF", DT = "DT", logILD = "log ILD", SP = "SP")
  mr_col <- colorRampPalette(c("#2b1cff", "#8f88ff", "white", "#ffc97a", "#ff9800"))(101)
  layout(matrix(c(1, 2, 5, 3, 4, 5), 2, byrow = TRUE), widths = c(1, 1, 0.16))
  set_par(mar = c(4.2, 4.2, 1.6, 0.4))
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
    axis(1, at = 1:m1, labels = mlab_u[nl[1:m1]], las = 2, cex.axis = 0.62, lwd = 0)
    axis(2, at = m1:1, labels = mlab_u[nl[2:np]], las = 1, cex.axis = 0.62, lwd = 0)
    ij <- which(!is.na(Rl), arr.ind = TRUE)
    text(ij[, 2], m1 + 1 - ij[, 1], sprintf("%.2f", Rl[ij]), cex = 0.5, col = ifelse(abs(Rl[ij]) > 0.6, "white", ink))
    mtext(sprintf("%g-m windows", w), side = 3, line = 0.2, cex = 0.72)
    panel_lab(LETTERS[match(w, c(1, 5, 20, 50))], line = 0.2)
  }
  par(mar = c(16, 0.4, 16, 2.4))
  zz <- seq(-1, 1, length.out = 101)
  image(1, zz, matrix(zz, 1), col = mr_col, xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  axis(4, at = seq(-1, 1, 0.5))
  mtext("r", side = 3, line = 0.3, cex = 0.72)
})

# Supplementary Fig. 7: square-root uranium in the floating time domain ####
make_si_figure("FigS07_cwt_sqrtU_time", 5.5, function() {
  layout(matrix(c(1, 0, 2, 3), 2, byrow = TRUE), widths = c(5, 1), heights = c(1, 3))
  set_par()
  bnd <- b_t[c("flag", "sst", "Orcadia", "AFB")]
  xl <- range(URAN_time_wt$x)
  par(mar = c(0, 3.4, 1.2, 0))
  plot(URAN_time, type = "l", lwd = 0.4, col = ink, xlim = xl, xaxs = "i", xaxt = "n", xlab = "", ylab = "\u221aU")
  abline(v = bnd, lty = 3, col = "grey45")
  mids <- (c(b_t["top"], bnd) + c(bnd, b_t["base"])) / 2
  mtext(c("Eday Marl", "Eday Flag.", "Eday Sst.", "upper Orcadia", "lower Orcadia"), side = 3, at = mids, line = 0.1,
      cex = 0.56)
  panel_lab("A", line = -1.1)
  par(mar = c(3, 3.4, 0, 0))
  scalogram_v(URAN_time_wt, xlab = "Time (kyr, floating; 0 = top of record)", ylab = "Period (kyr)", xlim = xl,
      at = c(4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048))
  abline(h = log2(ref_per), lty = 2, col = adjustcolor("white", 0.75), lwd = 0.7)
  abline(v = bnd, lty = 3, col = "white", lwd = 1.1)
  panel_lab("B", line = -1.1)
  par(mar = c(3, 0, 0, 2.2))
  plot(URAN_time_wt$Power.avg, log2(URAN_time_wt$Period), type = "l", yaxt = "n", xaxt = "n", xlab = "Mean power",
      ylab = "",
      ylim = range(log2(URAN_time_wt$Period)), yaxs = "i")
  axis(1, at = pretty(URAN_time_wt$Power.avg, 3)[-1])
  abline(h = log2(ref_per), lty = 2, col = "grey60", lwd = 0.6)
  axis(4, at = log2(ref_per), labels = ref_per, cex.axis = 0.56, tcl = -0.15, mgp = c(1, 0.2, 0))
  panel_lab("C", line = -1.1)
})

# Supplementary Fig. 8: wavelet spectra of the accessory proxies ####
make_si_figure("FigS08_cwt_accessory", 8.6, function() {
  wts <- list(A = FGR$x, B = FUT$x, C = FTK$x, D = linterp(Th_time, genplot = FALSE, verbose = FALSE),
      E = linterp(K_time, genplot = FALSE, verbose = FALSE))
  labs_w <- c(A = "\u221aGR", B = "U/Th", C = "Th/K", D = "Th", E = "K")
  layout(matrix(1:5, ncol = 1))
  set_par(oma = c(2.4, 0, 0, 0))
  for (nm in names(wts)) {
    w <- analyze_wavelet(wts[[nm]], lowerPeriod = 2, upperPeriod = 3000, omega_nr = 10, verbose = FALSE)
    par(mar = c(0.4, 3.4, 0.4, 0.8))
    scalogram_v(w, xlab = "", ylab = "Period (kyr)", xaxt = "n", at = c(4, 16, 64, 256, 1024))
    abline(h = log2(ref_per), lty = 2, col = adjustcolor("white", 0.65), lwd = 0.55)
    abline(v = b_t[c("flag", "sst", "Orcadia", "AFB")], lty = 3, col = "white", lwd = 1.1)
    legend("topleft", paste(nm, labs_w[nm]), bty = "o", bg = adjustcolor("white", 0.88), box.col = NA,
        text.font = 2, cex = 0.76, inset = 0.008)
  }
  axis(1)
  mtext("Time (kyr, floating)", side = 1, line = 1.6, cex = 0.75)
})

# Supplementary Fig. 9: accessory proxies with ~100-kyr and 405-kyr filters ####
make_si_figure("FigS09_proxies_time", 6.4, function() {
  layout(matrix(1:4, ncol = 1))
  set_par(oma = c(2.4, 0, 0.6, 0))
  bnd <- b_t[c("flag", "sst", "Orcadia")]
  p_list <- list(list(F = FU, lab = "\u221aU", L = "A"),
      list(F = FGR, lab = "\u221aGR", L = "B"),
      list(F = FUT, lab = "U/Th", L = "C"),
      list(F = FTK, lab = "Th/K", L = "D"))
  for (k in seq_along(p_list)) {
    p <- p_list[[k]]
    x <- p$F$x
    s <- sd(x[, 2])
    m <- mean(x[, 2])
    last <- k == 4
    par(mar = c(if (last) { 0.6 } else { 0.4 }, 3.6, 0.3, 0.8))
    plot(x, type = "l", col = "grey65", lwd = 0.35, xaxs = "i", xaxt = if (last) { "s" } else { "n" }, xlab = "",
        ylab = p$lab)
    abline(v = bnd, lty = 3, col = "grey45")
    abline(v = b_t[["AFB"]], col = afb_col, lwd = 1)
    lines(p$F$f100[, 1], m + p$F$f100[, 2] * s / sd(p$F$f100[, 2]) * 0.6, col = cc[["e100"]], lwd = 0.85)
    lines(p$F$f405[, 1], m + p$F$f405[, 2] * s / sd(p$F$f405[, 2]) * 0.6, col = cc[["e405"]], lwd = 1.5)
    panel_lab(p$L, line = -1.1, adj = 0.01)
    if (k == 1) {
      legend("topright", c("tuned series", "~100-kyr filter", "405-kyr filter"),
          col = c("grey65", cc[["e100"]], cc[["e405"]]), lwd = c(0.7, 1, 1.5), bty = "n", horiz = TRUE, cex = 0.72)
    }
  }
  mtext("Time (kyr, floating; 0 = top of record)", side = 1, line = 1.5, outer = TRUE, cex = 0.75)
})

# Supplementary Fig. 10: null-model tests of lag-1 autocorrelation and DYNOT noise ####
make_si_figure("FigS10_lag1_dynot", 6.8, function() {
  tn_si <- function(x, lo, hi) taner(x, flow = 1/hi, fhigh = 1/lo, roll = 10^10, xmax = 1/50, addmean = FALSE,
      genplot = FALSE, verbose = FALSE)
  f405g_si <- function(v) tn_si(cbind(g1, v), 305, 505)[, 2]
  layout(matrix(1:4, ncol = 1))
  set_par(oma = c(2.6, 0, 0, 0))
  par(mar = c(0.4, 3.6, 0.5, 0.8))
  plot(g1, s_r, type = "s", lwd = 1.2, xaxt = "n", xlab = "", ylab = "Rate (cm/kyr)", xaxs = "i")
  panel_lab("A", line = -1.1, adj = 0.01)
  plot(g1, l_r, type = "l", lwd = 1, xaxt = "n", xlab = "", ylab = "Lag-1", ylim = range(c(l_r, l_n)), xaxs = "i")
  lines(g1, l_n, col = "grey55", lwd = 1)
  legend("bottomleft", c(sprintf("tuned U (r with sed. rate = %.2f)", lag_cor[1]),
      sprintf("depth-noise null (r = %.2f)", lag_cor[2])),
      col = c(ink, "grey55"), lwd = 1, bty = "n", cex = 0.72)
  panel_lab("B", line = -1.1, adj = 0.01)
  plot(g1, f405g_si(l_r), type = "l", lwd = 1.2, xaxt = "n", xlab = "", ylab = "405-kyr comp.", xaxs = "i")
  par(new = TRUE)
  plot(g1, -f405g_si(s_r), type = "l", col = "grey55", lwd = 1.2, axes = FALSE, xlab = "", ylab = "", xaxs = "i")
  legend("bottomleft", sprintf("r = %.2f", lag_cor[4]), bty = "n", cex = 0.72)
  panel_lab("C", line = -1.1, adj = 0.01)
  lo <- dyn_null[, 3]
  hi <- dyn_null[, 4]
  v <- dyn_real
  plot(dyn_grid, v, type = "n", ylim = range(c(v, lo, hi)), xlab = "", ylab = "DYNOT noise", xaxs = "i")
  polygon(c(dyn_grid, rev(dyn_grid)), c(lo, rev(hi)), col = "grey85", border = NA)
  polygon(c(dyn_grid, rev(dyn_grid)), c(hi, rev(pmax(v, hi))), col = adjustcolor("darkorange", 0.75), border = NA)
  polygon(c(dyn_grid, rev(dyn_grid)), c(lo, rev(pmin(v, lo))), col = adjustcolor("steelblue", 0.65), border = NA)
  lines(dyn_grid, dyn_null[, 2], col = "grey40", lty = 2, lwd = 0.9)
  lines(dyn_grid, v, lwd = 1.1)
  abline(v = b_t[c("flag", "sst", "Orcadia", "AFB")], lty = 3, col = "grey45")
  panel_lab("D", line = -1.1, adj = 0.01)
  mtext("Time (kyr, floating)", side = 1, line = 1.6, cex = 0.75, outer = TRUE)
})

# Supplementary Fig. 12: comparison of nine age models ####
make_si_figure("FigS12_age_models", 7.0, function() {
  layout(rbind(c(1, 1, 1), c(2, 3, 4)), heights = c(1, 1.15), widths = c(1.52, 1, 1))
  set_par()
  cps_a <- list()
  for (id in ord_m) {
    if (id == "cons") {
      cps_a[[id]] <- am[, c(1, 4)]
    } else if (id == "T") {
      cps_a[[id]] <- cbind(URAN[, 1], (URAN[, 1] - URAN[1, 1]) * 100 / amt$sr_to)
    } else {
      cps_a[[id]] <- as.matrix(alt_m[[id]][, 1:2])
    }
  }
  col_m <- setNames(rep("grey60", length(ord_m)), ord_m)
  col_m[c("cons", "A", "T")] <- c(ink, cc[["e405"]], ink2)
  par(mar = c(3, 3.4, 1.2, 0.8))
  plot(NA, xlim = range(URAN[, 1]), ylim = c(0, max(sm$dur) * 1.04), xaxs = "i", xlab = "Depth (m)",
      ylab = "Time (kyr)")
  abline(v = b_d[c("flag", "sst", "Orcadia", "AFB")], lty = 3, col = "grey55")
  for (id in rev(ord_m)) {
    lines(cps_a[[id]], col = col_m[id], lwd = if (id == "cons") { 2 } else { 1 }, lty = if (id == "T") { 2 } else { 1 })
  }
  legend("topleft", c("final (power-following CWT ridge)", "minimal tuning, 60.75-243 m", "TimeOpt, constant rate",
      "other models (see B-D)"),
      col = c(ink, cc[["e405"]], ink2, "grey60"), lty = c(1, 1, 2, 1), lwd = c(2, 1, 1, 1), bty = "n", cex = 0.68)
  panel_lab("A")
  yy <- rev(seq_along(ord_m))
  par(mar = c(3, 12.6, 1.2, 0.5))
  xr <- c(18.5, 23.5)
  plot(NA, xlim = xr, ylim = c(0.5, length(ord_m) + 0.5), yaxt = "n", xlab = "k in 19.5-23.5 kyr (kyr)", ylab = "")
  rect(k_ag_rng[1], -1, k_ag_rng[2], 99, col = "grey85", border = NA)
  abline(v = k_ag, lty = 2, col = "grey30")
  abline(v = 20.70, lty = 3, col = "red3")
  axis(2, at = yy, labels = FALSE)
  lab_disp <- gsub("w0 = ", "\u03c90 = ", sub(" \\(first track\\)", ", alternative path",
      sub(", manual \\(previous\\)", ", manual", sm$label)))
  mtext(lab_disp, side = 2, at = yy, line = 0.4, las = 1, cex = 0.5)
  segments(pmax(sm$k - 2 * sm$k_sd, xr[1]), yy, pmin(sm$k + 2 * sm$k_sd, xr[2]), yy, col = col_m[sm$id], lwd = 1)
  segments(sm$k - sm$k_sd, yy, sm$k + sm$k_sd, yy, col = col_m[sm$id], lwd = 3.5, lend = 1)
  points(sm$k, yy, pch = ifelse(sm$k_what == "obliquity + precession", 21, 24), bg = "white", col = col_m[sm$id],
      cex = 0.85)
  panel_lab("B")
  par(mar = c(3, 0.5, 1.2, 0.5))
  plot(NA, xlim = c(700, 4800), ylim = c(0.5, length(ord_m) + 0.5), yaxt = "n", xlab = "Duration (kyr)", ylab = "")
  rect(lit_win[1], -1, lit_win[2], 99, col = adjustcolor(cc[["e405"]], 0.15), border = NA)
  segments(sm$afb_orc, yy, sm$afb_marl, yy, col = col_m[sm$id])
  points(sm$afb_marl, yy, pch = 16, col = col_m[sm$id])
  points(sm$afb_orc, yy, pch = 1, col = col_m[sm$id])
  panel_lab("C")
  plot(NA, xlim = c(0, 0.42), ylim = c(0.5, length(ord_m) + 0.5), yaxt = "n", xlab = "AM surrogate p", ylab = "")
  abline(v = 0.05, lty = 2, col = "grey40")
  abline(v = 0.10, lty = 3, col = "grey40")
  points(sm$p405, yy, pch = 16, col = col_m[sm$id])
  points(sm$p100, yy, pch = 1, col = col_m[sm$id])
  panel_lab("D")
})

# Supplementary Fig. 13: marker-bed duration check with well 11/25-2 ST1 ####
make_si_figure("FigS13_well_11-25-2", 7.5, function() {
  w2_age_fn <- function(z) approx(w2am$depth_md_m, w2am$time_kyr, z, rule = 2)$y
  age_at_fn <- function(zd) approx(am[, 1], am[, 4], zd, rule = 2)$y
  layout(matrix(1:4, 4), heights = c(0.8, 1.6, 1.35, 1.15))
  set_par(mgp = c(1.8, 0.35, 0))
  xl2 <- range(W2[, 1])
  wb <- w2_tops[c("Ham", "Lath", "AFB")]
  par(mar = c(0.3, 3.6, 1.4, 0.8))
  plot(W2, type = "l", lwd = 0.4, col = data_col, xlim = xl2, xaxs = "i", xaxt = "n", xlab = "", ylab = "\u221aGR")
  rect(w2_tops[["AFB"]], -10, w2_tops[["AFB"]] + 12, 100, col = adjustcolor("#56b4e9", 0.3), border = NA)
  abline(v = wb, lty = 3, col = "grey40")
  mtext(c("Mey", "Ham-Scarfskerry", "Latheron", "Robbery Head-Lybster"), side = 3,
      at = (c(w2_tops[["Mey"]], wb) + c(wb, max(W2[, 1]))) / 2, line = 0.1, cex = 0.55)
  panel_lab("A", line = -1.1, adj = 0.01)
  par(mar = c(3, 3.6, 0.2, 0.8))
  scalogram_v(w2_wt, xlab = "Measured depth (m), well 11/25-2 ST1", ylab = "Period (m)", at = c(2, 4, 8, 16, 32, 64,
      128, 256))
  abline(v = wb, lty = 3, col = "white")
  for (k in list(c(1, 1), c(100 / 405, 2), c(19.8 / 405, 2))) {
    lines(w2am$depth_md_m, log2(w2am$period_405_m * k[1]), col = "white", lty = k[2],
        lwd = if (k[1] == 1) { 2 } else { 1.2 })
  }
  panel_lab("B", line = -1.1, adj = 0.01)
  par(mar = c(3, 3.6, 0.6, 0.8))
  t1 <- am[, 4] - age_at_fn(tops_d["AFB"])
  t2 <- w2_age_fn(W2[, 1]) - w2_age_fn(w2_tops[["AFB"]])
  z_fn <- function(v) (v - mean(v)) / sd(v)
  u1 <- linterp(cbind(t1, z_fn(URAN[, 2])), 1, genplot = FALSE, verbose = FALSE)
  u2 <- linterp(cbind(t2, z_fn(W2[, 2])), 1, genplot = FALSE, verbose = FALSE)
  g1405 <- taner(u1, flow = 1 / 500, fhigh = 1 / 330, roll = 10^6, genplot = FALSE, verbose = FALSE)
  g2405 <- taner(u2, flow = 1 / 500, fhigh = 1 / 330, roll = 10^6, genplot = FALSE, verbose = FALSE)
  plot(u1, type = "l", lwd = 0.3, col = "grey60", xlim = c(-3600, 1800), ylim = c(-4, 12),
      xlab = "Time relative to AFB (kyr; negative = younger)", ylab = "Standardised", yaxt = "n")
  lines(u2[, 1], u2[, 2] + 6, lwd = 0.3, col = adjustcolor(cc["e405"], 0.55))
  lines(g1405[, 1], g1405[, 2] * 4, lwd = 1.6, col = ink)
  lines(g2405[, 1], g2405[, 2] * 4 + 6, lwd = 1.6, col = cc["e405"])
  abline(v = 0, col = afb_col, lwd = 1.2)
  abline(v = age_at_fn(tops_d["Orcadia"]) - age_at_fn(tops_d["AFB"]), lty = 2)
  abline(v = w2_age_fn(w2_tops[["Mey"]]) - w2_age_fn(w2_tops[["AFB"]]), lty = 2, col = cc["e405"])
  legend("topright", c("12/13-1 \u221aU and 405-kyr filter", "11/25-2 ST1 \u221aGR and 405-kyr filter"),
      col = c(ink, cc["e405"]), lwd = 1.6, bty = "n", cex = 0.68)
  panel_lab("C", line = 0.1)
  par(mar = c(3, 15, 0.8, 6))
  dd <- c(`Kelly (1992) reading, 12/13-1` = (tops_d[["AFB"]] - tops_d[["Orcadia"]]) / 38 * 100,
      `TimeOpt optimum, 12/13-1` = sm["T", "afb_orc"],
      `laminae-calibrated cycle count, 11/25-2 ST1` = 97 * 19.9,
      `tracked 405-kyr ridge, 11/25-2 ST1` = w2_dur[["afb_top"]],
      `final model, 12/13-1` = afb_orc_1213)
  cl <- c(rep("grey55", 2), "grey25", cc[["e405"]], ink)
  plot(dd / 1000, seq_along(dd), xlim = c(0, 4), ylim = c(0.5, length(dd) + 0.5), pch = c(1, 1, 2, 16, 16),
      col = cl, cex = 1.25, yaxt = "n", xlab = "Duration from AFB to top Orcadia Fm / Mey Subgroup (Myr)", ylab = "")
  segments(w2_all[1] / 1000, 4, w2_all[2] / 1000, 4, col = cc["e405"], lwd = 2.2)
  arrows(97 * 19.9 / 1000, 3, 3.85, 3, length = 0.06, col = "grey25", lty = 2)
  axis(2, at = seq_along(dd), labels = names(dd), las = 1, cex.axis = 0.76, tick = FALSE)
  mtext("D", side = 2, line = 14, las = 1, at = par("usr")[4], padj = 0, font = 2, cex = 0.88)
})

# Supplementary Table 1: sedimentation rate, band-averaged power and DYNOT noise per interval ####
tb_bp <- data.frame(
    Interval = c("Eday Marl Fm", "Eday Flagstone Fm", "Lower Eday Sandstone",
        "upper Orcadia interval (<3138 m)", "lower Orcadia interval (>3138 m)"),
    `Rate (cm/kyr)` = round(sr_iv, 1),
    `Prec.` = round(bp_tab[, "prec"], 2),
    `Obl.` = round(bp_tab[, "obl"], 2),
    `DYNOT` = round(dyn_tab[, "real"], 2),
    `Null mean` = round(dyn_tab[, "null"], 2),
    `>95% null (%)` = round(100 * dyn_tab[, "frac_above"]),
    `<5% null (%)` = round(100 * dyn_tab[, "frac_below"]),
    check.names = FALSE, row.names = NULL
)
write.csv(tb_bp, file.path(tab_dir, "TableS1_band_power_dynot.csv"), row.names = FALSE)

# Supplementary Table 2: summary metrics of the nine age models ####
lab_disp <- gsub("w0 = ", "\u03c90 = ", sub(" \\(first track\\)", ", alternative path", sub(", manual \\(previous\\)",
    ", manual", sm$label)))
tb_am <- data.frame(
    `Age model` = lab_disp,
    `Total (kyr)` = r1d(sm$dur),
    `AFB-Marl` = r1d(sm$afb_marl),
    `AFB-Orc.` = r1d(sm$afb_orc),
    `k (19.5-23.5)` = sprintf("%.2f \u00b1 %.2f", sm$k, sm$k_sd),
    Peaks = paste0(sm$peaks, "/9"),
    `AM 405` = sprintf("%.2f (p=%.2f)", sm$am405, sm$p405),
    `AM 100` = sprintf("%.2f (p=%.2f)", sm$am100, sm$p100),
    check.names = FALSE
)
write.csv(tb_am, file.path(tab_dir, "TableS2_age_models.csv"), row.names = FALSE, fileEncoding = "UTF-8")
