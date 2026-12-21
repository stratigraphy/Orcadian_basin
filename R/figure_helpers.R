# Figure devices and drawing helpers shared by R/08_figures_main.R and R/09_figures_si.R ####
# 8-pt Helvetica (PDF, WinAnsi) and Arial/sans (TIFF, PNG); main figures 174 mm wide.

fig_font_pdf <- "Helvetica"
fig_font_bmp <- "sans"

fig_file <- function(name, ext) {
  f <- file.path(fig_dir, paste0(name, ext))
  if (file.exists(f) && !suppressWarnings(file.remove(f))) {
    stop(f, " is open in another program. Close it and run again.")
  }
  f
}

soft_hyphen <- function(v) {
  if (inherits(v, "NativeSymbolInfo")) {
    return(v)
  }
  if (is.character(v)) {
    return(gsub("(?<=[[:alnum:])~])-", "\u00ad", v, perl = TRUE))
  }
  if (is.list(v) || is.call(v) || is.expression(v)) {
    for (i in seq_along(v)) {
      if (!is.null(v[[i]]) && !is.symbol(v[[i]])) {
        v[[i]] <- soft_hyphen(v[[i]])
      }
    }
  }
  v
}

save_figure <- function(fig, name, w, h, ps = 8) {
  pdf(fig_file(name, ".pdf"), width = w / 25.4, height = h / 25.4, onefile = FALSE, bg = "white",
      family = fig_font_pdf, encoding = "WinAnsi", useDingbats = FALSE, pointsize = ps)
  fig_pdf <- fig
  fig_pdf[[1]] <- soft_hyphen(fig[[1]])
  replayPlot(fig_pdf)
  invisible(dev.off())
  tiff(fig_file(name, ".tif"), width = w / 25.4, height = h / 25.4, units = "in", res = 600, compression = "lzw",
      family = fig_font_bmp, bg = "white", pointsize = ps)
  replayPlot(fig)
  invisible(dev.off())
  png(fig_file(name, ".png"), width = w / 25.4, height = h / 25.4, units = "in", res = 600, family = fig_font_bmp,
      bg = "white", pointsize = ps)
  replayPlot(fig)
  invisible(dev.off())
}

make_figure <- function(name, h, draw, w = 174, ps = 8) {
  pdf(NULL, width = w / 25.4, height = h / 25.4, pointsize = ps, family = fig_font_pdf, encoding = "WinAnsi",
      bg = "white")
  dev.control("enable")
  par(mgp = c(1.8, 0.4, 0), tcl = -0.25, las = 1, cex = 1, lwd = 0.8)
  draw()
  fig <- recordPlot()
  invisible(dev.off())
  save_figure(fig, name, w, h, ps)
  cat("written:", name, "\n")
  invisible(name)
}

layout <- function(...) {
  r <- graphics::layout(...)
  par(cex = 1)
  invisible(r)
}

cc <- c(e405 = "#2166ac", e100 = "#d6604d", obl = "#1b7837", prec = "#762a83", long = "#8c6d00",
    data = "grey55", ink = "grey10")
fm_names <- c("Eday Marl", "Eday Flagstone", "Eday Sandstone", "upper Orcadia", "lower Orcadia")
fm_short <- c("Marl", "Flag.", "Sst.", "u. Orc.", "l. Orc.")
# formation colours chosen not to repeat the blue, orange and red of the proxy curves
fm_col <- c("#1b9e77", "#8c6bb1", "#d9b365", "#bdbdbd", "#4d4d4d")
fm_txt <- c("white", "white", "black", "black", "white")
stage_col <- c(Givetian = "#F1E185", Eifelian = "#F1D576")
afb_col <- "#d7191c"
hi_col <- adjustcolor("#fdd49e", 0.55)

ctext <- function(x, y, lab, adj = c(0.5, 0.5), cex = 1, font = 1, col = "black") {
  plain <- gsub("\u010d", "c", lab)
  text(x, y, plain, adj = adj, cex = cex, font = font, col = col, xpd = NA)
  pos <- gregexpr("\u010d", lab)[[1]]
  if (pos[1] < 0) {
    return(invisible())
  }
  w <- strwidth(plain, cex = cex, font = font)
  hh <- strheight("X", cex = cex, font = font)
  x0 <- x - adj[1] * w
  yb <- y - adj[2] * hh
  for (p in pos) {
    xl <- x0 + strwidth(substr(plain, 1, p - 1), cex = cex, font = font)
    cw <- strwidth("c", cex = cex, font = font)
    lines(xl + cw * c(0.2, 0.5, 0.8), yb + hh * c(1.08, 0.86, 1.08), col = col, lwd = 0.7 * cex, xpd = NA)
  }
  invisible()
}

strat_units <- function(b) {
  data.frame(name = fm_names, short = fm_short, top = unname(b[c("top", "flag", "sst", "Orcadia", "AFB")]),
      base = unname(b[c("flag", "sst", "Orcadia", "AFB", "base")]), col = fm_col, txt = fm_txt,
      stringsAsFactors = FALSE)
}

strip_boxes <- function(x0, x1, y0, y1, labs, cols, txt, short = labs) {
  u <- par("usr")
  for (i in seq_along(x0)) {
    a0 <- max(min(x0[i], x1[i]), u[1])
    a1 <- min(max(x0[i], x1[i]), u[2])
    if (a1 <= a0) {
      next
    }
    rect(a0, y0, a1, y1, col = cols[i], border = "grey20", lwd = 0.5, xpd = NA)
    w <- a1 - a0
    lb <- labs[i]
    if (strwidth(gsub("\u010d", "c", lb)) > 0.92 * w) {
      lb <- short[i]
    }
    if (strwidth(gsub("\u010d", "c", lb)) <= 0.95 * w) {
      ctext((a0 + a1) / 2, (y0 + y1) / 2, lb, col = txt[i])
    }
  }
}

strat_panel <- function(b, xlim, labels = TRUE, afb = TRUE) {
  plot(NA, xlim = xlim, ylim = c(0, 3.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  ys <- c(0, 0.9, 1.05, 1.95, 2.1, 3)
  fu <- strat_units(b)
  strip_boxes(fu$top, fu$base, ys[1], ys[2], fu$name, fu$col, fu$txt, fu$short)
  strip_boxes(c(b[["top"]], b[["AFB"]]), c(b[["flag"]], b[["base"]]), ys[3], ys[4],
      c("Taghanic Crisis", "Ka\u010d\u00e1k Event"), c("grey30", "grey30"), c("white", "white"),
      c("Taghanic", "Ka\u010d\u00e1k"))
  strip_boxes(c(b[["top"]], b[["AFB"]]), c(b[["AFB"]], b[["base"]]), ys[5], ys[6], c("Givetian", "Eifelian"),
      stage_col, c("black", "black"), c("Giv.", "Eif."))
  if (afb && b[["AFB"]] >= min(xlim) && b[["AFB"]] <= max(xlim)) {
    segments(b[["AFB"]], ys[1], b[["AFB"]], ys[6], col = afb_col, lwd = 1.6)
    text(b[["AFB"]], ys[6], "AFB", col = afb_col, adj = c(0.5, -0.3), font = 2, xpd = NA)
  }
  if (labels) {
    u <- par("usr")
    xl <- u[1] - 0.008 * diff(u[1:2])
    text(xl, (ys[c(1, 3, 5)] + ys[c(2, 4, 6)]) / 2, c("Formation", "Event", "Stage"), adj = c(1, 0.5), xpd = NA)
  }
  invisible(ys)
}

bounds_v <- function(b, col = "grey35") {
  abline(v = b[c("flag", "sst", "Orcadia")], lty = 3, col = col, lwd = 0.8)
  abline(v = b[["AFB"]], col = afb_col, lwd = 1)
}

plab <- function(l, title = NULL, inside = FALSE, col = "black") {
  if (inside) {
    u <- par("usr")
    x <- u[1] + 0.006 * diff(u[1:2])
    y <- u[4] - 0.04 * diff(u[3:4])
    if (par("ylog")) {
      y <- 10^y
    }
    text(x, y, l, adj = c(0, 1), font = 2, cex = 1.15, col = col)
    if (!is.null(title)) {
      text(x + strwidth(paste0(l, "  "), font = 2, cex = 1.15), y, title, adj = c(0, 1), font = 2, col = col)
    }
  } else {
    mtext(l, side = 3, adj = 0, line = 0.25, font = 2, cex = 1.15, at = grconvertX(par("fig")[1] + 0.004, "ndc",
        "user"))
    if (!is.null(title)) {
      mtext(title, side = 3, adj = 0, line = 0.3, at = grconvertX(par("fig")[1] + 0.028, "ndc", "user"))
    }
  }
}

row_legend <- function(where, labs, cols, lwds = 1.2, ltys = 1, pchs = NA, bg = NA, cex = 1, frac_y = NULL) {
  u <- par("usr")
  n <- length(labs)
  cols <- rep(cols, length.out = n)
  lwds <- rep(lwds, length.out = n)
  ltys <- rep(ltys, length.out = n)
  pchs <- rep(pchs, length.out = n)
  sg <- 0.03 * diff(u[1:2])
  tw <- 0
  for (i in seq_len(n)) {
    tw <- tw + 1.25 * sg + strwidth(labs[i], cex = cex) + 0.9 * sg
  }
  if (is.null(frac_y)) {
    frac_y <- if (where %in% c("topleft", "topright")) { 0.9 } else { 0.1 }
  }
  yy <- u[3] + frac_y * diff(u[3:4])
  xs <- if (where %in% c("topleft", "bottomleft")) { u[1] + 0.012 * diff(u[1:2]) } else { u[2] - tw }
  if (!is.na(bg)) {
    hh <- strheight("M", cex = cex)
    rect(xs - 0.004 * diff(u[1:2]), yy - hh, xs + tw - 0.6 * sg, yy + hh, col = bg, border = NA)
  }
  for (i in seq_len(n)) {
    if (!is.na(ltys[i])) {
      segments(xs, yy, xs + sg, yy, col = cols[i], lwd = lwds[i], lty = ltys[i])
    }
    if (!is.na(pchs[i])) {
      points(xs + sg / 2, yy, pch = pchs[i], col = "grey10", bg = cols[i], cex = 1)
    }
    text(xs + 1.25 * sg, yy, labs[i], adj = c(0, 0.5), cex = cex)
    xs <- xs + 1.25 * sg + strwidth(labs[i], cex = cex) + 0.9 * sg
  }
}

scalogram_img <- function(w, ylim, xlim = range(w$x), ...) {
  Z <- sqrt(t(w$Power))
  q <- quantile(Z, c(0.02, 0.995), na.rm = TRUE)
  Z[Z > q[2]] <- q[2]
  Z[Z < q[1]] <- q[1]
  y <- log2(w$Period)
  image(w$x, y, Z, col = hcl.colors(100, "viridis"), useRaster = TRUE, xlim = xlim, ylim = ylim, xaxs = "i",
      yaxs = "i", xlab = "", ylab = "", yaxt = "n", ...)
  polygon(c(w$coi.1, rev(w$coi.1)), c(w$coi.2, rep(max(y) + 10, length(w$coi.2))), col = adjustcolor("white", 0.55),
      border = NA)
  box()
  invisible(unname(q))
}

# Vertical colour bar of the scalogram colours (square root of wavelet power between the clipping limits zlim),
# drawn in the right margin of the current plot over its full height
cbar_right <- function(zlim, lab = expression(sqrt(Power)), off = 0.06, wd = 0.09, cex = 0.9) {
  u <- par("usr")
  xin <- grconvertX(u[2], "user", "inches")
  xu <- function(d) grconvertX(xin + d, "inches", "user")
  y <- seq(u[3], u[4], length.out = 101)
  rect(xu(off), y[-101], xu(off + wd), y[-1], col = hcl.colors(100, "viridis"), border = NA, xpd = NA)
  rect(xu(off), u[3], xu(off + wd), u[4], border = "grey20", lwd = 0.5, xpd = NA)
  tk <- pretty(zlim, 4)
  tk <- tk[tk >= zlim[1] & tk <= zlim[2]]
  ty <- u[3] + (tk - zlim[1]) / diff(zlim) * (u[4] - u[3])
  segments(xu(off + wd), ty, xu(off + wd + 0.03), ty, lwd = 0.5, xpd = NA)
  text(xu(off + wd + 0.045), ty, format(tk), adj = c(0, 0.5), cex = cex, xpd = NA)
  text(xu(off + wd + 0.045 + max(strwidth(format(tk), "inches", cex = cex)) + 0.09), mean(u[3:4]), lab, srt = 90,
      xpd = NA, cex = cex)
}

bg_text <- function(x, y, lab, adj = c(0, 0), cex = 1, col = "grey10") {
  w <- strwidth(lab, cex = cex)
  hh <- strheight(lab, cex = cex)
  x0 <- x - adj[1] * w
  y0 <- y - adj[2] * hh
  rect(x0 - 0.15 * hh, y0 - 0.35 * hh, x0 + w + 0.15 * hh, y0 + 1.35 * hh, col = adjustcolor("white", 0.8), border = NA)
  text(x, y, lab, adj = adj, cex = cex, col = col)
}

runm <- function(v, w) as.numeric(stats::filter(v, rep(1 / w, w), sides = 2))
zsc <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
in_lim <- function(x, lim) x[x[, 1] >= min(lim) & x[, 1] <= max(lim), , drop = FALSE]
