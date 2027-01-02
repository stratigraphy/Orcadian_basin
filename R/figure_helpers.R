# Figure devices and drawing helpers shared by all figure scripts ####
# Editable publication outputs: UTF-8 SVG (svglite, fix_text_size = FALSE),
# editable vector PDF (cairo_pdf), and 600-dpi PNG (ragg::agg_png); optional LZW TIFF.

fig_formats <- function() {
  raw <- Sys.getenv("ORCADIAN_FIG_FORMATS", unset = "png,svg,pdf")
  fmts <- tolower(trimws(strsplit(raw, ",", fixed = TRUE)[[1]]))
  fmts <- unique(fmts[fmts %in% c("png", "svg", "pdf", "tif")])
  if (!length(fmts)) fmts <- c("png", "svg", "pdf")
  fmts
}

fig_dpi <- function() {
  v <- suppressWarnings(as.integer(Sys.getenv("ORCADIAN_FIG_DPI", unset = "600")))
  if (is.na(v) || v < 72L) 600L else v
}

should_draw <- function(name) {
  only <- trimws(Sys.getenv("ORCADIAN_FIG_ONLY", unset = ""))
  if (!nzchar(only)) return(TRUE)
  toks <- tolower(trimws(strsplit(only, ",", fixed = TRUE)[[1]]))
  toks <- toks[nzchar(toks)]
  nm <- tolower(name)
  prefix <- sub("_.*$", "", nm)
  any(toks == nm | toks == prefix)
}

find_inkscape <- function() {
  cands <- c(
    Sys.getenv("INKSCAPE_BIN", unset = ""),
    unname(Sys.which("inkscape.com")),
    unname(Sys.which("inkscape")),
    "C:/Program Files/Inkscape/bin/inkscape.com",
    "C:/Program Files/Inkscape/bin/inkscape.exe",
    "/Applications/Inkscape.app/Contents/MacOS/inkscape",
    "/usr/bin/inkscape"
  )
  hit <- cands[nzchar(cands) & file.exists(cands)][1]
  if (is.na(hit)) "" else hit
}

fig_file <- function(name, ext) {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(fig_dir, paste0(name, ext))
  if (file.exists(f) && !suppressWarnings(file.remove(f))) {
    stop(f, " is open in another program. Close it and run again.")
  }
  f
}

export_figure <- function(name, w_in, h_in, draw, ps = 8, seed = 1L, set_default_par = TRUE) {
  if (!should_draw(name)) {
    return(invisible(NULL))
  }
  fmts <- fig_formats()
  dpi <- fig_dpi()
  for (fmt in fmts) {
    f <- fig_file(name, paste0(".", fmt))
    if (fmt == "svg") {
      if (requireNamespace("svglite", quietly = TRUE)) {
        svglite::svglite(f, width = w_in, height = h_in, pointsize = ps, bg = "white",
            fix_text_size = FALSE, system_fonts = list(sans = "Arial"))
      } else {
        grDevices::svg(f, width = w_in, height = h_in, pointsize = ps, bg = "white", family = "sans")
      }
    } else if (fmt == "pdf") {
      grDevices::cairo_pdf(f, width = w_in, height = h_in, pointsize = ps, bg = "white",
          family = "sans", fallback_resolution = dpi)
    } else if (fmt == "png") {
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_png(f, width = w_in, height = h_in, units = "in", res = dpi,
            pointsize = ps, background = "white")
      } else {
        grDevices::png(f, width = w_in, height = h_in, units = "in", res = dpi,
            pointsize = ps, bg = "white", family = "sans", type = "cairo")
      }
    } else if (fmt == "tif") {
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_tiff(f, width = w_in, height = h_in, units = "in", res = dpi,
            pointsize = ps, compression = "lzw", background = "white")
      } else {
        grDevices::tiff(f, width = w_in, height = h_in, units = "in", res = dpi,
            pointsize = ps, compression = "lzw", bg = "white", family = "sans", type = "cairo")
      }
    }
    ok <- tryCatch({
      if (set_default_par) {
        par(mgp = c(1.8, 0.4, 0), tcl = -0.25, las = 1, cex = 1, lwd = 0.8)
      }
      set.seed(seed)
      draw()
      TRUE
    }, finally = {
      invisible(dev.off())
    })
  }
  cat(sprintf("written: %s [%s]\n", name, paste(fmts, collapse = ", ")))
  invisible(name)
}

make_figure <- function(name, h, draw, w = 174, ps = 8, seed = 1L) {
  export_figure(name, w_in = w / 25.4, h_in = h / 25.4, draw = draw, ps = ps, seed = seed,
      set_default_par = TRUE)
}

make_si_figure <- function(name, h, draw, w = 7.2, ps = 12, seed = 1L) {
  export_figure(name, w_in = w, h_in = h, draw = draw, ps = ps, seed = seed,
      set_default_par = FALSE)
}

export_ggplot <- function(name, plot_obj, w_in, h_in, dpi = fig_dpi()) {
  if (!should_draw(name)) {
    return(invisible(NULL))
  }
  fmts <- fig_formats()
  for (fmt in fmts) {
    f <- fig_file(name, paste0(".", fmt))
    if (fmt == "svg") {
      if (requireNamespace("svglite", quietly = TRUE)) {
        svglite::svglite(f, width = w_in, height = h_in, bg = "white",
            fix_text_size = FALSE, system_fonts = list(sans = "Arial"))
      } else {
        grDevices::svg(f, width = w_in, height = h_in, bg = "white", family = "sans")
      }
    } else if (fmt == "pdf") {
      grDevices::cairo_pdf(f, width = w_in, height = h_in, bg = "white",
          family = "sans", fallback_resolution = dpi)
    } else if (fmt == "png") {
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_png(f, width = w_in, height = h_in, units = "in", res = dpi, background = "white")
      } else {
        grDevices::png(f, width = w_in, height = h_in, units = "in", res = dpi, bg = "white", type = "cairo")
      }
    } else if (fmt == "tif") {
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_tiff(f, width = w_in, height = h_in, units = "in", res = dpi,
            compression = "lzw", background = "white")
      } else {
        grDevices::tiff(f, width = w_in, height = h_in, units = "in", res = dpi,
            compression = "lzw", bg = "white", type = "cairo")
      }
    }
    tryCatch(print(plot_obj), finally = invisible(dev.off()))
  }
  cat(sprintf("written: %s [%s]\n", name, paste(fmts, collapse = ", ")))
  invisible(name)
}

export_svg_bundle <- function(name, svg_text, dpi = fig_dpi()) {
  if (!should_draw(name)) {
    return(invisible(NULL))
  }
  fmts <- fig_formats()
  f_svg <- fig_file(name, ".svg")
  con <- file(f_svg, open = "wb")
  writeBin(charToRaw(paste(enc2utf8(svg_text), collapse = "\n")), con)
  close(con)
  written <- "svg"
  ink <- find_inkscape()
  for (fmt in setdiff(fmts, "svg")) {
    f_out <- fig_file(name, paste0(".", fmt))
    if (fmt == "pdf") {
      if (nzchar(ink)) {
        system2(ink, c(shQuote(f_svg), "--export-type=pdf", paste0("--export-filename=", shQuote(f_out))),
            stdout = FALSE, stderr = FALSE)
        written <- c(written, "pdf")
      } else if (requireNamespace("rsvg", quietly = TRUE)) {
        rsvg::rsvg_pdf(f_svg, f_out)
        written <- c(written, "pdf")
      } else {
        warning("Neither Inkscape nor rsvg found; skipped PDF export for ", name)
      }
    } else if (fmt == "png") {
      if (nzchar(ink)) {
        system2(ink, c(shQuote(f_svg), "--export-type=png", paste0("--export-dpi=", dpi),
            paste0("--export-filename=", shQuote(f_out))), stdout = FALSE, stderr = FALSE)
        written <- c(written, "png")
      } else if (requireNamespace("rsvg", quietly = TRUE)) {
        rsvg::rsvg_png(f_svg, f_out)
        written <- c(written, "png")
      } else {
        warning("Neither Inkscape nor rsvg found; skipped PNG export for ", name)
      }
    } else if (fmt == "tif") {
      f_tmp <- tempfile(fileext = ".png")
      if (nzchar(ink) && requireNamespace("png", quietly = TRUE) && requireNamespace("tiff", quietly = TRUE)) {
        system2(ink, c(shQuote(f_svg), "--export-type=png", paste0("--export-dpi=", dpi),
            paste0("--export-filename=", shQuote(f_tmp))), stdout = FALSE, stderr = FALSE)
        if (file.exists(f_tmp)) {
          tiff::writeTIFF(png::readPNG(f_tmp), f_out, compression = "LZW")
          unlink(f_tmp)
          written <- c(written, "tif")
        }
      }
    }
  }
  if (!("svg" %in% fmts) && file.exists(f_svg)) {
    unlink(f_svg)
    written <- setdiff(written, "svg")
  }
  cat(sprintf("written: %s [%s]\n", name, paste(written, collapse = ", ")))
  invisible(name)
}

layout <- function(...) {
  r <- graphics::layout(...)
  par(cex = 1)
  invisible(r)
}

cc <- c(e405 = "#2166ac", e100 = "#d6604d", obl = "#1b7837", prec = "#762a83", long = "#8c6d00",
    data = "grey55", ink = "grey10")
fm_names <- c("Eday Marl", "Eday Flagstone", "Lower Eday Sandstone", "upper Orcadia", "lower Orcadia")
fm_short <- c("Marl", "Flag.", "Sst.", "u. Orc.", "l. Orc.")
# formation colours chosen not to repeat the blue, orange and red of the proxy curves
fm_col <- c("#1b9e77", "#8c6bb1", "#d9b365", "#bdbdbd", "#4d4d4d")
fm_txt <- c("white", "white", "black", "black", "white")
stage_col <- c(Givetian = "#F1E185", Eifelian = "#F1D576")
afb_col <- "#d7191c"
hi_col <- adjustcolor("#fdd49e", 0.55)
# Shared Orcadian Basin 6-electrofacies palette & sidewall-core-calibrated grain-size / environment labels
# Lilac = evaporite/anhydrite (F1), reddish-brown = ephemeral-lake mudstone (F2), sandy yellow = lake-margin sandstone (F3),
# light blue = shallow-lake siltstone (F4), deep blue = deep-lake siltstone (F5), charcoal = anoxic deep-lake shale (F6)
fac_col <- c("#b28ac4", "#a85434", "#e5b528", "#6baed6", "#386cb0", "#222222") # F1..F6
fac_lab_full <- c(
  "F1: Evaporite / anhydrite",
  "F2: Ephemeral-lake mudstone",
  "F3: Lake-margin sandstone",
  "F4: Shallow-lake siltstone",
  "F5: Deep-lake siltstone",
  "F6: Anoxic deep-lake shale"
)
fac_lab_wrap <- c(
  "F1: Evaporite /\nanhydrite",
  "F2: Ephemeral-lake\nmudstone",
  "F3: Lake-margin\nsandstone",
  "F4: Shallow-lake\nsiltstone",
  "F5: Deep-lake\nsiltstone",
  "F6: Anoxic deep-lake\nshale"
)
fac_lab_compact <- c(
  "F1: Evaporite / anhydrite",
  "F2: Ephemeral-lake mudstone",
  "F3: Lake-margin sandstone",
  "F4: Shallow-lake siltstone",
  "F5: Deep-lake siltstone",
  "F6: Anoxic deep-lake shale"
)

ctext <- function(x, y, lab, adj = c(0.5, 0.5), cex = 1, font = 1, col = "black") {
  text(x, y, lab, adj = adj, cex = cex, font = font, col = col, xpd = NA)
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
    sw <- strwidth(gsub("\u010d", "c", lb))
    if (sw <= 0.95 * w) {
      ctext((a0 + a1) / 2, (y0 + y1) / 2, lb, col = txt[i])
    } else if (sw > 0 && 0.88 * w / sw >= 0.68) {
      ctext((a0 + a1) / 2, (y0 + y1) / 2, lb, col = txt[i], cex = 0.88 * w / sw)
    }
  }
}

strat_panel <- function(b, xlim, labels = TRUE, afb = TRUE) {
  plot(NA, xlim = xlim, ylim = c(0, 3.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  ys <- c(0, 0.9, 1.05, 1.95, 2.1, 3)
  fu <- strat_units(b)
  strip_boxes(fu$top, fu$base, ys[1], ys[2], fu$name, fu$col, fu$txt, fu$short)
  # Centre the Kačák Event bar around AFB (~400 kyr / ~36 m, mid-range of marine 200-500 kyr)
  khw <- if (diff(range(b)) < 1000) 18 else 200
  k0 <- max(min(b), b[["AFB"]] - khw)
  k1 <- min(max(b), b[["AFB"]] + khw)
  rect(xlim[1], ys[3], xlim[2], ys[4], col = "white", border = "grey20", lwd = 0.5, xpd = NA)
  strip_boxes(c(b[["top"]], k0), c(b[["Orcadia"]], k1), ys[3], ys[4],
      c("Taghanic Crisis", "Ka\u010d\u00e1k Event"), c("grey30", "grey30"), c("white", "white"),
      c("Taghanic", "Ka\u010d\u00e1k"))
  strip_boxes(c(b[["top"]], b[["AFB"]]), c(b[["AFB"]], b[["base"]]), ys[5], ys[6], c("Givetian", "Eifelian"),
      stage_col, c("black", "black"), c("Giv.", "Eif."))
  if (afb && b[["AFB"]] >= min(xlim) && b[["AFB"]] <= max(xlim)) {
    # Break red line across the Event row so white "Kačák" text remains unobstructed
    segments(b[["AFB"]], ys[1], b[["AFB"]], ys[3], col = afb_col, lwd = 1.6)
    segments(b[["AFB"]], ys[4], b[["AFB"]], ys[6], col = afb_col, lwd = 1.6)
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

bg_text <- function(x, y, lab, adj = c(0, 0), cex = 1, col = "grey10",
                    bg = adjustcolor("white", 0.86), pad_x = 0.35, pad_y = 0.35, font = 1) {
  w <- strwidth(lab, cex = cex, font = font)
  hh <- strheight(lab, cex = cex, font = font)
  x0 <- x - adj[1] * w
  y0 <- y - adj[2] * hh
  rect(x0 - pad_x * hh, y0 - pad_y * hh, x0 + w + pad_x * hh, y0 + hh + pad_y * hh, col = bg, border = NA)
  text(x, y, lab, adj = adj, cex = cex, col = col, font = font)
}

dark_pill_text <- function(x, y, lab, adj = c(0, 0.5), cex = 0.85, col = "white",
                           bg = adjustcolor("black", 0.44), font = 2) {
  w <- strwidth(lab, cex = cex, font = font)
  hh <- strheight("M", cex = cex, font = font)
  x0 <- x - adj[1] * w
  y0 <- y - adj[2] * hh
  u <- par("usr")
  px <- 0.004 * diff(u[1:2])
  py <- 0.32 * hh
  rect(x0 - px, y0 - py, x0 + w + px, y0 + hh + py, col = bg, border = NA)
  text(x, y, lab, adj = adj, cex = cex, col = col, font = font)
}

runm <- function(v, w) as.numeric(stats::filter(v, rep(1 / w, w), sides = 2))
zsc <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
in_lim <- function(x, lim) x[x[, 1] >= min(lim) & x[, 1] <= max(lim), , drop = FALSE]

# Synchronise Stage 1 / Stage 2 boundary (3191 m / ~2994 kyr) after loading cached figure_objects.RData ####
sync_kac_boundary <- function(env, z_kac_val = 3191.0) {
  am <- env$am
  tops_d <- env$tops_d
  bp <- env$bp
  t_kac_val <- approx(am[, 1], am[, 4], z_kac_val, rule = 2)$y
  env$z_kac <- z_kac_val
  env$t_kac <- t_kac_val
  iv_d <- list(
    Eday_marl = c(tops_d["Eday_marl"], tops_d["Eday_flag"]),
    Eday_flag = tops_d[c("Eday_flag", "Eday_sst")],
    Eday_sst = tops_d[c("Eday_sst", "Orcadia")],
    Upper_Orcadia = c(tops_d["Orcadia"], z_kac_val),
    Kacak = c(z_kac_val, max(am[, 1]) + 1)
  )
  sr_iv <- numeric(length(iv_d))
  names(sr_iv) <- names(iv_d)
  for (j in seq_along(iv_d)) {
    b <- iv_d[[j]]
    sr_iv[j] <- mean(am[am[, 1] >= b[1] & am[, 1] < b[2], 3])
  }
  env$sr_iv <- sr_iv
  seg <- function(a, b) colMeans(bp[bp$t >= a & bp$t < b, -1])
  env$bp_tab <- rbind(
    Eday_marl = seg(env$Top_Eday_marl, env$Top_Eday_flagstone),
    Eday_flag = seg(env$Top_Eday_flagstone, env$Top_Eday_sst),
    Eday_sst = seg(env$Top_Eday_sst, env$Top_Orcadia),
    Upper_Orcadia = seg(env$Top_Orcadia, t_kac_val),
    Kacak = seg(t_kac_val, max(bp$t))
  )
  if (!is.null(env$dyn_grid) && !is.null(env$dyn_real) && !is.null(env$dyn_null)) {
    iv_lim <- list(
      Eday_marl = c(env$Top_Eday_marl, env$Top_Eday_flagstone),
      Eday_flag = c(env$Top_Eday_flagstone, env$Top_Eday_sst),
      Eday_sst = c(env$Top_Eday_sst, env$Top_Orcadia),
      Upper_Orcadia = c(env$Top_Orcadia, t_kac_val),
      Kacak = c(t_kac_val, max(env$dyn_grid))
    )
    dyn_tab <- matrix(NA_real_, length(iv_lim), 4,
        dimnames = list(names(iv_lim), c("real", "null", "frac_above", "frac_below")))
    for (j in seq_along(iv_lim)) {
      b <- iv_lim[[j]]
      ii <- env$dyn_grid >= b[1] & env$dyn_grid < b[2]
      dyn_tab[j, ] <- c(mean(env$dyn_real[ii]), mean(env$dyn_null[ii, 2]),
          mean(env$dyn_real[ii] > env$dyn_null[ii, 4]),
          mean(env$dyn_real[ii] < env$dyn_null[ii, 3]))
    }
    env$dyn_tab <- dyn_tab
  }
  invisible(t_kac_val)
}

# 4-row stratigraphic header strip: Stage, enclosed Event box, Formation, Lake stage (split at x_s12) + AFB ####
strat_panel4 <- function(b, xlim, x_s12, labels = TRUE, afb = TRUE, lab_cex = 0.92,
                         s1_lab = "Stage 1 (anoxic)", box_cex = 0.72) {
  plot(NA, xlim = xlim, ylim = c(0, 4.45), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  ys <- c(0, 0.85, 1.00, 1.85, 2.00, 2.85, 3.00, 3.85)
  draw_row <- function(x0, x1, y0, y1, labs, cols, txt, short = labs, cx = box_cex, fnt = 1) {
    u <- par("usr")
    for (i in seq_along(x0)) {
      a0 <- max(min(x0[i], x1[i]), u[1]); a1 <- min(max(x0[i], x1[i]), u[2])
      if (a1 <= a0) next
      rect(a0, y0, a1, y1, col = cols[i], border = "grey20", lwd = 0.5, xpd = NA)
      lb <- labs[i]
      if (!nzchar(lb)) next
      if (strwidth(lb, cex = cx, font = fnt) > 0.90 * (a1 - a0)) lb <- short[i]
      if (strwidth(lb, cex = cx, font = fnt) <= 0.96 * (a1 - a0)) {
        text((a0 + a1) / 2, (y0 + y1) / 2, lb, col = txt[i], cex = cx, font = fnt, xpd = NA)
      }
    }
  }
  # Row 1 (bottom): Lake stage (place Stage 1 text strictly left of red AFB line so they never collide)
  draw_row(
    c(b[["top"]], b[["flag"]], b[["sst"]], b[["Orcadia"]], x_s12),
    c(b[["flag"]], b[["sst"]], b[["Orcadia"]], x_s12, b[["base"]]),
    ys[1], ys[2],
    c("Stage 3c", "Stage 3b", "3a", "Stage 2 (shoaling)", ""),
    c("#edf2f7", "#e2edf7", "#fdf3dc", "#f3f4f6", "#e6eef6"),
    rep("grey10", 5),
    c("3c", "3b", "3a", "Stage 2", ""),
    cx = box_cex, fnt = 2
  )
  s1_a <- max(x_s12, xlim[1]); s1_b <- min(b[["AFB"]], xlim[2])
  if (s1_b > s1_a) {
    lb1 <- if (strwidth(s1_lab, cex = box_cex, font = 2) <= 0.92 * (s1_b - s1_a)) s1_lab else "Stage 1"
    if (strwidth(lb1, cex = box_cex, font = 2) <= 0.96 * (s1_b - s1_a)) {
      text((s1_a + s1_b) / 2, (ys[1] + ys[2]) / 2, lb1, col = "grey10", cex = box_cex, font = 2, xpd = NA)
    }
  }
  # Row 2: Formation
  fu <- strat_units(b)
  draw_row(fu$top, fu$base, ys[3], ys[4], fu$name, fu$col, fu$txt, fu$short, cx = box_cex, fnt = 2)
  # Row 3: Enclosed Event box (Taghanic Crisis spans full Eday Group; Kačák Event centred on AFB, ~400 kyr / ~34 m)
  khw <- if (diff(range(b)) < 1000) 17 else 200
  k0 <- max(min(b), b[["AFB"]] - khw)
  k1 <- min(max(b), b[["AFB"]] + khw)
  rect(xlim[1], ys[5], xlim[2], ys[6], col = "white", border = "grey20", lwd = 0.5, xpd = NA)
  draw_row(c(b[["top"]], k0), c(b[["Orcadia"]], k1), ys[5], ys[6],
      c("Taghanic Crisis", "Ka\u010d\u00e1k Event"), c("grey30", "grey30"), c("white", "white"),
      c("Taghanic", "Ka\u010d\u00e1k"), cx = box_cex, fnt = 2)
  # Row 4 (top): Stage
  draw_row(c(b[["top"]], b[["AFB"]]), c(b[["AFB"]], b[["base"]]), ys[7], ys[8],
      c("Givetian", "Eifelian"), stage_col, c("black", "black"), c("Giv.", "Eif."), cx = box_cex, fnt = 2)
  if (afb && b[["AFB"]] >= min(xlim) && b[["AFB"]] <= max(xlim)) {
    segments(b[["AFB"]], ys[1], b[["AFB"]], ys[5], col = afb_col, lwd = 1.6)
    segments(b[["AFB"]], ys[6], b[["AFB"]], ys[8], col = afb_col, lwd = 1.6)
    text(b[["AFB"]], ys[8], "AFB", col = afb_col, adj = c(0.5, -0.28), font = 2, cex = box_cex * 1.04, xpd = NA)
  }
  if (labels) {
    u <- par("usr")
    xl <- u[1] - 0.008 * diff(u[1:2])
    text(xl, (ys[c(1, 3, 5, 7)] + ys[c(2, 4, 6, 8)]) / 2,
        c("Lake stage", "Formation", "Event", "Stage"), adj = c(1, 0.5), cex = lab_cex, font = 2, xpd = NA)
  }
  invisible(ys)
}

# Shared compaction-detrended gauge-hole petrophysics dataset (used by Main Figs 2, 4, 8 and SI Figs) ####
build_petro_df <- function(L, las_2, raw_dir, las_1213) {
  D <- L[order(L$z), ]
  ls_sub <- las_2
  ls_sub$z <- ls_sub$DEPT * 0.3048
  mi <- match(round(D$z, 4), round(ls_sub$z, 4))
  for (cn in c("CALI", "ILD", "DRHO")) {
    v <- ls_sub[[cn]][mi]
    v[v <= -900] <- NA
    D[[cn]] <- v
  }
  D$CGR_calc <- 4 * D$Th + 16 * D$K
  raw_las_path <- file.path(raw_dir, las_1213)
  if (file.exists(raw_las_path)) {
    lraw <- read_las(raw_las_path)
    lraw$z <- lraw$DEPT * 0.3048
    mi2 <- match(round(D$z, 4), round(lraw$z, 4))
    D$CGR_raw <- lraw$CGR[mi2]
  } else {
    D$CGR_raw <- ifelse(D$z <= 3068.8, D$CGR / 1.12645, D$CGR)
  }
  D$lnILD <- log(pmax(D$ILD, 0.1))
  D$lnThK <- log(pmax(D$Th / D$K, 1e-4))
  # Composite well log (Ultramar Exploration Ltd): 9 5/8" casing shoe at 10,051 ft (3063.5 m);
  # 12 1/4" hole 4997-10,092 ft (1523.1-3076.0 m); 8 1/2" hole 10,092-11,150 ft (3076.0-3398.5 m).
  D$bit_in <- ifelse(D$z <= 3076.04, 12.25, 8.5)
  D$wash <- ((D$CALI - D$bit_in) > 1.5) | (abs(D$DRHO) > 0.05)
  D$ngt_bad <- if ("ngt_bad" %in% names(D)) D$ngt_bad else (D$z >= 3333.70 & D$z <= 3334.85)
  idx01 <- function(v) {
    q <- quantile(v, c(0.02, 0.98), na.rm = TRUE)
    pmin(pmax((v - q[1]) / diff(q), 0), 1)
  }
  D$Vcl <- apply(cbind(idx01(D$CGR_calc), idx01(D$Th), idx01(D$K),
      idx01(D$NPHI - (2.65 - D$RHOB) / 1.65)), 1, min, na.rm = TRUE)
  mud <- !D$wash & !D$ngt_bad & D$Vcl >= 0.45 & D$Vcl <= 0.75 & is.finite(D$DT) & is.finite(D$lnILD)
  for (v in c("DT", "NPHI", "lnILD", "RHOB")) {
    lm_v <- lm(D[[v]][mud] ~ D$z[mud])
    D[[paste0(v, "_dt")]] <- D[[v]] - coef(lm_v)[2] * (D$z - mean(D$z))
  }
  fine_ok <- !D$wash & !D$ngt_bad & D$Vcl >= 0.35 & is.finite(D$ILD) & D$ILD > 0
  comb_d <- log10(D$ILD) - 2.5 * D$RHOB
  lm_d <- lm(comb_d ~ D$z, subset = fine_ok)
  D$dlr_dt <- comb_d - (coef(lm_d)[1] + coef(lm_d)[2] * D$z)
  D$dlr_dt <- D$dlr_dt - quantile(D$dlr_dt[fine_ok], 0.10, na.rm = TRUE)
  D$mud <- mud
  D$fine_ok <- fine_ok
  D
}

# Shared 9-log PCA, 5-cluster electrofacies, smooth 405-kyr phase stacks & multi-order U-free INPEFA ####
build_facies_inpefa_obj <- function(D, am, z_s12 = 3191.0) {
  suppressPackageStartupMessages(library(mclust))
  q_ <- function(...) suppressMessages(suppressWarnings(...))
  tn_ml <- function(x, lo, hi, roll = 10^10, xmax = 1 / 50)
    q_(taner(x, flow = 1 / hi, fhigh = 1 / lo, roll = roll, xmax = xmax, addmean = FALSE,
        genplot = FALSE, verbose = FALSE))
  hb_ml <- function(x) q_(hilbert(x, genplot = FALSE, verbose = FALSE))

  pca_cols <- c("CGR_calc", "Th", "K", "U", "RHOB_dt", "NPHI_dt", "PEF", "DT_dt", "lnILD_dt")
  ok_g <- !D$wash & !D$ngt_bad & complete.cases(D[, pca_cols])
  X_all <- scale(D[, pca_cols], center = colMeans(D[ok_g, pca_cols]),
      scale = apply(D[ok_g, pca_cols], 2, sd))
  pc_g <- prcomp(X_all[ok_g, ], center = FALSE, scale. = FALSE)
  ve <- 100 * pc_g$sdev^2 / sum(pc_g$sdev^2)
  # Orient PC1 (+clay/CGR), PC2 (+organic anoxia: +U and +lnILD), PC3 (+dense carbonate/evaporite: +RHOB)
  sgn <- c(
    if (pc_g$rotation["CGR_calc", 1] < 0) -1 else 1,
    if (pc_g$rotation["U", 2] < 0) -1 else 1,
    if (pc_g$rotation["RHOB_dt", 3] < 0) -1 else 1
  )
  rot3 <- sweep(pc_g$rotation[, 1:3], 2, sgn, "*")
  ld3 <- sweep(rot3, 2, pc_g$sdev[1:3], "*")
  rownames(ld3) <- pca_cols
  colnames(ld3) <- c("PC1", "PC2", "PC3")
  SC <- X_all %*% rot3
  colnames(SC) <- c("PC1", "PC2", "PC3")
  D$PC1 <- SC[, 1]; D$PC2 <- SC[, 2]; D$PC3 <- SC[, 3]

  # Equal-covariance 6-cluster GMM on raw PC1-PC3 (EEE, G = 6; equal covariance prevents wide high-variance tails
  # from misclassifying low-U tight resistive/evaporite beds as anoxic shale: 0 low-U leaks, min U = 6.65 ppm in F6)
  SC_raw <- X_all %*% pc_g$rotation[, 1:3]
  set.seed(42)
  hcp_g <- hc(SC_raw[ok_g, ], modelName = "EII")
  mod_g <- Mclust(SC_raw[ok_g, ], G = 6, modelNames = "EEE", initialization = list(hcPairs = hcp_g), verbose = FALSE)
  G <- mod_g$G
  sg <- D[ok_g, ]
  med_raw <- sapply(1:G, function(g) {
    i <- mod_g$classification == g
    c(CGR = median(sg$CGR_calc[i]), Uppm = median(sg$Uppm[i]),
      RHOB = median(sg$RHOB_dt[i]), ILD = median(sg$ILD[i]))
  })
  # Deterministic ordering F1..F6 from arid evaporite / ephemeral mudstone to anoxic deep-lake shale:
  i6 <- which.max(med_raw["Uppm", ])
  rem <- setdiff(seq_len(G), i6)
  i1 <- rem[which.min(med_raw["CGR", rem])]
  rem <- setdiff(rem, i1)
  i3 <- rem[which.min(med_raw["RHOB", rem])]
  rem <- setdiff(rem, i3)
  i2 <- rem[which.min(med_raw["Uppm", rem])]
  rem <- setdiff(rem, i2)
  rem <- rem[order(med_raw["ILD", rem])]
  ord_f <- c(i1, i2, i3, rem[1], rem[2], i6)
  D$fac <- NA_integer_
  D$fac[ok_g] <- match(mod_g$classification, ord_f)
  ok_sc <- complete.cases(SC_raw)
  pr_all <- matrix(NA_real_, nrow(D), G)
  pr_all[ok_sc, ] <- predict(mod_g, newdata = SC_raw[ok_sc, ])$z[, ord_f]
  D$fac_all <- NA_integer_
  D$fac_all[ok_sc] <- max.col(pr_all[ok_sc, ])
  D$fac_exp <- as.numeric(pr_all %*% seq_len(G))
  fac_n <- as.integer(table(factor(D$fac[ok_g], levels = seq_len(G))))

  # Multi-log uranium-free water-balance composite (washout-screened standardised mean of dlr_dt, lnILD_dt, -RHOB_dt, lnThK)
  g_wb <- !D$wash & !D$ngt_bad
  zg_wb <- function(v) (v - mean(v[g_wb], na.rm = TRUE)) / sd(v[g_wb], na.rm = TRUE)
  D$wb_comp <- rowMeans(cbind(zg_wb(D$dlr_dt), zg_wb(D$lnILD_dt), zg_wb(-D$RHOB_dt), zg_wb(D$lnThK)), na.rm = TRUE)

  # 1-kyr time grid & 405-kyr filters (strict washout-screened interpolation for pad-tool / composite proxies)
  t1 <- seq(0, floor(max(D$t)), by = 1)
  mk1 <- function(v) {
    sel <- is.finite(v)
    cbind(t1, approx(D$t[sel], v[sel], t1, rule = 2)$y)
  }
  mk1_g <- function(v) {
    sel <- !D$wash & !D$ngt_bad & is.finite(v)
    cbind(t1, approx(D$t[sel], v[sel], t1, rule = 2)$y)
  }
  u405 <- tn_ml(mk1(D$U), 305, 505)
  dlr405 <- tn_ml(mk1_g(D$dlr_dt), 305, 505)
  wb405 <- tn_ml(mk1_g(D$wb_comp), 305, 505)
  nrh405 <- tn_ml(mk1_g(-D$RHOB_dt), 305, 505)
  u100 <- tn_ml(mk1(D$U), 85, 135)
  u100_e405 <- tn_ml(hb_ml(u100), 305, 505)
  fexp_405 <- tn_ml(mk1(D$fac_exp), 305, 505)
  ii_in <- 250:(length(t1) - 250)
  r_fac405 <- cor(fexp_405[ii_in, 2], u405[ii_in, 2])
  r_dlr405 <- cor(dlr405[ii_in, 2], u405[ii_in, 2])
  r_wb405  <- cor(wb405[ii_in, 2],  u405[ii_in, 2])
  r_nrh405 <- cor(nrh405[ii_in, 2], u405[ii_in, 2])

  # Phase mapping (0 deg = max, increasing forward in geological time toward younger)
  ph_fn <- function(tser, vser) {
    okp <- is.finite(vser); tser <- tser[okp]; vser <- vser[okp]
    ex <- which(diff(sign(diff(vser))) != 0) + 1
    et <- tser[ex]; ev <- ifelse(diff(sign(diff(vser)))[ex - 1] < 0, 0, 180)
    oo <- order(-et); et <- et[oo]; ev <- ev[oo]
    cu <- ev[1]
    for (k in 2:length(ev)) cu[k] <- cu[k - 1] + ifelse(ev[k] == ev[k - 1], 360, 180)
    function(t) approx(-et, cu, -t)$y %% 360
  }
  ph_u4 <- ph_fn(u405[, 1], u405[, 2])
  ph_em <- ph_fn(u100_e405[, 1], u100_e405[, 2])

  # Electrofacies 405-kyr phase stacks & circular-shift Cramer's V
  # Use 250-kyr edge for single-filtered 405-kyr sqrt(U) and 500-kyr edge for double-filtered ~100-kyr Hilbert envelope
  in_int <- D$t >= 250 & D$t <= max(D$t) - 250 & ok_g
  in_env <- D$t >= 500 & D$t <= max(D$t) - 500 & ok_g
  bins30 <- seq(0, 360, 30)
  fs_u <- 100 * prop.table(table(cut(ph_u4(D$t[in_int]), bins30, include.lowest = TRUE),
      factor(D$fac[in_int], seq_len(G))), 1)
  fs_e <- 100 * prop.table(table(cut(ph_em(D$t[in_env]), bins30, include.lowest = TRUE),
      factor(D$fac[in_env], seq_len(G))), 1)
  ss_cv <- function(a, b) {
    tb <- table(a, b)
    e <- outer(rowSums(tb), colSums(tb)) / sum(tb)
    sqrt(sum((tb - e)^2 / pmax(e, 1e-12)) / (sum(tb) * (min(dim(tb)) - 1)))
  }
  calc_cv_vec <- function(fv, tv, pfn) {
    oo <- order(-tv)
    fv <- fv[oo]; qv <- cut(pfn(tv[oo]), c(0, 90, 180, 270, 360), include.lowest = TRUE)
    Vo <- ss_cv(fv, qv); nv <- length(fv); set.seed(1)
    Vn <- replicate(999, { sh <- sample(80:(nv - 80), 1); ss_cv(fv[c((sh + 1):nv, 1:sh)], qv) })
    c(V = Vo, p = (1 + sum(Vn >= Vo)) / 1000)
  }
  cv_u <- calc_cv_vec(D$fac[in_int], D$t[in_int], ph_u4)
  cv_e <- calc_cv_vec(D$fac[in_env], D$t[in_env], ph_em)

  # Smooth periodic circular von Mises kernel curves (3-deg grid) + exact 30-deg bin means (aligned to Facies/Tracts bars)
  grid_deg <- seq(0, 360, by = 3)
  grid_rad <- grid_deg * pi / 180
  ph_in_deg <- ph_u4(D$t[in_int])
  th_in <- ph_in_deg * pi / 180
  ok_th <- is.finite(th_in)
  W_vm <- exp(14 * cos(outer(grid_rad, th_in[ok_th], "-")))
  b30_fac <- cut(ph_in_deg[ok_th], bins30, include.lowest = TRUE)
  mk_vm <- function(vec) {
    y <- zsc(vec[in_int])[ok_th]
    oky <- is.finite(y); Wy <- W_vm[, oky, drop = FALSE]; yy <- y[oky]
    ws <- rowSums(Wy); mu <- as.numeric((Wy %*% yy) / ws)
    bm <- as.numeric(tapply(y, b30_fac, mean, na.rm = TRUE))
    list(mean = mu, bin_mid = bins30[-1] - 15, bin_mean = bm)
  }
  vm405 <- list(
    grid = grid_deg,
    U = mk_vm(D$U),
    dlr = mk_vm(D$dlr_dt),
    nRHOB = mk_vm(-D$RHOB_dt),
    ThK = mk_vm(D$lnThK)
  )

  # Multi-order uranium-free INPEFA & systems tracts
  ss_inpefa <- function(v, p = 10) {
    x <- (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE); x[!is.finite(x)] <- 0
    a <- ar(x, aic = FALSE, order.max = p, method = "burg")
    pr <- rep(NA_real_, length(x))
    for (i in (p + 1):length(x)) pr[i] <- sum(a$ar * (x[(i - 1):(i - p)] - a$x.mean)) + a$x.mean
    e <- x - pr; e[is.na(e)] <- 0; cumsum(e)
  }
  zz <- function(y, h) {
    n <- length(y); hi <- lo <- 1; trend <- 0; piv <- integer(0); typ <- character(0)
    for (i in 2:n) {
      if (y[i] > y[hi]) hi <- i
      if (y[i] < y[lo]) lo <- i
      if (trend >= 0 && y[hi] - y[i] >= h && (trend == 1 || hi < i)) {
        piv <- c(piv, hi); typ <- c(typ, "max"); trend <- -1; lo <- i
      } else if (trend <= 0 && y[i] - y[lo] >= h) {
        piv <- c(piv, lo); typ <- c(typ, "min"); trend <- 1; hi <- i
      }
    }
    if (!length(piv)) return(data.frame(i = integer(0), type = character(0)))
    data.frame(i = piv, type = typ)[order(piv), ]
  }
  ml_hp <- function(t_asc, v_asc, P) {
    dt <- median(diff(t_asc)); v <- v_asc - mean(v_asc, na.rm = TRUE); v[!is.finite(v)] <- 0
    n <- length(v); f <- fft(v); fr <- c(0:(n %/% 2), -((n - n %/% 2 - 1):1)) / (n * dt)
    f[abs(fr) < 1 / P] <- 0; Re(fft(f, inverse = TRUE)) / n
  }
  ss_tracts <- function(v, I, h, w = 21) {
    gs <- as.numeric(stats::filter(v, rep(1, w) / w)); gs[is.na(gs)] <- v[is.na(gs)]
    P <- zz(I, h); st <- rep(NA_character_, length(v)); sf <- data.frame()
    if (nrow(P) < 2) return(list(st = st, sf = sf, Z = P))
    if (P$i[1] > 1) {
      seg <- 1:P$i[1]
      if (P$type[1] == "max") { m <- seg[which.max(gs[seg])]; st[1:m] <- "TST"; st[m:P$i[1]] <- "HST" }
      else                    { m <- seg[which.min(gs[seg])]; st[1:m] <- "FSST"; st[m:P$i[1]] <- "LST" }
    }
    for (k in seq_len(nrow(P) - 1)) {
      a <- P$i[k]; b <- P$i[k + 1]; seg <- a:b
      if (P$type[k] == "max") {
        m <- seg[which.min(gs[seg])]; st[a:m] <- "FSST"; st[m:b] <- "LST"
        sf <- rbind(sf, data.frame(i = c(a, m), s = c("SB", "CC")))
      } else {
        m <- seg[which.max(gs[seg])]; st[a:m] <- "TST"; st[m:b] <- "HST"
        sf <- rbind(sf, data.frame(i = c(a, m), s = c("T", "MFS")))
      }
    }
    last_i <- tail(P$i, 1); last_tp <- tail(P$type, 1)
    sf <- rbind(sf, data.frame(i = last_i, s = ifelse(last_tp == "max", "SB", "T")))
    if (last_i < length(v)) {
      seg <- last_i:length(v)
      if (last_tp == "max") { m <- seg[which.min(gs[seg])]; st[last_i:m] <- "FSST"; st[m:length(v)] <- "LST" }
      else                  { m <- seg[which.max(gs[seg])]; st[last_i:m] <- "TST";  st[m:length(v)] <- "HST" }
    }
    list(st = st, sf = sf[order(sf$i), ], Z = P)
  }

  t2_asc <- seq(0, floor(max(D$t)), by = 2); t2_bt <- rev(t2_asc)
  t_s12 <- approx(am[, 1], am[, 4], z_s12, rule = 2)$y
  rels <- seq(0.02, 0.34, by = 0.005)
  mk2_col <- function(col, gauge = TRUE) {
    v <- D[[col]]
    sel <- if (gauge) (!D$wash & !D$ngt_bad & is.finite(v)) else is.finite(v)
    approx(D$t[sel], v[sel], t2_asc, rule = 2)$y
  }
  scan_specs <- list(
    list(nm = "U-free composite",     col = "wb_comp",  sgn =  1, gauge = TRUE,  colr = "#1a1a1a", lty = 1, lwd = 2.3),
    list(nm = "\u221aU",              col = "U",        sgn =  1, gauge = FALSE, colr = "#b2182b", lty = 1, lwd = 1.9),
    list(nm = "ln ILD (U-free)",      col = "lnILD_dt", sgn =  1, gauge = TRUE,  colr = "#d95f02", lty = 1, lwd = 1.6),
    list(nm = "\u0394log R (U-free)", col = "dlr_dt",   sgn =  1, gauge = TRUE,  colr = "#8c510a", lty = 2, lwd = 1.5),
    list(nm = "\u2212RHOB (U-free)",  col = "RHOB_dt",  sgn = -1, gauge = TRUE,  colr = "#2166ac", lty = 1, lwd = 1.6),
    list(nm = "CGR (U-free)",         col = "CGR",      sgn =  1, gauge = FALSE, colr = "#1b7837", lty = 1, lwd = 1.5)
  )
  scan_curves <- lapply(scan_specs, function(sp) {
    v_asc <- sp$sgn * mk2_col(sp$col, sp$gauge)
    I_hp <- ss_inpefa(rev(ml_hp(t2_asc, v_asc, 1500)), p = 10); rng <- diff(range(I_hp))
    sapply(rels, function(r) {
      Z <- zz(I_hp, r * rng); tm <- sort(t2_bt[Z$i[Z$type == "max"]])
      if (length(tm) > 2) median(diff(tm)) else NA_real_
    })
  })
  # Primary 4th-order, 3rd-order & 5th-order INPEFA built on the uranium-free multi-log composite (gauge-hole)
  v_wb_asc <- mk2_col("wb_comp", TRUE)
  v4_wb <- rev(ml_hp(t2_asc, v_wb_asc, 1200))
  I4_ild <- ss_inpefa(v4_wb, p = 10)
  d4_scan <- sapply(seq(0.05, 0.50, 0.01), function(r) {
    Z <- zz(I4_ild, r * diff(range(I4_ild))); tm <- sort(t2_bt[Z$i[Z$type == "max"]])
    if (length(tm) > 3) median(diff(tm)) else NA_real_
  })
  r4_best <- seq(0.05, 0.50, 0.01)[which.min(abs(log(d4_scan / 405)))]
  tr4_ild <- ss_tracts(v4_wb, I4_ild, h = r4_best * diff(range(I4_ild)), w = 21)
  Z4 <- tr4_ild$Z

  # Circular mean phases of 4th-order SB, T, MFS & 12-bin systems-tract phase stacks
  cmean_ray <- function(deg) {
    rad <- deg * pi / 180; rad <- rad[is.finite(rad)]; n <- length(rad)
    C <- mean(cos(rad)); S <- mean(sin(rad)); R <- sqrt(C^2 + S^2)
    ang <- (atan2(S, C) * 180 / pi) %% 360
    Zv <- n * R^2
    pv <- exp(-Zv) * (1 + (2 * Zv - Zv^2) / (4 * n) - (24 * Zv - 132 * Zv^2 + 76 * Zv^3 - 9 * Zv^4) / (288 * n^2))
    c(n = n, mean = ang, R = R, p = pmax(pmin(pv, 1), 0))
  }
  sf4 <- tr4_ild$sf; sf4$t <- t2_bt[sf4$i]
  sf4_in <- sf4[sf4$t >= 250 & sf4$t <= max(t1) - 250, ]
  sf_ph_u4 <- t(sapply(c("SB", "T", "MFS"), function(s) cmean_ray(ph_u4(sf4_in$t[sf4_in$s == s]))))
  in_tr <- t2_bt >= 250 & t2_bt <= max(t1) - 250 & !is.na(tr4_ild$st)
  in_tr_e <- t2_bt >= 500 & t2_bt <= max(t1) - 500 & !is.na(tr4_ild$st)
  st_fac <- factor(tr4_ild$st[in_tr], levels = c("FSST", "LST", "TST", "HST"))
  st_fac_e <- factor(tr4_ild$st[in_tr_e], levels = c("FSST", "LST", "TST", "HST"))
  tr_u <- 100 * prop.table(table(cut(ph_u4(t2_bt[in_tr]), bins30, include.lowest = TRUE), st_fac), 1)
  tr_e <- 100 * prop.table(table(cut(ph_em(t2_bt[in_tr_e]), bins30, include.lowest = TRUE), st_fac_e), 1)
  cv_tr_u <- calc_cv_vec(st_fac, t2_bt[in_tr], ph_u4)
  cv_tr_e <- calc_cv_vec(st_fac_e, t2_bt[in_tr_e], ph_em)

  # 3rd-order & 5th-order hierarchies (for SI Fig. S15) on the exact same uranium-free composite
  lp3_bt <- rev(v_wb_asc - mean(v_wb_asc) - ml_hp(t2_asc, v_wb_asc, 800))
  dv3 <- diff(sign(diff(lp3_bt)))
  lpx3 <- rbind(data.frame(i = which(dv3 < 0) + 1, type = "max"),
                data.frame(i = which(dv3 > 0) + 1, type = "min"))
  Z3_list <- lapply(seq_len(nrow(lpx3)), function(k) {
    c4 <- Z4[Z4$type == lpx3$type[k], ]
    data.frame(i = c4$i[which.min(abs(t2_bt[c4$i] - t2_bt[lpx3$i[k]]))], type = lpx3$type[k])
  })
  Z3 <- do.call(rbind, Z3_list); Z3 <- Z3[!duplicated(Z3$i), ]; Z3 <- Z3[order(Z3$i), ]
  Z3 <- Z3[c(TRUE, Z3$type[-1] != Z3$type[-nrow(Z3)]), ]

  v5_wb <- rev(ml_hp(t2_asc, v_wb_asc, 270))
  I5_ild <- ss_inpefa(v5_wb, p = 10)
  e100_wb <- tn_ml(mk1_g(D$wb_comp), 80, 140)
  ze5 <- zz(e100_wb[, 2], 0.05 * sd(e100_wb[, 2]))
  md5 <- e100_wb[ze5$i[ze5$type == "max"], 1]
  gap5 <- pmin(c(Inf, diff(md5)), c(diff(md5), Inf)); hw5 <- 0.4 * gap5
  pick5 <- sapply(seq_along(md5), function(ii) {
    k <- which(abs(t2_bt - md5[ii]) <= hw5[ii])
    k[which.max(I5_ild[k])]
  })
  for (b in Z4$i[Z4$type == "max"]) {
    j <- which.min(abs(t2_bt[pick5] - t2_bt[b]))
    if (abs(t2_bt[pick5[j]] - t2_bt[b]) <= hw5[j]) pick5[j] <- b else pick5 <- c(pick5, b)
  }
  ix5 <- sort(unique(pick5))
  Z5_list <- lapply(seq_len(length(ix5) - 1), function(k) {
    a <- ix5[k]; b <- ix5[k + 1]; m <- (a:b)[which.min(I5_ild[a:b])]
    data.frame(i = c(a, m), type = c("max", "min"))
  })
  Z5 <- rbind(do.call(rbind, Z5_list), data.frame(i = tail(ix5, 1), type = "max"))

  # Temporal electrofacies shares with Gaussian weights: sd = 40 kyr / sqrt(12) (same variance as a 40-kyr
  # equal-weight window, about the time spanned by 5 m at the 12 cm/kyr mean rate), cut at 3 sd
  tw_grid <- seq(0, floor(max(D$t)), by = 2)
  sd_tw <- 40 / sqrt(12)
  ok_tw <- !is.na(D$fac_all)
  t_tw <- D$t[ok_tw]
  f_tw <- D$fac_all[ok_tw]
  F_time <- matrix(NA_real_, length(tw_grid), G)
  for (g in seq_along(tw_grid)) {
    d <- t_tw - tw_grid[g]
    w <- exp(-0.5 * (d / sd_tw)^2)
    w[abs(d) > 3 * sd_tw] <- 0
    if (sum(w > 0) >= 3) {
      for (k in seq_len(G)) {
        F_time[g, k] <- 100 * sum(w * (f_tw == k)) / sum(w)
      }
    }
  }

  list(D = D, ok_g = ok_g, ve = ve, ld3 = ld3, SC = SC, fac_n = fac_n,
       t1 = t1, t2_bt = t2_bt, t_s12 = t_s12,
       u405 = u405, dlr405 = dlr405, wb405 = wb405, nrh405 = nrh405, u100 = u100, u100_e405 = u100_e405,
       fexp_405 = fexp_405, r_fac405 = r_fac405, r_dlr405 = r_dlr405, r_wb405 = r_wb405, r_nrh405 = r_nrh405,
       ph_u4 = ph_u4, ph_em = ph_em, fs_u = fs_u, fs_e = fs_e, cv_u = cv_u, cv_e = cv_e,
       vm405 = vm405, tw_grid = tw_grid, F_time = F_time,
       rels = rels, scan_specs = scan_specs, scan_curves = scan_curves,
       I4_ild = I4_ild, tr4_ild = tr4_ild, sf4 = sf4, sf_ph_u4 = sf_ph_u4,
       tr_u = tr_u, tr_e = tr_e, cv_tr_u = cv_tr_u, cv_tr_e = cv_tr_e,
       Z3 = Z3, Z4 = Z4, Z5 = Z5)
}
