# Supplementary Fig. 1: gamma-ray and uranium logs of Inner Moray Firth wells hung on the Achanarras fish bed ####
# Run from the repository root: Rscript R/10_figure_s1_wells.R [folder with the neighbouring-well LAS files]
# Inputs: data/neighbour_wells/S1_logs.csv and data/neighbour_wells/marshall2019_table2_picks_ss.csv (tops of
# Marshall et al. 2019, m subsea). When a folder with the NDR LAS files is given (layout as in the Devonian_wells
# database: <folder>/<well>/LAS_joined/<file>.las), S1_logs.csv is rebuilt from the LAS files first.
# Output: figures/FigS01_correlation_AFB (PNG, editable SVG and PDF; optional LZW TIFF), portrait 180 x 240 mm.

source(file.path("R", "00_setup.R"))
source(file.path("R", "figure_helpers.R"))
nb_dir <- file.path(data_dir, "neighbour_wells")
dir.create(nb_dir, showWarnings = FALSE, recursive = TRUE)
mt <- read.csv(file.path(nb_dir, "marshall2019_table2_picks_ss.csv"))

# Wells (left to right), LAS files, distances from 12/13-1 (km) and the datum of each well ####
wells <- c("12/13-1", "12/14-1", "12/18-1", "12/23-1", "11/25-2", "12/21-2", "12/29-2", "18/3-1", "12/27-2", "12/26-3",
    "12/28-2", "11/30A-10")
las_files <- c(`12/13-1` = "12_13-_1_jwl_JWL_FILE_1679409.las", `12/14-1` = "12_14-1/LAS_joined/12_14-_1_jwl_JWL_FILE_1679410.las",
    `12/18-1` = "12_18-1/LAS_joined/12_18-_1_jwl_JWL_FILE_304169037.las",
    `12/23-1` = "12_23-1/LAS_joined/12_23-_1_jwl_JWL_FILE_311426389.las", `11/25-2` = "11_25-_2_jwl_JWL_FILE_304169562.las",
    `12/21-2` = "12_21-2/LAS_joined/12_21-_2_jwl_JWL_FILE_304167755.las",
    `12/29-2` = "12_29-2/LAS_joined/12_29-_2_jwl_JWL_FILE_311426506.las",
    `18/3-1` = "18_03-1/LAS_joined/18_03-_1_jwl_JWL_FILE_311428537.las",
    `12/27-2` = "12_27-2/LAS_joined/12_27-_2_jwl_JWL_FILE_312137418.las",
    `12/26-3` = "12_26-3/LAS_joined/12_26-_3_jwl_JWL_FILE_235235631.las",
    `12/28-2` = "12_28-2/LAS_joined/12_28-_2_jwl_JWL_FILE_311426458.las",
    `11/30A-10` = "11_30a-10/LAS_joined/11_30a-_10_jwl_JWL_FILE_312137283.las")
dist_km <- c(`12/13-1` = 0, `12/14-1` = 12, `12/18-1` = 7, `12/23-1` = 25, `11/25-2` = 48, `12/21-2` = 48, `12/29-2` = 57,
    `18/3-1` = 62, `12/27-2` = 50, `12/26-3` = 57, `12/28-2` = 54, `11/30A-10` = 57)
# 12/14-1 has no Achanarras pick: hung 356.6 m below its top Orcadia pick (the thickness in 12/13-1)
datum <- function(w) {
  m <- mt[mt$well == w, ]
  if (w == "12/14-1") {
    return(m$upper_orcadia + 356.6)
  }
  m$achanarras
}
win <- c(-700, 600)

# Optional: rebuild the log extract from the LAS files ####
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  las_dir <- args[1]
  las_unit <- function(file) {
    s <- grep("^\\s*STRT", readLines(file, n = 60, warn = FALSE), value = TRUE, ignore.case = TRUE)[1]
    u <- tolower(sub("^\\s*STRT\\s*\\.\\s*([A-Za-z]*).*$", "\\1", s))
    if (u %in% c("m", "meters", "metres")) {
      return(1)
    }
    0.3048
  }
  # Deviation surveys of the two deviated wells (MD -> TVD subsea, m)
  p72 <- read.table(text = grep("^D", readLines(file.path(las_dir, "12_18-1", "documents", "deviation_checkshot",
      "12_18-_1_wdd_WDD_FILE_1690274.p72")), value = TRUE))
  dev_csv <- file.path(data_dir, "well_11-25-2", "dev_11-25-2.csv")
  if (file.exists(dev_csv)) {
    dv <- read.csv(dev_csv)
    dv <- suppressWarnings(data.frame(md = as.numeric(dv$MD), ss = as.numeric(dv$TVDSS)))
    dv <- dv[complete.cases(dv), ]
  } else {
    warning("Deviation survey ", dev_csv, " not found; using vertical TVDSS = MD - KB for 11/25-2 ST1.")
    dv <- NULL
  }
  dev <- list(`12/18-1` = data.frame(md = p72$V2 * 0.3048, ss = p72$V10 * 0.3048), `11/25-2` = dv)
  out <- vector("list", length(wells))
  for (i in seq_along(wells)) {
    w <- wells[i]
    f <- file.path(las_dir, las_files[[w]])
    if (!file.exists(f)) {
      f <- file.path(raw_dir, basename(las_files[[w]]))
    }
    d <- read_las(f)
    md <- d[[1]] * las_unit(f)
    m <- mt[mt$well == w, ]
    if (!is.null(dev[[w]])) {
      zs <- approx(dev[[w]]$md, dev[[w]]$ss, md, rule = 2)$y
    } else {
      zs <- md - m$kb
    }
    gr <- if ("GR" %in% names(d)) { d$GR } else { rep(NA, nrow(d)) }
    u <- if ("URAN" %in% names(d)) { d$URAN } else { rep(NA, nrow(d)) }
    y <- zs - datum(w)
    k <- y >= win[1] - 5 & y <= win[2] + 5 & !(is.na(gr) & is.na(u))
    out[i] <- list(data.frame(well = w, z_afb = round(y[k], 2), GR = round(gr[k], 2), U = round(u[k], 3)))
  }
  write.csv(do.call(rbind, out), file.path(nb_dir, "S1_logs.csv"), row.names = FALSE)
}
lg <- read.csv(file.path(nb_dir, "S1_logs.csv"))

# Tops drawn as tie lines (Marshall et al. 2019) ####
top_col <- c(buchan = "#9a9890", eday_marl = "#2a78d6", mid_eday_sst = "#2a78d6", jog_fish_bed = "#6250d6",
    eday_flagstone = "#1baf7a", lower_eday_sst = "#1baf7a", upper_orcadia = "#eb6834", achanarras = "#d7191c",
    basement = "grey10")
top_lab <- c(buchan = "top Buchan", eday_marl = "top / base Eday Marl", jog_fish_bed = "John o' Groats fish bed",
    eday_flagstone = "top Eday Flagstone / L. Eday Sst", upper_orcadia = "top Orcadia",
    achanarras = "Achanarras fish bed", basement = "basement")
sm5 <- function(v) as.numeric(stats::filter(v, rep(1 / 5, 5), sides = 2))
# Square-root scales (as for sqrt(U) in the main text), so that the uranium-rich spikes (GR up to ~870 API, U up to
# ~70 ppm) stay inside the tracks: GR 0-900 API and U 0-81 ppm map onto 0-200
gx <- function(v) pmin(sqrt(pmax(v, 0)) / 30, 1) * 200
ux <- function(v) pmin(sqrt(pmax(v, 0)) / 9, 1) * 200

make_figure("FigS01_correlation_AFB", 240, function() {
  n <- length(wells)
  # Portrait near-full-page layout (180 x 240 mm): 12 identical-height horizontal well tracks
  # stacked top to bottom, depth relative to the Achanarras fish bed on the shared x-axis
  # (-700 m younger/shallower on left to +600 m older/deeper on right).
  # Reserve outer margins (oma) for left well names + GR (API) y-axis label, right U (ppm)
  # y-axis label, and bottom shared x-axis + legend so all 12 well panels have identical height.
  layout(matrix(seq_len(n), ncol = 1), heights = rep(1, n))
  par(oma = c(9.2, 7.7, 1.4, 4.6), cex = 1)
  ties <- vector("list", n)
  for (i in seq_len(n)) {
    w <- wells[i]
    d <- lg[lg$well == w, ]
    m <- mt[mt$well == w, ]
    par(mar = c(0.28, 0.3, 0.28, 0.3))
    plot(NA, xlim = win, ylim = c(0, 200), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
    dz <- datum(w)
    if (!is.na(m$upper_orcadia) && !is.na(m$achanarras)) {
      rect(m$upper_orcadia - dz, 0, m$achanarras - dz, 200, col = "#fbe5d6", border = NA)
    }
    if (!is.na(m$eday_marl)) {
      base_marl <- if (is.na(m$mid_eday_sst)) { m$eday_marl + 40 } else { m$mid_eday_sst }
      rect(m$eday_marl - dz, 0, base_marl - dz, 200, col = "#dce8f7", border = NA)
    }
    abline(v = seq(-600, 600, 100), col = "grey90", lwd = 0.5)
    has_u <- any(!is.na(d$U))
    if (has_u) {
      lines(d$z_afb, ux(sm5(d$U)), col = "#d7191c", lwd = 0.5)
    }
    lines(d$z_afb, gx(sm5(d$GR)), col = "grey5", lwd = 0.5)
    pk <- unlist(m[names(top_col)]) - dz
    pk <- pk[!is.na(pk) & pk >= win[1] & pk <= win[2]]
    for (nm in names(pk)) {
      segments(pk[nm], 0, pk[nm], 200, col = top_col[nm], lwd = 1.0, lty = 2)
    }
    ties[[i]] <- data.frame(
      top = names(pk),
      x = grconvertX(pk, "user", "ndc"),
      yb = grconvertY(0, "user", "ndc"),
      yt = grconvertY(200, "user", "ndc"),
      stringsAsFactors = FALSE
    )
    box(lwd = 0.55)

    # Left margin: well name (use canonical '11/25-2 ST1' display label; 'no U log' note where absent)
    w_disp <- if (w == "11/25-2") "11/25-2 ST1" else w
    mtext(w_disp, side = 2, line = 1.9, at = if (has_u) 105 else 132, font = 2, cex = 0.86, las = 1, adj = 1)
    if (!has_u) {
      mtext("no U log", side = 2, line = 1.9, at = 58, cex = 0.74, col = "grey45", las = 1, adj = 1)
    }

    # Left y-axis ticks & labels for GR (API, square-root scale: 0, 100, 400, 900)
    axis(2, at = gx(c(0, 100, 400, 900)), labels = FALSE, tcl = -0.18, lwd = 0.5)
    mtext("100", side = 2, line = 0.28, at = gx(100), cex = 0.70, las = 1)
    mtext("400", side = 2, line = 0.28, at = gx(400), cex = 0.70, las = 1)

    # Right y-axis ticks & labels for U (ppm, square-root scale: 0, 10, 40, 81) on wells with U
    if (has_u) {
      axis(4, at = ux(c(0, 10, 40, 81)), labels = FALSE, tcl = -0.18, col = "#d7191c", lwd = 0.5)
      mtext("10", side = 4, line = 0.28, at = ux(10), cex = 0.70, las = 1, col = "#d7191c")
      mtext("40", side = 4, line = 0.28, at = ux(40), cex = 0.70, las = 1, col = "#d7191c")
    }

    # Top orientation & scale headers
    if (i == 1) {
      mtext("GR (API)", side = 3, line = 0.30, at = win[1] - 15, adj = 1, cex = 0.82)
      mtext("U (ppm)", side = 3, line = 0.30, at = win[2] + 15, adj = 0, cex = 0.82, col = "#d7191c")
      mtext("Younger (shallower)", side = 3, line = 0.30, at = win[1] + 15, adj = 0, cex = 0.78, col = "grey35")
      mtext("Older (deeper)", side = 3, line = 0.30, at = win[2] - 15, adj = 1, cex = 0.78, col = "grey35")
    }

    # Shared depth x-axis directly below the 12th track (in outer bottom margin)
    if (i == n) {
      axis(1, at = seq(-600, 600, 200), las = 1, tcl = -0.25, mgp = c(1.6, 0.45, 0), lwd = 0.55, cex.axis = 0.88)
      axis(1, at = seq(-700, 600, 100), labels = FALSE, tcl = -0.14, lwd = 0.45)
      mtext("Depth relative to the Achanarras fish bed (m, TVD subsea)", side = 1, line = 1.95, cex = 0.95)
    }
  }

  # Outer vertical y-axis titles on BOTH sides (left = Gamma-ray, right = Uranium)
  mtext("Gamma-ray, GR (API, square-root scale)", side = 2, outer = TRUE, line = 6.3, cex = 0.92, las = 0)
  mtext("Uranium, U (ppm, square-root scale)", side = 4, outer = TRUE, line = 2.6, cex = 0.92, las = 0, col = "#d7191c")

  # Overlay full-device canvas for inter-well tie lines and bottom legend
  par(oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), fig = c(0, 1, 0, 1), new = TRUE)
  plot.new()
  plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  for (i in seq_len(n - 1)) {
    a <- ties[[i]]
    b <- ties[[i + 1]]
    for (tp in intersect(a$top, b$top)) {
      segments(a$x[a$top == tp], a$yb[a$top == tp], b$x[b$top == tp], b$yt[b$top == tp],
               col = top_col[tp], lwd = 0.9, xpd = NA)
    }
  }

  # Centered full-width legend at the bottom (zero clipping)
  leg <- c("GR (sqrt, 0-900 API)", "U (sqrt, 0-81 ppm)", top_lab, "Orcadia Formation", "Eday Marl Formation")
  legend(x = 0.5, y = 0.055, xjust = 0.5, yjust = 0.5, leg,
      col = c("grey5", "#d7191c", top_col[names(top_lab)], "#fbe5d6", "#dce8f7"),
      lty = c(1, 1, rep(2, length(top_lab)), NA, NA),
      lwd = c(1.1, 1.1, rep(1.1, length(top_lab)), NA, NA),
      pch = c(NA, NA, rep(NA, length(top_lab)), 15, 15),
      pt.cex = 1.8, ncol = 3, bty = "n", cex = 0.78, x.intersp = 0.6, y.intersp = 1.18, xpd = NA)
}, w = 180, ps = 10)
