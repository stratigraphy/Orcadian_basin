# ==============================================================================
# R/12_fig08_lake_model.R
# Reproducible pure-vector builder for Figure 8 (Conceptual astronomical forcing
# and lacustrine redox/uranium model of the Middle Devonian Orcadian Lake,
# modified after Marshall & Hewett 2003).
#
# Run from the repository root: Rscript R/12_fig08_lake_model.R
# Inputs:
#   - data/artwork/Lake_setting_base.svg
#   - data/gis/Orcadian_Basin_Devonian_GIS.gpkg (layers ks2021_385Ma_CM, ks2021_385Ma_CS)
#   - data/modern_coast_385Ma_scotese2018.rds
# Output: figures/Fig08_lake_model (editable SVG, vector PDF and 600-dpi PNG).
# ==============================================================================

source(file.path("R", "00_setup.R"))
source(file.path("R", "figure_helpers.R"))
need_pkg("sf")
suppressPackageStartupMessages(library(sf))

if (!should_draw("Fig08_lake_model")) {
  quit(save = "no", status = 0)
}

# ------------------------------------------------------------------------------
# Reusable pure-vector 3D orthographic palaeogeographic globe generator (SVG)
# ------------------------------------------------------------------------------
make_orbital_globe_svg_group <- function(
    site_plat     = -18.679,
    site_plon     = -1.940,
    lon0          = 10,
    r_svg         = 31.9,
    gpkg_path     = file.path(gis_dir, "Orcadian_Basin_Devonian_GIS.gpkg"),
    modern_lines  = NULL,
    group_id      = "ks385DevonianGlobe",
    show_equator  = TRUE,
    show_site     = TRUE,
    simplify_km   = 35
) {
  R_earth <- 6371000
  lat0 <- 0 # Equatorial orthographic ensures true N-S spin axis at (0, +/-r_svg)
  ortho_crs <- sprintf("+proj=ortho +lat_0=%g +lon_0=%g +R=%g +units=m +no_defs",
                       lat0, lon0, R_earth)

  project_ks_layer <- function(layer_name) {
    sf_use_s2(FALSE)
    g <- st_make_valid(st_read(gpkg_path, layer = layer_name, quiet = TRUE))
    sf_use_s2(TRUE)
    g <- st_make_valid(g)
    ctr  <- st_sfc(st_point(c(lon0, lat0)), crs = 4326)
    hemi <- st_buffer(ctr, dist = 9800000) # ~88.1 deg safely inside ortho limb
    gc   <- suppressWarnings(st_collection_extract(st_intersection(st_geometry(g), hemi), "POLYGON"))
    gc   <- gc[!st_is_empty(gc)]
    gp   <- st_transform(gc, ortho_crs)
    sf_use_s2(FALSE)
    gp   <- suppressWarnings(st_collection_extract(st_make_valid(gp), "POLYGON"))
    if (simplify_km > 0) gp <- st_simplify(gp, dTolerance = simplify_km * 1000, preserveTopology = TRUE)
    gp[!st_is_empty(gp)]
  }

  sfc_to_svg_paths <- function(sfc_obj, fill_col, stroke_col = "none", stroke_w = 0) {
    scale_f <- r_svg / R_earth
    paths <- character(0)
    for (i in seq_along(sfc_obj)) {
      geom  <- sfc_obj[[i]]
      polys <- if (inherits(geom, "POLYGON")) list(geom) else unclass(geom)
      for (poly in polys) {
        d_parts <- character(0)
        for (ring in poly) {
          if (!is.matrix(ring) || nrow(ring) < 4) next
          xs <-  ring[, 1] * scale_f
          ys <- -ring[, 2] * scale_f
          if (any(!is.finite(xs) | !is.finite(ys))) next
          coords <- sprintf("%.2f,%.2f", xs, ys)
          d_parts <- c(d_parts, paste0("M", coords[1], "L", paste(coords[-1], collapse = "L"), "Z"))
        }
        if (length(d_parts) > 0) {
          d_str <- paste(d_parts, collapse = " ")
          if (stroke_col == "none") {
            paths <- c(paths, sprintf('      <path fill="%s" fill-rule="evenodd" d="%s"/>', fill_col, d_str))
          } else {
            paths <- c(paths, sprintf('      <path fill="%s" fill-rule="evenodd" stroke="%s" stroke-width="%.2f" stroke-linejoin="round" d="%s"/>',
                                      fill_col, stroke_col, stroke_w, d_str))
          }
        }
      }
    }
    paste(paths, collapse = "\n")
  }

  cm_sf <- project_ks_layer("ks2021_385Ma_CM")
  cs_sf <- project_ks_layer("ks2021_385Ma_CS")

  cm_svg <- sfc_to_svg_paths(cm_sf, "#92C5F0", "none", 0)
  cs_svg <- sfc_to_svg_paths(cs_sf, "#6D5142", "#4a3529", 0.25)

  ml_svg <- ""
  if (!is.null(modern_lines) && length(modern_lines) > 0) {
    scale_f <- r_svg / R_earth
    segs <- character(0)
    for (xy in modern_lines) {
      if (nrow(xy) < 2) next
      idx <- unique(c(seq(1L, nrow(xy), by = 2L), nrow(xy)))
      xs <-  xy[idx, 1] * scale_f
      ys <- -xy[idx, 2] * scale_f
      if (any(!is.finite(xs) | !is.finite(ys))) next
      coords <- sprintf("%.2f,%.2f", xs, ys)
      segs <- c(segs, paste0("M", coords[1], "L", paste(coords[-1], collapse = "L")))
    }
    if (length(segs) > 0) {
      ml_svg <- sprintf('      <path fill="none" stroke="#1a120d" stroke-width="0.16" opacity="0.45" d="%s"/>',
                        paste(segs, collapse = " "))
    }
  }

  site_pt <- st_transform(st_sfc(st_point(c(site_plon, site_plat)), crs = 4326), ortho_crs)
  site_xy <- st_coordinates(site_pt) * (r_svg / R_earth)
  sx <-  unname(site_xy[1, 1])
  sy <- -unname(site_xy[1, 2])

  eq_svg <- if (show_equator) {
    sprintf('      <line x1="-%.1f" y1="0" x2="%.1f" y2="0" stroke="#ffffff" stroke-width="0.45" stroke-dasharray="2.2,1.8" opacity="0.55"/>',
            r_svg + 0.1, r_svg + 0.1)
  } else ""
  pt_svg <- if (show_site) {
    sprintf('      <circle cx="%.2f" cy="%.2f" r="1.85" fill="#d7191c" stroke="#ffffff" stroke-width="0.65"/>', sx, sy)
  } else ""

  list(
    group_svg = paste0(
      sprintf('  <g id="%s">\n', group_id),
      sprintf('    <circle cx="0" cy="0" r="%.1f" fill="url(#oceanGradKS)"/>\n', r_svg),
      '    <g clip-path="url(#ksGlobeClip)">\n',
      cm_svg, '\n',
      cs_svg, '\n',
      if (nzchar(ml_svg)) paste0(ml_svg, '\n') else '',
      if (nzchar(eq_svg)) paste0(eq_svg, '\n') else '',
      if (nzchar(pt_svg)) paste0(pt_svg, '\n') else '',
      '    </g>\n',
      sprintf('    <circle cx="0" cy="0" r="%.1f" fill="url(#globeShadeKS)" stroke="#16324d" stroke-width="0.75"/>\n', r_svg),
      '  </g>'
    ),
    site_xy = c(x = sx, y = sy),
    lon0    = lon0
  )
}

# ------------------------------------------------------------------------------
# Exact Marshall & Hewett (2003) dot & pebble texture helpers
# ------------------------------------------------------------------------------
point_in_poly <- function(px, py, poly_x, poly_y) {
  n <- length(poly_x)
  inside <- FALSE
  j <- n
  for (i in seq_len(n)) {
    yi <- poly_y[i]; yj <- poly_y[j]
    xi <- poly_x[i]; xj <- poly_x[j]
    if (((yi > py) != (yj > py)) && (px < (xj - xi) * (py - yi) / (yj - yi) + xi)) inside <- !inside
    j <- i
  }
  inside
}

is_clear_in_poly <- function(x, y, poly_x, poly_y, radii = c(1.0, 2.0), y_min = -Inf) {
  if (y < y_min || !point_in_poly(x, y, poly_x, poly_y)) return(FALSE)
  for (r in radii) {
    for (ang in seq(0, 7 * pi / 4, length.out = 8)) {
      px <- x + r * cos(ang); py <- y + r * sin(ang)
      if (py < y_min || !point_in_poly(px, py, poly_x, poly_y)) return(FALSE)
    }
  }
  TRUE
}

poly_str <- function(px, py) paste(sprintf("%.1f,%.1f", px, py), collapse = " ")
path_L   <- function(px, py) paste0("M ", sprintf("%.1f,%.1f", px[1], py[1]), " ",
                                    paste(sprintf("L %.1f,%.1f", px[-1], py[-1]), collapse = " "))

# ==============================================================================
# BUILD FIGURE 8 (Fig08_lake_model.svg / .pdf / .png)
# ==============================================================================
src <- file.path(art_dir, "Lake_setting_base.svg")
need_file(src, "Expected bundled base SVG artwork in data/artwork/Lake_setting_base.svg.")
gpkg_f <- file.path(gis_dir, "Orcadian_Basin_Devonian_GIS.gpkg")
need_file(gpkg_f, "Expected bundled GeoPackage in data/gis/Orcadian_Basin_Devonian_GIS.gpkg.")

ml_rds   <- file.path(data_dir, "modern_coast_385Ma_scotese2018.rds")
ml_lines <- if (file.exists(ml_rds)) readRDS(ml_rds) else NULL

globe_res <- make_orbital_globe_svg_group(
  site_plat    = -18.679,
  site_plon    = -1.940,
  lon0         = 10,
  r_svg        = 31.9,
  gpkg_path    = gpkg_f,
  modern_lines = ml_lines,
  group_id     = "ks385DevonianGlobe"
)

bez_pt <- function(P0, P1, P2, P3, t) {
  u <- 1 - t
  u^3 * P0 + 3 * u^2 * t * P1 + 3 * u * t^2 * P2 + t^3 * P3
}

xA_shore_L <- 179.1
xA_shore_R <- 408.4
yA_surf    <- 350.4
yA_oxy     <- 361.4
yA_floor   <- 379.4
yA_bot     <- 391.8
mA_bed     <- (295.6 - yA_surf) / (417.6 - 333.6)
mA_bot     <- (279.6 - yA_bot)  / (501.1 - 333.6)
yA_right_surf <- function(x) yA_surf + mA_bed * (x - 333.6)
yA_right_bot  <- function(x) yA_bot  + mA_bot * (x - 333.6)
yA_shore_R <- yA_right_surf(xA_shore_R)
xA_oxy_R   <- 389.0
yA_oxy_R   <- yA_right_surf(xA_oxy_R) + (yA_oxy - yA_surf)

P0_AL <- c(xA_shore_L, yA_surf); P1_AL <- c(184.8, 353.2); P2_AL <- c(190.6, 356.8); P3_AL <- c(196.0, yA_oxy)
t_AL_R0 <- uniroot(function(t) bez_pt(P0_AL, P1_AL, P2_AL, P3_AL, t)[2] - 355.4, c(0, 1))$root
pt_AL_R0 <- bez_pt(P0_AL, P1_AL, P2_AL, P3_AL, t_AL_R0)

P0_AR <- c(xA_shore_R, yA_shore_R); P1_AR <- c(403.5, 308.0); P2_AR <- c(396.0, 316.8); P3_AR <- c(xA_oxy_R, yA_oxy_R)
t_AR_R0 <- uniroot(function(t) { p <- bez_pt(P0_AR, P1_AR, P2_AR, P3_AR, t); (p[2] - yA_right_surf(p[1])) - 5.0 }, c(0, 1))$root
pt_AR_R0 <- bez_pt(P0_AR, P1_AR, P2_AR, P3_AR, t_AR_R0)

margin_pt_at_h <- function(x_top, y_top, x_bot, y_bot, h, y_surf_fn, m_bed) {
  dx <- x_bot - x_top; dy <- y_bot - y_top
  t <- (y_surf_fn(x_top) + h - y_top) / (dy - m_bed * dx)
  c(x = x_top + t * dx, y = y_top + t * dy)
}

build_right_sync_boundary <- function(x_top, y_top, x_bot, y_bot, h_vec, dx_shifts, y_surf_fn, m_bed) {
  xs <- c(x_top); ys <- c(y_top)
  for (k in seq_along(h_vec)) {
    p <- margin_pt_at_h(x_top, y_top, x_bot, y_bot, h_vec[k], y_surf_fn, m_bed)
    xs <- c(xs, p["x"] + dx_shifts[k])
    ys <- c(ys, p["y"] + m_bed * dx_shifts[k])
  }
  xs <- c(xs, x_bot); ys <- c(ys, y_bot)
  list(x = unname(xs), y = unname(ys))
}

congA_x <- c(72.8, 117.7, 93.5, 116.5, 95.0, 116.0, 96.5, 76.2)
congA_y <- c(364.2, 365.9, 371.4, 376.6, 381.8, 387.0, 391.8, 391.8)

smA_L_x <- c(pt_AL_R0[1], 164.0, 188.0, 160.0, 186.0, 158.0, 184.0, 162.0)
smA_L_y <- c(pt_AL_R0[2], 361.4, 365.9, 371.4, 376.6, 381.8, 387.0, 391.8)

amA_L_x <- c(196.0, 198.0, 182.0, 211.0, 186.0, 216.0, 192.0)
amA_L_y <- c(361.4, 365.9, 371.4, 376.6, 381.8, 387.0, 391.8)

xA_base_R <- 378.8
yA_base_R <- yA_right_bot(xA_base_R)

smA_R <- build_right_sync_boundary(
  x_top = pt_AR_R0[1], y_top = pt_AR_R0[2],
  x_bot = 373.5, y_bot = yA_right_bot(373.5),
  h_vec     = c(11.0, 15.5, 21.0, 26.2, 31.4, 36.6),
  dx_shifts = c(+4.2, -5.8, +5.0, -6.5, +4.4, -6.2),
  y_surf_fn = yA_right_surf, m_bed = mA_bed
)

amA_R <- build_right_sync_boundary(
  x_top = xA_oxy_R, y_top = yA_oxy_R,
  x_bot = 362.5, y_bot = yA_right_bot(362.5),
  h_vec     = c(15.5, 21.0, 26.2, 31.4, 36.6),
  dx_shifts = c(-0.8, +8.2, -3.2, +8.5, -2.5),
  y_surf_fn = yA_right_surf, m_bed = mA_bed
)

sandA_full_x <- c(108.6, 90.0, 107.1, 87.9, 114.4, 91.3, 117.7, 93.5, 116.5, 95.0, 116.0, 96.5, rev(smA_L_x), xA_shore_L, 152.0)
sandA_full_y <- c(342.7, 345.4, 347.4, 352.5, 355.4, 360.3, 365.9, 371.4, 376.6, 381.8, 387.0, 391.8, rev(smA_L_y), yA_surf, 347.8)

right_sandA_poly_x <- c(417.5, xA_shore_R, smA_R$x, xA_base_R, 398.2)
right_sandA_poly_y <- c(295.6, yA_shore_R, smA_R$y, yA_base_R, 328.5)

make_dots_in_poly <- function(px, py, x_start, y_vals, x_end, y_min = -Inf, x_skip_lt = -Inf, y_skip_le = -Inf, radii = c(1.0, 2.0)) {
  out <- character(0)
  for (idx in seq_along(y_vals)) {
    y <- y_vals[idx]
    x0 <- x_start + if (idx %% 2 == 1) 0 else 4.25
    for (x in seq(x0, x_end, by = 8.5)) {
      if (y <= y_skip_le && x < x_skip_lt) next
      if (is_clear_in_poly(x, y, px, py, radii = radii, y_min = y_min)) {
        out <- c(out,
          sprintf('\t\t\t<circle cx="%.1f" cy="%.1f" r="0.4"/>', x, y),
          sprintf('\t\t\t<circle class="st19" cx="%.1f" cy="%.1f" r="0.4"/>', x, y))
      }
    }
  }
  paste(out, collapse = "\n")
}

make_circs_in_poly <- function(px, py, x_start, y_vals, x_end, radii = c(1.0, 1.8)) {
  out <- character(0)
  for (idx in seq_along(y_vals)) {
    y <- y_vals[idx]
    x0 <- x_start + if (idx %% 2 == 1) 0 else 4.25
    for (x in seq(x0, x_end, by = 8.5)) {
      if (is_clear_in_poly(x, y, px, py, radii = radii)) {
        out <- c(out, sprintf('\t\t\t<circle class="st20" cx="%.1f" cy="%.1f" r="0.7"/>', x, y))
      }
    }
  }
  paste(out, collapse = "\n")
}

sandA_dots <- make_dots_in_poly(
  sandA_full_x, sandA_full_y,
  x_start = 93.8,
  y_vals  = c(344.0, 348.1, 352.3, 356.6, 360.8, 364.8, 369.0, 373.2, 377.4, 381.6, 385.8, 389.6),
  x_end   = 190.0,
  y_min   = 343.5,
  radii   = c(1.0, 2.1)
)
congA_circs <- make_circs_in_poly(congA_x, congA_y, 77.8, c(368.6, 372.8, 377.0, 381.2, 385.4, 389.4), 112.0, radii = c(1.0, 2.0))

right_sandA_cand <- rbind(
  c(409.5, 303.2), c(404.8, 310.0), c(401.2, 317.6), c(394.5, 329.2),
  c(390.5, 335.6), c(387.2, 342.4), c(382.2, 351.8), c(378.8, 357.8), c(375.5, 361.4)
)
right_sandA_dots <- paste(unlist(lapply(seq_len(nrow(right_sandA_cand)), function(k) {
  cx <- right_sandA_cand[k, 1]; cy <- right_sandA_cand[k, 2]
  if (is_clear_in_poly(cx, cy, right_sandA_poly_x, right_sandA_poly_y, radii = c(1.0, 1.8))) {
    c(sprintf('\t\t\t<circle cx="%.1f" cy="%.1f" r="0.4"/>', cx, cy),
      sprintf('\t\t\t<circle class="st19" cx="%.1f" cy="%.1f" r="0.4"/>', cx, cy))
  }
})), collapse = "\n")

# --- PANEL B ---
xB_shore_L <- 203.4
xB_shore_R <- 387.1
xB_playa_R <- 401.6
yB_surf    <- 812.7
yB_floor   <- 831.2
yB_bot     <- 851.8
mB_bed     <- (755.5 - yB_surf) / (414.4 - 328.9)
mB_bot     <- (739.5 - yB_bot)  / (497.9 - 328.9)
yB_right_surf <- function(x) yB_surf + mB_bed * (x - 328.9)
yB_right_bot  <- function(x) yB_bot  + mB_bot * (x - 328.9)
yB_shore_R <- yB_right_surf(xB_shore_R)
yB_playa_R <- yB_right_surf(xB_playa_R)

xB_base_R <- 375.4
yB_base_R <- yB_right_bot(xB_base_R)

congB_x <- c(69.6, 114.5, 91.0, 113.5, 92.5, 113.0, 93.5, 73.0)
congB_y <- c(824.2, 825.8, 831.3, 836.7, 841.9, 847.1, 851.8, 851.8)

smB_L_x <- c(xB_shore_L, 178.0, 206.0, 176.0, 204.0, 174.0, 202.0, 176.0)
smB_L_y <- c(yB_surf,    820.3, 825.8, 831.3, 836.7, 841.9, 847.1, 851.8)

smB_R <- build_right_sync_boundary(
  x_top = xB_playa_R, y_top = yB_playa_R,
  x_bot = 370.5, y_bot = yB_right_bot(370.5),
  h_vec     = c(7.6, 13.1, 18.6, 24.0, 29.2, 34.4),
  dx_shifts = c(+4.4, -7.2, +5.0, -7.8, +4.4, -7.2),
  y_surf_fn = yB_right_surf, m_bed = mB_bed
)

sandB_full_x <- c(105.4, 86.8, 103.9, 84.7, 111.2, 88.1, 114.5, 91.0, 113.5, 92.5, 113.0, 93.5, rev(smB_L_x), 148.0)
sandB_full_y <- c(802.7, 805.4, 807.4, 812.5, 815.4, 820.3, 825.8, 831.3, 836.7, 841.9, 847.1, 851.8, rev(smB_L_y), 808.0)

right_sandB_poly_x <- c(414.4, smB_R$x, xB_base_R, 394.8)
right_sandB_poly_y <- c(755.5, smB_R$y, yB_base_R, 788.2)

sandB_dots  <- make_dots_in_poly(
  sandB_full_x, sandB_full_y,
  x_start = 90.7,
  y_vals  = c(804.0, 808.1, 812.3, 816.6, 820.8, 824.8, 829.0, 833.2, 837.4, 841.6, 845.8, 849.4),
  x_end   = 203.0,
  y_min   = 803.5,
  radii   = c(1.0, 2.2)
)
congB_circs <- make_circs_in_poly(congB_x, congB_y, 74.6, c(828.6, 832.8, 837.0, 841.2, 845.4, 849.4), 109.0, radii = c(1.0, 2.0))

right_sandB_cand <- rbind(
  c(406.5, 764.5), c(401.8, 771.2), c(397.2, 778.2), c(392.4, 785.6),
  c(387.8, 793.4), c(383.4, 801.2), c(379.0, 809.2), c(374.6, 816.8), c(371.6, 821.2)
)
right_sandB_dots <- paste(unlist(lapply(seq_len(nrow(right_sandB_cand)), function(k) {
  cx <- right_sandB_cand[k, 1]; cy <- right_sandB_cand[k, 2]
  if (is_clear_in_poly(cx, cy, right_sandB_poly_x, right_sandB_poly_y, radii = c(1.0, 1.8))) {
    c(sprintf('\t\t\t<circle cx="%.1f" cy="%.1f" r="0.4"/>', cx, cy),
      sprintf('\t\t\t<circle class="st19" cx="%.1f" cy="%.1f" r="0.4"/>', cx, cy))
  }
})), collapse = "\n")

# ==============================================================================
# ASSEMBLE CLEAN PURE-VECTOR SVG FROM BUNDLED SOURCE ARTWORK
# ==============================================================================
lines <- readLines(src, warn = FALSE, encoding = "UTF-8")
stopifnot(
  grepl('height="901.6px" viewBox="0 0 539.9 901.6"', lines[4]),
  grepl('class="st1" width="154.9" height="15.3"', lines[534]),
  grepl('id="XMLID_10_"', lines[577]),
  grepl('id="XMLID_416_"', lines[753]),
  grepl('id="XMLID_166_"', lines[942]),
  grepl('class="st18" d="M394.1,324.9', lines[1099]),
  grepl('class="st18" d="M391.1,784.4', lines[2345]),
  grepl('class="st302" d="M221,354.2', lines[3306]),
  grepl('points="180.6,351.5 333.9,351.5 333.9,366', lines[4644]),
  grepl('class="st510" d="M247.7,362.7', lines[4651]),
  grepl('class="st512" d="M355.2,349.1', lines[4731])
)
style_end <- grep("</style>", lines)[1]

defs_block <- paste0('
<defs>
  <radialGradient id="oceanGradKS" cx="38%" cy="35%" r="65%">
    <stop offset="0%" stop-color="#316394"/>
    <stop offset="68%" stop-color="#1e466e"/>
    <stop offset="100%" stop-color="#122d47"/>
  </radialGradient>
  <radialGradient id="globeShadeKS" cx="34%" cy="30%" r="68%">
    <stop offset="0%" stop-color="#ffffff" stop-opacity="0.14"/>
    <stop offset="70%" stop-color="#000000" stop-opacity="0"/>
    <stop offset="100%" stop-color="#000000" stop-opacity="0.28"/>
  </radialGradient>
  <linearGradient id="lakeFrontDeep" x1="0%" y1="0%" x2="0%" y2="100%">
    <stop offset="0%" stop-color="#E9F4FC"/>
    <stop offset="35%" stop-color="#9BD0EE"/>
    <stop offset="40%" stop-color="#2E638B"/>
    <stop offset="76%" stop-color="#173854"/>
    <stop offset="100%" stop-color="#0C1E2E"/>
  </linearGradient>
  <linearGradient id="lakeSideEpi" x1="0%" y1="0%" x2="0%" y2="100%">
    <stop offset="0%" stop-color="#D7EEFB"/>
    <stop offset="100%" stop-color="#76B6DC"/>
  </linearGradient>
  <linearGradient id="lakeSideHypo" x1="0%" y1="0%" x2="0%" y2="100%">
    <stop offset="0%" stop-color="#275679"/>
    <stop offset="55%" stop-color="#143048"/>
    <stop offset="100%" stop-color="#0A1826"/>
  </linearGradient>
  <linearGradient id="lakeBShallow" x1="0%" y1="0%" x2="0%" y2="100%">
    <stop offset="0%" stop-color="#E9F4FC"/>
    <stop offset="100%" stop-color="#B9DFF4"/>
  </linearGradient>
  <clipPath id="ksGlobeClip"><circle cx="0" cy="0" r="31.9"/></clipPath>
', globe_res$group_svg, '
</defs>
<rect x="0" y="0" width="539.9" height="866.0" fill="#FFFFFF"/>')

panelA_deep <- paste0('
	<g id="panelA_deep_cutaway">
		<path class="st20" d="M 222.5,233.4 L 269.3,233.5 L 317.0,233.4"/>
		<polygon fill="#E7D6C3" points="35.9,364.2 73.0,364.2 76.2,391.8 35.9,391.8"/>
		<polygon fill="#E7D6C3" points="417.5,295.6 501.1,252.0 501.1,279.6 ', sprintf("%.1f,%.1f", xA_base_R, yA_base_R), ' 398.2,328.5"/>
		<polygon fill="#FFF9C7" points="', poly_str(sandA_full_x, sandA_full_y), '"/>
		<polygon fill="#FFECC1" points="85.0,342.5 107.7,342.7 90.0,345.4 107.1,347.4 87.9,352.5 114.4,355.4 91.3,360.3 117.7,365.9 85.0,365.9"/>
		<polygon fill="#FFECC1" points="', poly_str(congA_x, congA_y), '"/>
		<path fill="#FFF9C7" d="M 417.5,295.6 L ', sprintf("%.1f,%.1f", xA_shore_R, yA_shore_R), ' ', paste(sprintf("L %.1f,%.1f", smA_R$x, smA_R$y), collapse = " "),
      sprintf(" L %.1f,%.1f C 392.0,340.0 404.5,317.5 417.5,295.6 Z", xA_base_R, yA_base_R), '"/>
		<polygon fill="#DADADA" points="', poly_str(c(smA_L_x, 333.6, 333.6, 196.0, 192.0), c(smA_L_y, yA_bot, yA_oxy, yA_oxy, 357.5)), '"/>
		<polygon fill="#DADADA" points="', poly_str(c(333.6, 394.5, smA_R$x, 333.6), c(yA_oxy, 317.5, smA_R$y, yA_bot)), '"/>
		<polygon fill="#34363A" points="', poly_str(c(amA_L_x, 333.6, 333.6, 224.0), c(amA_L_y, yA_bot, yA_floor, yA_floor)), '"/>
		<polygon fill="#2B2D31" points="', poly_str(c(333.6, 352.0, 365.0, 376.5, amA_R$x, 333.6), c(yA_floor, 366.5, 354.5, 339.5, amA_R$y, yA_bot)), '"/>
		<g id="panelA_extended_textures">
', congA_circs, '
', sandA_dots, '
', right_sandA_dots, '
		</g>
		<path class="st19" d="M 117.7,365.9 L 93.5,371.4 L 116.5,376.6 L 95.0,381.8 L 116.0,387.0 L 96.5,391.8"/>
		<path class="st19" d="', path_L(smA_L_x, smA_L_y), '"/>
		<path class="st21" d="M 417.5,295.6 C 404.5,317.5 392.0,340.0 ', sprintf("%.1f,%.1f", xA_base_R, yA_base_R), '"/>
		<path class="st19" d="', path_L(smA_R$x, smA_R$y), '"/>
		<path d="M ', sprintf("%.1f,%.1f", xA_shore_L, yA_surf), ' L 333.6,', sprintf("%.1f", yA_surf), ' L 333.6,379.4 L 224.0,379.4 C 213.5,376.0 205.0,369.5 196.0,361.4 C 190.6,356.8 184.8,353.2 ', sprintf("%.1f,%.1f", xA_shore_L, yA_surf), ' Z" fill="url(#lakeFrontDeep)"/>
		<path d="M 333.6,', sprintf("%.1f", yA_surf), ' L ', sprintf("%.1f,%.1f", xA_shore_R, yA_shore_R), ' C 403.5,308.0 396.0,316.8 ', sprintf("%.1f,%.1f", xA_oxy_R, yA_oxy_R), ' L 333.6,361.4 Z" fill="url(#lakeSideEpi)"/>
		<path d="M 333.6,361.4 L ', sprintf("%.1f,%.1f", xA_oxy_R, yA_oxy_R), ' C 384.8,330.2 380.6,335.0 376.5,339.5 C 372.4,344.8 368.8,349.8 365.0,354.5 C 360.5,359.2 356.4,363.2 352.0,366.5 L 333.6,379.4 Z" fill="url(#lakeSideHypo)"/>
		<g stroke="#ffffff" stroke-width="0.40" stroke-dasharray="3.5,2.5" opacity="0.34">
			<line x1="336" y1="366.8" x2="373" y2="342.7"/>
			<line x1="336" y1="371.8" x2="363.5" y2="353.9"/>
			<line x1="336" y1="376.4" x2="353" y2="365.3"/>
		</g>
		<line x1="196.0" y1="361.4" x2="333.6" y2="361.4" stroke="#ff6b6b" stroke-width="1.10" stroke-dasharray="4,2.5"/>
		<line x1="333.6" y1="361.4" x2="', sprintf("%.1f", xA_oxy_R), '" y2="', sprintf("%.1f", yA_oxy_R), '" stroke="#ff6b6b" stroke-width="1.00" stroke-dasharray="3.5,2.5"/>
		<path d="M ', sprintf("%.1f,%.1f", xA_shore_L, yA_surf), ' C 184.8,353.2 190.6,356.8 196.0,361.4 C 205.0,369.5 213.5,376.0 224.0,379.4 L 333.6,379.4 L 352.0,366.5 C 356.4,363.2 360.5,359.2 365.0,354.5 C 368.8,349.8 372.4,344.8 376.5,339.5 C 380.6,335.0 384.8,330.2 ', sprintf("%.1f,%.1f", xA_oxy_R, yA_oxy_R), ' C 396.0,316.8 403.5,308.0 ', sprintf("%.1f,%.1f", xA_shore_R, yA_shore_R), '" fill="none" stroke="#1b2631" stroke-width="0.45" opacity="0.72"/>
		<line x1="35.9" y1="391.8" x2="333.6" y2="391.8" stroke="#000000" stroke-width="0.425"/>
		<line x1="333.6" y1="391.8" x2="501.1" y2="279.6" stroke="#000000" stroke-width="0.425"/>
		<line x1="501.1" y1="230.2" x2="501.1" y2="279.6" stroke="#000000" stroke-width="0.425"/>
		<line x1="72.9" y1="365.4" x2="76.2" y2="391.8" stroke="#000000" stroke-width="1.417"/>
		<line x1="68.0" y1="365.4" x2="71.3" y2="391.8" stroke="#000000" stroke-width="1.417"/>
		<line x1="63.5" y1="365.5" x2="66.6" y2="391.8" stroke="#000000" stroke-width="1.417"/>
	</g>')

bed_B_right <- character(0)
for (h_b in c(24.0, 29.2, 34.4)) {
  x1 <- 334.0; y1 <- yB_right_surf(x1) + h_b
  p_r <- margin_pt_at_h(xB_playa_R, yB_playa_R, 370.5, yB_right_bot(370.5), h_b, yB_right_surf, mB_bed)
  x2 <- min(p_r["x"] - 10.5, 365.0)
  if (x2 > x1 + 6) {
    y2 <- yB_right_surf(x2) + h_b
    bed_B_right <- c(bed_B_right, sprintf('\t\t\t<path d="M %.1f,%.1f L %.1f,%.1f"/>', x1, y1, x2, y2))
  }
}

panelB_deep <- paste0('
	<g id="panelB_deep_cutaway">
		<polygon fill="#E7D6C3" points="32.7,824.2 69.8,824.2 73.0,851.8 32.7,851.8"/>
		<polygon fill="#E7D6C3" points="414.4,755.5 497.9,712.0 497.9,739.5 ', sprintf("%.1f,%.1f", xB_base_R, yB_base_R), ' 394.8,788.2"/>
		<polygon fill="#FFECC1" points="', poly_str(congB_x, congB_y), '"/>
		<polygon fill="#FFF9C7" points="', poly_str(sandB_full_x, sandB_full_y), '"/>
		<polygon fill="#FFECC1" points="82.0,802.5 105.4,802.7 86.8,805.4 103.9,807.4 84.7,812.5 111.2,815.4 88.1,820.3 114.5,825.8 82.0,825.8"/>
		<path fill="#FFF9C7" d="M 414.4,755.5 ', paste(sprintf("L %.1f,%.1f", smB_R$x, smB_R$y), collapse = " "),
      sprintf(" L %.1f,%.1f C 388.5,800.0 401.5,777.5 414.4,755.5 Z", xB_base_R, yB_base_R), '"/>
		<polygon fill="#DADADA" points="', poly_str(c(smB_L_x, 328.9, rev(smB_R$x), xB_shore_R, 328.9, xB_shore_L), c(smB_L_y, yB_bot, rev(smB_R$y), yB_shore_R, yB_surf, yB_surf)), '"/>
		<g class="st171" opacity="0.72">
			<path d="M 212.0,836.7 L 274.0,836.7 M 286.0,836.7 L 324.0,836.7"/>
			<path d="M 206.0,841.9 L 266.0,841.9 M 278.0,841.9 L 324.0,841.9"/>
			<path d="M 210.0,847.1 L 272.0,847.1 M 284.0,847.1 L 324.0,847.1"/>
', paste(bed_B_right, collapse = "\n"), '
		</g>
		<g id="panelB_extended_textures">
', congB_circs, '
', sandB_dots, '
', right_sandB_dots, '
		</g>
		<path class="st19" d="M 114.5,825.8 L 91.0,831.3 L 113.5,836.7 L 92.5,841.9 L 113.0,847.1 L 93.5,851.8"/>
		<path class="st19" d="', path_L(smB_L_x, smB_L_y), '"/>
		<path class="st21" d="M 414.4,755.5 C 401.5,777.5 388.5,800.0 ', sprintf("%.1f,%.1f", xB_base_R, yB_base_R), '"/>
		<path class="st19" d="', path_L(smB_R$x, smB_R$y), '"/>
		<path d="M ', sprintf("%.1f,%.1f", xB_shore_L, yB_surf), ' L 328.9,', sprintf("%.1f", yB_surf), ' L 328.9,831.2 L 231.0,831.2 C 221.8,828.5 213.8,822.2 ', sprintf("%.1f,%.1f", xB_shore_L, yB_surf), ' Z" fill="url(#lakeBShallow)"/>
		<path d="M 328.9,', sprintf("%.1f", yB_surf), ' L ', sprintf("%.1f,%.1f", xB_shore_R, yB_shore_R), ' C 381.0,783.0 374.5,792.2 367.0,801.5 C 361.0,808.5 354.0,814.8 346.0,820.1 L 328.9,831.2 Z" fill="#C9E7F9"/>
		<path d="M ', sprintf("%.1f,%.1f", xB_shore_L, yB_surf), ' C 213.8,822.2 221.8,828.5 231.0,831.2 L 328.9,831.2 L 346.0,820.1 C 354.0,814.8 361.0,808.5 367.0,801.5 C 374.5,792.2 381.0,783.0 ', sprintf("%.1f,%.1f", xB_shore_R, yB_shore_R), '" fill="none" stroke="#4a6b82" stroke-width="0.45" opacity="0.68"/>
		<line x1="32.7" y1="851.8" x2="328.9" y2="851.8" stroke="#000000" stroke-width="0.425"/>
		<line x1="328.9" y1="851.8" x2="497.9" y2="739.5" stroke="#000000" stroke-width="0.425"/>
		<line x1="497.9" y1="690.2" x2="497.9" y2="739.5" stroke="#000000" stroke-width="0.425"/>
		<line x1="69.8" y1="825.4" x2="73.0" y2="851.8" stroke="#000000" stroke-width="1.417"/>
		<line x1="64.8" y1="825.4" x2="68.0" y2="851.8" stroke="#000000" stroke-width="1.417"/>
		<line x1="60.3" y1="825.5" x2="63.4" y2="851.8" stroke="#000000" stroke-width="1.417"/>
	</g>')

globes_replacement <- '	<!-- Panel A Earth at Perihelion (Middle Devonian obliquity -22.2 deg: SH tilted towards Sun) -->
	<g transform="translate(72.6,71.1)">
		<g transform="rotate(-22.2)">
			<line x1="0" y1="-41" x2="0" y2="41" stroke="#010202" stroke-width="1.15"/>
			<use xlink:href="#ks385DevonianGlobe"/>
		</g>
	</g>
	<!-- Panel B Earth at Aphelion (Middle Devonian obliquity +22.2 deg: SH summer at aphelion) -->
	<g transform="translate(469.5,493.5)">
		<g transform="rotate(22.2)">
			<line x1="0" y1="-41" x2="0" y2="41" stroke="#010202" stroke-width="1.15"/>
			<use xlink:href="#ks385DevonianGlobe"/>
		</g>
	</g>'

annotations_overlay <- '
<g id="astronomical_model_annotations" font-family="Arial, Helvetica, sans-serif">
	<text x="274" y="159" text-anchor="middle" font-size="14.5" font-weight="bold" fill="#111111">Austral summer insolation maximum</text>
	<text x="266" y="358.2" text-anchor="middle" font-size="7.3" font-weight="bold" fill="#0d2c44">Oxygenated surface waters</text>
	<text x="271" y="372.8" text-anchor="middle" font-size="7.3" font-weight="bold" fill="#eef6fc">Anoxic bottom waters</text>

	<text x="274" y="601" text-anchor="middle" font-size="14.5" font-weight="bold" fill="#111111">Austral summer insolation minimum</text>
	<text x="326" y="736.5" text-anchor="middle" font-size="8.2" font-weight="bold" fill="#b2182b" stroke="#eaf4fc" stroke-width="2.2" paint-order="stroke">Evaporation</text>
	<text x="270" y="824.2" text-anchor="middle" font-size="7.3" font-weight="bold" fill="#0d2c44">Well-mixed oxygenated waters</text>
</g>
</svg>'

stopifnot(
  grepl("M177\\.8,350\\.7c0,0,12\\.3-2\\.8,14-3\\.5", lines[529]),
  grepl("s0,13\\.6-1\\.8,12\\.8l-73,46\\.2H177\\.8z", lines[533]),
  grepl("M327\\.9,825\\.7l-124\\.5-12\\.8c0,0,16\\.5-3\\.6,18\\.3-4\\.4", lines[551]),
  grepl("s0,13\\.7-1\\.8,13L327\\.9,825\\.7z", lines[555])
)

clean_fish_lines <- function(txt_vec) {
  txt_vec <- gsub("c0,0-0\\.2-0\\.3,0\\.4,0\\.3", "c0.1,0.1,0.2,0.2,0.4,0.3", txt_vec)
  txt_vec <- gsub("c0,0,0\\.2,0\\.3-0\\.4-0\\.3", "c-0.1,-0.1,-0.2,-0.2,-0.4,-0.3", txt_vec)
  txt_vec <- gsub("c0,0,0\\.3,0\\.1-0\\.4-0\\.1", "c-0.1,0,-0.2,-0.05,-0.4,-0.1", txt_vec)
  txt_vec
}

out <- character(0)
i <- 1L; n <- length(lines)
while (i <= n) {
  if (i == 4L) {
    out <- c(out, '\t height="866.0px" viewBox="0 0 539.9 866.0" style="enable-background:new 0 0 539.9 866.0;" xml:space="preserve">')
    i <- i + 1L
  } else if (i == 516L || i == 517L || i == 518L) {
    out <- c(out, sub("stroke-miterlimit:10;", "stroke-linejoin:round;stroke-linecap:round;", lines[i]))
    i <- i + 1L
  } else if (i == style_end) {
    out <- c(out, lines[i], defs_block); i <- i + 1L
  } else if (i == 529L) {
    out <- c(out, sub("M177\\.8,350\\.7c0,0,12\\.3-2\\.8,14-3\\.5", "M179.1,350.4c0,0,11.0-2.5,12.7-3.2", lines[i]))
    i <- i + 1L
  } else if (i == 533L) {
    out <- c(out, sub("s0,13\\.6-1\\.8,12\\.8l-73,46\\.2H177\\.8z", "c0,3.6-0.2,7.1-0.6,10.2L333.6,350.4H179.1Z", lines[i]))
    i <- i + 1L
  } else if (i == 534L) {
    i <- 536L
  } else if (i == 549L) {
    i <- 551L
  } else if (i == 551L) {
    out <- c(out, sub("M327\\.9,825\\.7l-124\\.5-12\\.8c0,0,16\\.5-3\\.6,18\\.3-4\\.4", "M328.9,812.7L203.4,812.7c0,0,16.5-3.4,18.3-4.2", lines[i]))
    i <- i + 1L
  } else if (i == 555L) {
    out <- c(out, sub("s0,13\\.7-1\\.8,13L327\\.9,825\\.7z", "c0,3.8-0.2,7.6-0.8,11.2L328.9,812.7Z", lines[i]))
    i <- i + 1L
  } else if (i == 560L) {
    i <- 576L
  } else if (i == 577L) {
    i <- 939L
  } else if (i == 942L) {
    out <- c(out, globes_replacement); i <- 1030L
  } else if (i == 1099L) {
    out <- c(out, panelA_deep); i <- 1101L
  } else if (i >= 1132L && i <= 1231L) {
    i <- 1232L
  } else if (i == 1255L) {
    i <- 1256L
  } else if (i == 1268L) {
    i <- 1273L
  } else if (i == 2329L) {
    i <- 2341L
  } else if (i == 2345L) {
    out <- c(out, panelB_deep); i <- 2347L
  } else if (i >= 2378L && i <= 2511L) {
    i <- 2512L
  } else if (i == 2534L) {
    i <- 2535L
  } else if (i == 2547L) {
    i <- 2552L
  } else if (i == 2645L) {
    i <- 2651L
  } else if (i == 3306L) {
    i <- 3310L
  } else if (i == 4644L) {
    out <- c(out,
      sprintf('\t<polyline class="st508" points="%.1f,%.1f 333.6,%.1f 333.6,%.1f"/>', xA_shore_L, yA_surf, yA_surf, yA_bot),
      sprintf('\t<polyline class="st508" points="333.6,%.1f 333.6,%.1f %.1f,%.1f"/>', yA_bot, yA_surf, xA_shore_R, yA_shore_R),
      sprintf('\t<polyline class="st508" points="%.1f,%.1f 328.9,%.1f 328.9,%.1f"/>', xB_shore_L, yB_surf, yB_surf, yB_bot),
      sprintf('\t<polyline class="st508" points="328.9,%.1f 328.9,%.1f %.1f,%.1f"/>', yB_bot, yB_surf, xB_shore_R, yB_shore_R))
    i <- 4648L
  } else if (i == 4651L) {
    out <- c(out, '<g id="fossil_fish_front_shifted" transform="translate(0,25.2)">', clean_fish_lines(lines[4651:4670]), '</g>')
    i <- 4671L
  } else if (i == 4731L) {
    out <- c(out, '<g id="fossil_fish_side_shifted" transform="translate(-15.5,32.5)">', clean_fish_lines(lines[4731:4750]), '</g>')
    i <- 4751L
  } else if (i >= 4671L && i <= 4815L) {
    out <- c(out, clean_fish_lines(lines[i])); i <- i + 1L
  } else if (grepl("</svg>", lines[i])) {
    out <- c(out, annotations_overlay); i <- i + 1L
  } else {
    out <- c(out, lines[i]); i <- i + 1L
  }
}

export_svg_bundle("Fig08_lake_model", out)
