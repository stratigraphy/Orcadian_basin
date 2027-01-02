# ==============================================================================
# R/11_fig01_and_si20_maps.R
# Pure-vector GIS builder for Main Figure 1 (Fig01_setting) and Supplementary
# Figure 20 (FigS20_basin_well_control).
#
# Run from the repository root: Rscript R/11_fig01_and_si20_maps.R
# Inputs: data/gis/Orcadian_Basin_Devonian_GIS.gpkg and data/gis/modern_coast_385Ma.json
# Output: figures/Fig01_setting and figures/FigS20_basin_well_control (SVG, PDF, PNG).
# ==============================================================================

source(file.path("R", "00_setup.R"))
source(file.path("R", "figure_helpers.R"))
need_pkg("sf")
need_pkg("dplyr")
need_pkg("jsonlite")

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(jsonlite)
})
sf_use_s2(FALSE)

want_fig01 <- should_draw("Fig01_setting")
want_si20  <- should_draw("FigS20_basin_well_control")
if (!want_fig01 && !want_si20) {
  quit(save = "no", status = 0)
}

gpkg_f   <- file.path(gis_dir, "Orcadian_Basin_Devonian_GIS.gpkg")
coast_js <- file.path(gis_dir, "modern_coast_385Ma.json")
need_file(gpkg_f, "Expected bundled GeoPackage in data/gis/Orcadian_Basin_Devonian_GIS.gpkg.")
need_file(coast_js, "Expected bundled 385 Ma coastlines in data/gis/modern_coast_385Ma.json.")

rd_gpkg <- function(lyr) st_read(gpkg_f, layer = lyr, quiet = TRUE)

# Load ALL native WGS84 official GIS layers from the repository GeoPackage
bgs_coast      <- rd_gpkg("bgs_coastline_scotland")
bgs_ors        <- rd_gpkg("bgs_ors_outcrops")
dev_flts       <- rd_gpkg("devonian_faults")
str_elms       <- rd_gpkg("structural_elements")
fac_doms       <- rd_gpkg("orcadian_facies_domains")
eday_lim       <- rd_gpkg("eday_marl_marine_limit")
orc_ext        <- rd_gpkg("top_orcadia_seismic_extent")
flow_vec       <- rd_gpkg("palaeoflow_vectors")
wells_sf       <- rd_gpkg("middle_devonian_wells")
outcr_sf       <- rd_gpkg("onshore_outcrop_benchmarks")
reg_pg         <- rd_gpkg("regional_givetian_facies")
reg_tect       <- rd_gpkg("regional_givetian_tectonics")
reg_385        <- rd_gpkg("regional_givetian_385Ma")
frm_385        <- rd_gpkg("panelA2_frame_385Ma")
crn_385        <- rd_gpkg("panelA2_corners_385Ma")
ukcs_wide_flts <- rd_gpkg("ukcs_wide_devonian_faults")
ne_coast       <- rd_gpkg("ne_50m_europe_coast")
mod_coasts     <- jsonlite::fromJSON(coast_js, simplifyVector = FALSE)

as_flag <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1")

# ==============================================================================
# SHARED VECTOR SVG HELPERS
# ==============================================================================
chaikin_ring <- function(xs, ys, n_iter = 2) {
  for (k in seq_len(n_iter)) {
    n <- length(xs)
    if (n < 4) break
    if (xs[1] == xs[n] && ys[1] == ys[n]) { xs <- xs[-n]; ys <- ys[-n]; n <- n - 1 }
    x2 <- c(xs[-1], xs[1]); y2 <- c(ys[-1], ys[1])
    nx <- numeric(2 * n); ny <- numeric(2 * n)
    nx[seq(1, 2*n, 2)] <- 0.75 * xs + 0.25 * x2
    ny[seq(1, 2*n, 2)] <- 0.75 * ys + 0.25 * y2
    nx[seq(2, 2*n, 2)] <- 0.25 * xs + 0.75 * x2
    ny[seq(2, 2*n, 2)] <- 0.25 * ys + 0.75 * y2
    xs <- c(nx, nx[1]); ys <- c(ny, ny[1])
  }
  cbind(xs, ys)
}

sf_poly_to_svg <- function(sfc_obj, map_x, map_y, fill, stroke = "none", stroke_w = 0.4, fill_op = 1, dash = NULL) {
  if (length(st_geometry(sfc_obj)) == 0) return("")
  sfc_obj <- st_geometry(sfc_obj)
  g_p <- suppressWarnings(st_collection_extract(st_make_valid(sfc_obj), "POLYGON"))
  if (length(g_p) == 0) return("")
  dash_attr <- if (!is.null(dash)) sprintf(' stroke-dasharray="%s"', dash) else ""
  out <- character(0)
  for (i in seq_along(g_p)) {
    geom <- g_p[[i]]
    polys <- if (inherits(geom, "POLYGON")) list(geom) else unclass(geom)
    for (poly in polys) {
      parts <- character(0)
      for (ring in poly) {
        if (!is.matrix(ring) || nrow(ring) < 4) next
        xs <- map_x(ring[, 1]); ys <- map_y(ring[, 2])
        ok <- is.finite(xs) & is.finite(ys)
        if (sum(ok) < 4) next
        pts <- sprintf("%.2f,%.2f", xs[ok], ys[ok])
        parts <- c(parts, paste0("M", pts[1], "L", paste(pts[-1], collapse = "L"), "Z"))
      }
      if (length(parts)) {
        out <- c(out, sprintf('      <path fill="%s" fill-opacity="%.2f" fill-rule="evenodd" stroke="%s" stroke-width="%.2f" stroke-linejoin="round"%s d="%s"/>',
                              fill, fill_op, stroke, stroke_w, dash_attr, paste(parts, collapse = " ")))
      }
    }
  }
  paste(out, collapse = "\n")
}

sf_line_to_svg <- function(sfc_obj, map_x, map_y, stroke = "#222222", stroke_w = 0.75, stroke_op = 0.95, dash = NULL, marker_end = NULL) {
  if (length(st_geometry(sfc_obj)) == 0) return("")
  sfc_obj <- st_geometry(sfc_obj)
  g_l <- suppressWarnings(st_collection_extract(st_make_valid(sfc_obj), "LINESTRING"))
  if (length(g_l) == 0) return("")
  dash_attr <- if (!is.null(dash)) sprintf(' stroke-dasharray="%s"', dash) else ""
  ma_attr   <- if (!is.null(marker_end)) sprintf(' marker-end="url(#%s)"', marker_end) else ""
  parts <- character(0)
  for (i in seq_along(g_l)) {
    geom <- g_l[[i]]
    lns <- if (inherits(geom, "LINESTRING")) list(geom) else unclass(geom)
    for (ln in lns) {
      if (!is.matrix(ln) || nrow(ln) < 2) next
      xs <- map_x(ln[, 1]); ys <- map_y(ln[, 2])
      ok <- is.finite(xs) & is.finite(ys)
      if (sum(ok) < 2) next
      pts <- sprintf("%.2f,%.2f", xs[ok], ys[ok])
      parts <- c(parts, paste0("M", pts[1], "L", paste(pts[-1], collapse = "L")))
    }
  }
  if (!length(parts)) return("")
  if (!is.null(marker_end)) {
    return(paste(sapply(parts, function(dp) {
      sprintf('      <path fill="none" stroke="%s" stroke-opacity="%.2f" stroke-width="%.2f" stroke-linecap="round" stroke-linejoin="round"%s%s d="%s"/>',
              stroke, stroke_op, stroke_w, dash_attr, ma_attr, dp)
    }), collapse = "\n"))
  }
  sprintf('      <path fill="none" stroke="%s" stroke-opacity="%.2f" stroke-width="%.2f" stroke-linecap="round" stroke-linejoin="round"%s%s d="%s"/>',
          stroke, stroke_op, stroke_w, dash_attr, ma_attr, paste(parts, collapse = " "))
}

make_fault_ticks_svg <- function(flt_proj, map_x, map_y, spacing_pt = 12.0, tick_len_pt = 2.5, stroke = "#1d1d1b", sw = 0.55) {
  if (nrow(flt_proj) == 0) return("")
  parts <- character(0)
  for (i in seq_len(nrow(flt_proj))) {
    if (is.na(flt_proj$kinematics[i]) || flt_proj$kinematics[i] != "normal") next
    g <- st_geometry(flt_proj[i, ])[[1]]
    lns <- if (inherits(g, "LINESTRING")) list(g) else if (inherits(g, "MULTILINESTRING")) unclass(g) else list()
    for (ln in lns) {
      co <- as.matrix(ln)[, 1:2, drop = FALSE]
      if (nrow(co) < 2) next
      sx <- map_x(co[, 1]); sy <- map_y(co[, 2])
      dx <- diff(sx); dy <- diff(sy)
      ds <- sqrt(dx^2 + dy^2)
      s  <- c(0, cumsum(ds))
      tot <- s[length(s)]
      if (tot < spacing_pt * 0.45) next
      n_t <- max(1, floor(tot / spacing_pt))
      tgs <- seq(tot / (n_t + 1), tot * n_t / (n_t + 1), length.out = n_t)
      for (tg in tgs) {
        k <- max(which(s <= tg))
        if (k >= nrow(co)) k <- nrow(co) - 1
        if (ds[k] <= 0) next
        frac <- (tg - s[k]) / ds[k]
        px <- sx[k] + frac * dx[k]
        py <- sy[k] + frac * dy[k]
        ux <- dx[k] / ds[k]; uy <- dy[k] / ds[k]
        nx <- -uy; ny <- ux
        parts <- c(parts, sprintf("M%.2f,%.2fL%.2f,%.2f", px, py, px + nx * tick_len_pt, py + ny * tick_len_pt))
      }
    }
  }
  if (!length(parts)) return("")
  sprintf('      <path fill="none" stroke="%s" stroke-width="%.2f" stroke-linecap="round" d="%s"/>\n', stroke, sw, paste(parts, collapse = " "))
}

sinistral_arrows_svg <- function(pt1_xy, pt2_xy, sep = 2.6, len = 11.5, col = "#1d1d1b") {
  dx <- pt2_xy[1] - pt1_xy[1]; dy <- pt2_xy[2] - pt1_xy[2]
  L  <- sqrt(dx^2 + dy^2); ux <- dx / L; uy <- dy / L
  nx <- -uy; ny <- ux
  mx <- (pt1_xy[1] + pt2_xy[1]) / 2; my <- (pt1_xy[2] + pt2_xy[2]) / 2
  a1x <- mx + nx * sep - ux * (len / 2); a1y <- my + ny * sep - uy * (len / 2)
  a2x <- mx + nx * sep + ux * (len / 2); a2y <- my + ny * sep + uy * (len / 2)
  h1x <- a2x - ux * 2.9 + nx * 1.5;      h1y <- a2y - uy * 2.9 + ny * 1.5
  b1x <- mx - nx * sep + ux * (len / 2); b1y <- my - ny * sep + uy * (len / 2)
  b2x <- mx - nx * sep - ux * (len / 2); b2y <- my - ny * sep - uy * (len / 2)
  h2x <- b2x + ux * 2.9 - nx * 1.5;      h2y <- b2y + uy * 2.9 - ny * 1.5
  sprintf('      <path fill="none" stroke="%s" stroke-width="0.68" stroke-linecap="round" stroke-linejoin="round" d="M%.2f,%.2f L%.2f,%.2f L%.2f,%.2f M%.2f,%.2f L%.2f,%.2f L%.2f,%.2f"/>\n',
          col, a1x, a1y, a2x, a2y, h1x, h1y, b1x, b1y, b2x, b2y, h2x, h2y)
}

well_1213_circle_svg <- function(cx, cy, r_dot = 3.1, marine_ring = FALSE) {
  ring_s <- if (marine_ring) sprintf('      <circle cx="0" cy="0" r="%.2f" fill="none" stroke="#0d7c54" stroke-width="1.30"/>\n', r_dot + 1.80) else ""
  sprintf(paste0(
    '    <g transform="translate(%.2f,%.2f)">\n',
    ring_s,
    '      <circle cx="0" cy="0" r="%.2f" fill="#ffffff" stroke="none"/>\n',
    '      <circle cx="0" cy="0" r="%.2f" fill="#e31a1c" stroke="#7a0000" stroke-width="0.55"/>\n',
    '    </g>\n'
  ), cx, cy, r_dot + 0.90, r_dot)
}

# Exact local true-North convergence angle (deg, clockwise from SVG up) for any projected CRS
north_angle_deg <- function(lon, lat, crs_str) {
  p0 <- st_coordinates(st_transform(st_sfc(st_point(c(lon, lat)), crs = 4326), crs_str))[1, ]
  p1 <- st_coordinates(st_transform(st_sfc(st_point(c(lon, lat + 0.15)), crs = 4326), crs_str))[1, ]
  dx <- p1[1] - p0[1]; dy <- p1[2] - p0[2]
  atan2(dx, dy) * 180 / pi
}

# Crisp minimalist pure-vector Geological Society / SJG two-tone North arrow
north_arrow_svg <- function(cx, cy, angle_deg = 0, scale = 1.0, halo = "#ffffff") {
  sprintf(paste0(
    '    <g transform="translate(%.2f,%.2f) rotate(%.2f) scale(%.2f)">\n',
    '      <path d="M 0,-7.0 L 3.3,5.2 L 0,2.7 L -3.3,5.2 Z" fill="%s" stroke="%s" stroke-width="2.1" stroke-linejoin="round"/>\n',
    '      <path d="M 0,-7.0 L 3.3,5.2 L 0,2.7 Z" fill="#1d1d1b" stroke="#1d1d1b" stroke-width="0.45" stroke-linejoin="round"/>\n',
    '      <path d="M 0,-7.0 L -3.3,5.2 L 0,2.7 Z" fill="#ffffff" stroke="#1d1d1b" stroke-width="0.45" stroke-linejoin="round"/>\n',
    '      <text x="0" y="-9.2" font-family="Arial, Helvetica, sans-serif" font-size="7.2" font-weight="bold" fill="#1d1d1b" stroke="%s" stroke-width="2.0" stroke-linejoin="round" paint-order="stroke" text-anchor="middle">N</text>\n',
    '    </g>\n'
  ), cx, cy, angle_deg, scale, halo, halo, halo)
}

# ==============================================================================
# SHARED METRIC PROJECTION & 1:1 UNOBSTRUCTED FRAME FOR PANELS C & D
# Shifted +6 km N so BGS 21CXRM [264] covers 100.0% of frame with zero edge gap!
# ==============================================================================
y_cd   <- 364.0; w_cd <- 232.0; h_cd <- 236.0
cx0    <- 8.0;   dx0  <- 253.0

cd_crs  <- "+proj=laea +lat_0=58.56 +lon_0=-2.45 +datum=WGS84 +units=m +no_defs"
xlim_cd <- c(-134000, 134000)                      # 268 km wide: ~-4.76 W to -0.14 W (encloses 7/16-1, 14/2-1, 14/4-1, 14/6-1, 14/8-1, 14/19-11, 14/19-10, 20/9-1 cleanly!)
ylim_cd <- c(-126000, -126000 + 268000 * 236 / 232) # 272.62 km tall (exact 232/236 aspect ratio!): ~57.42 N to 59.84 N

map_xC  <- function(xm) cx0 + (xm - xlim_cd[1]) / (xlim_cd[2] - xlim_cd[1]) * w_cd
map_xD  <- function(xm) dx0 + (xm - xlim_cd[1]) / (xlim_cd[2] - xlim_cd[1]) * w_cd
map_yCD <- function(ym) y_cd + (ylim_cd[2] - ym) / (ylim_cd[2] - ylim_cd[1]) * h_cd

ll2C <- function(lon, lat) {
  xy <- st_coordinates(st_transform(st_sfc(st_point(c(lon, lat)), crs = 4326), cd_crs))
  c(map_xC(xy[1, 1]), map_yCD(xy[1, 2]))
}
ll2D <- function(lon, lat) {
  xy <- st_coordinates(st_transform(st_sfc(st_point(c(lon, lat)), crs = 4326), cd_crs))
  c(map_xD(xy[1, 1]), map_yCD(xy[1, 2]))
}

cd_frame_poly <- st_sfc(st_polygon(list(rbind(
  c(xlim_cd[1], ylim_cd[1]), c(xlim_cd[2], ylim_cd[1]),
  c(xlim_cd[2], ylim_cd[2]), c(xlim_cd[1], ylim_cd[2]), c(xlim_cd[1], ylim_cd[1])
))), crs = cd_crs)

cd_box_wgs84 <- st_transform(st_segmentize(cd_frame_poly, dfMaxLength = 15000), 4326)
sb_50km      <- (50000 / (xlim_cd[2] - xlim_cd[1])) * w_cd

# ==============================================================================
# 1. PANEL A: Global (~385 Ma) PaleoDEM Globe -> Regional Givetian Map
# ==============================================================================
build_panel_A_gis <- function() {
  cx <- 106.0; cy <- 80.5; R_px <- 54.0
  lat0 <- -19.5; lon0 <- 3.0
  ortho_crs <- sprintf("+proj=ortho +lat_0=%g +lon_0=%g +R=6371000 +units=m +no_defs", lat0, lon0)
  R_e <- 6371000
  phi0 <- lat0 * pi / 180; lam0 <- lon0 * pi / 180

  proj_ll <- function(lon_d, lat_d) {
    phi <- lat_d * pi / 180; lam <- lon_d * pi / 180
    cos_c <- sin(phi0) * sin(phi) + cos(phi0) * cos(phi) * cos(lam - lam0)
    x <- cx + R_px * cos(phi) * sin(lam - lam0)
    y <- cy - R_px * (cos(phi0) * sin(phi) - sin(phi0) * cos(phi) * cos(lam - lam0))
    cbind(x = x, y = y, cos_c = cos_c)
  }

  # Official Kocsis & Scotese (2021, Earth-Science Reviews 215, 103563) 385 Ma v7 published vectors from repo GeoPackage
  ks_ortho_sf <- function(lyr_name) {
    sf_use_s2(TRUE)
    on.exit(sf_use_s2(FALSE), add = TRUE)
    hemi <- st_buffer(st_sfc(st_point(c(lon0, lat0)), crs = 4326), 9900000)
    sh <- st_read(gpkg_f, layer = lyr_name, quiet = TRUE) |> st_make_valid()
    sh_c <- suppressWarnings(st_intersection(st_geometry(sh), hemi)) |> st_make_valid()
    sh_p <- suppressWarnings(st_transform(sh_c, ortho_crs))
    sf_use_s2(FALSE)
    suppressWarnings(st_collection_extract(st_make_valid(sh_p), "POLYGON"))
  }

  ks_shelf_p <- ks_ortho_sf("ks2021_385Ma_CM")
  ks_land_p  <- ks_ortho_sf("ks2021_385Ma_CS")

  ortho_sfc_to_paths <- function(g_p, fill_col, stroke_col = "none", stroke_w = 0, fill_op = 1.0) {
    if (length(g_p) == 0) return("")
    out <- character(0)
    for (i in seq_along(g_p)) {
      geom <- g_p[[i]]
      polys <- if (inherits(geom, "POLYGON")) list(geom) else unclass(geom)
      for (poly in polys) {
        parts <- character(0)
        for (ring in poly) {
          if (!is.matrix(ring) || nrow(ring) < 4) next
          xs <- cx + (ring[, 1] / R_e) * R_px
          ys <- cy - (ring[, 2] / R_e) * R_px
          ok <- is.finite(xs) & is.finite(ys)
          if (sum(ok) < 4) next
          pts <- sprintf("%.2f,%.2f", xs[ok], ys[ok])
          parts <- c(parts, paste0("M", pts[1], "L", paste(pts[-1], collapse = "L"), "Z"))
        }
        if (length(parts)) {
          out <- c(out, sprintf('      <path fill="%s" fill-opacity="%.2f" fill-rule="evenodd" stroke="%s" stroke-width="%.2f" stroke-linejoin="round" d="%s"/>',
                                fill_col, fill_op, stroke_col, stroke_w, paste(parts, collapse = " ")))
        }
      }
    }
    paste(out, collapse = "\n")
  }

  seg_path <- function(lon_d, lat_d, min_cos = 0.02) {
    m <- proj_ll(lon_d, lat_d)
    parts <- character(0); cur <- character(0)
    for (i in seq_len(nrow(m))) {
      if (is.finite(m[i, 3]) && m[i, 3] > min_cos) {
        cur <- c(cur, sprintf("%.2f,%.2f", m[i, 1], m[i, 2]))
      } else {
        if (length(cur) >= 2) parts <- c(parts, paste0("M", cur[1], "L", paste(cur[-1], collapse = "L")))
        cur <- character(0)
      }
    }
    if (length(cur) >= 2) parts <- c(parts, paste0("M", cur[1], "L", paste(cur[-1], collapse = "L")))
    paste(parts, collapse = " ")
  }

  grat <- character(0)
  for (la in c(-60, -30, 30, 60)) {
    d <- seg_path(seq(-180, 180, by = 3), rep(la, 121))
    if (nzchar(d)) {
      op <- if (la == -30) 0.44 else 0.22; sw <- if (la == -30) 0.50 else 0.35
      grat <- c(grat, sprintf('      <path fill="none" stroke="#ffffff" stroke-opacity="%.2f" stroke-width="%.2f" d="%s"/>', op, sw, d))
    }
  }
  for (lo in seq(-150, 180, by = 30)) {
    d <- seg_path(rep(lo, 91), seq(-89, 89, length.out = 91))
    if (nzchar(d)) grat <- c(grat, sprintf('      <path fill="none" stroke="#ffffff" stroke-opacity="0.20" stroke-width="0.35" d="%s"/>', d))
  }
  eq_d <- seg_path(seq(-180, 180, by = 2), rep(0, 181))

  mod_paths <- character(0)
  for (ln in mod_coasts) {
    lats <- unlist(ln$lat); lons <- unlist(ln$lon)
    if (length(lats) < 2) next
    if (length(lats) > 20) {
      idx <- unique(c(seq(1, length(lats), by = 3), length(lats)))
      lats <- lats[idx]; lons <- lons[idx]
    }
    d <- seg_path(lons, lats, min_cos = 0.08)
    if (nzchar(d)) mod_paths <- c(mod_paths, sprintf('      <path fill="none" stroke="#ffffff" stroke-opacity="0.42" stroke-width="0.30" d="%s"/>', d))
  }

  eq_pt   <- proj_ll(-58, 0);   s30_pt  <- proj_ll( 54, -30)
  laur_pt <- proj_ll(-32, -14); gond_pt <- proj_ll( 15, -55)
  rhe_pt  <- proj_ll( 13.0, -37.8)
  w_glb   <- proj_ll(-1.856, -18.727)

  # Exact curved 385 Ma Panel A2 frame perimeter & corners (0.000 deg RMS Laurussian rigid fit to scotese_and_wright2018!)
  frm_co <- st_coordinates(frm_385)[, 1:2, drop = FALSE]
  frm_m  <- proj_ll(frm_co[, 1], frm_co[, 2])
  quad_d <- paste0("M", sprintf("%.2f,%.2f", frm_m[1, 1], frm_m[1, 2]),
                   "L", paste(sprintf("%.2f,%.2f", frm_m[-1, 1], frm_m[-1, 2]), collapse = "L"), "Z")
  crn_co <- st_coordinates(crn_385)
  get_crn <- function(tag) {
    idx <- which(crn_385$corner == tag)[1]
    proj_ll(crn_co[idx, 1], crn_co[idx, 2])
  }
  q_nw <- get_crn("NW"); q_ne <- get_crn("NE"); q_se <- get_crn("SE"); q_sw <- get_crn("SW")

  # Seamlessly fuse our v38 unclipped 14-source NW European Givetian synthesis (rotated to 385 Ma
  # via exact GPlates scotese_and_wright2018 Laurussian SO(3) rotation, 0.000 deg RMS!) into the
  # Kocsis & Scotese (2021) global vector globe: exact 1:1 match inside the Panel A2 box AND
  # complete unclipped Mid-German High & Normannian High arc islands crossing cleanly south of box!
  reg38_o <- st_transform(st_make_valid(reg_385), ortho_crs) |> st_make_valid()
  reg38_land <- suppressWarnings(st_collection_extract(st_make_valid(st_geometry(reg38_o %>% filter(code == "LAND"))),  "POLYGON"))
  reg38_shlf <- suppressWarnings(st_collection_extract(st_make_valid(st_geometry(reg38_o %>% filter(code == "SHELF"))), "POLYGON"))
  reg38_deep <- suppressWarnings(st_collection_extract(st_make_valid(st_geometry(reg38_o %>% filter(code == "DEEP"))),  "POLYGON"))
  reg38_orca <- suppressWarnings(st_collection_extract(st_make_valid(st_geometry(reg38_o %>% filter(code == "ORCA"))),  "POLYGON"))

  glb_v36_deep <- ortho_sfc_to_paths(reg38_deep, "url(#oceanSphere)",  "none",    0.00)
  glb_v36_shlf <- ortho_sfc_to_paths(reg38_shlf, "#4f8ec4",            "#2e6592", 0.14)
  glb_v36_land <- ortho_sfc_to_paths(reg38_land, "#d8caa8",            "#7d6d50", 0.22)
  glb_v36_orca <- ortho_sfc_to_paths(reg38_orca, "#d7ecf8",            "#2e6592", 0.24)

  # Part A2: Regional Givetian Map (v24: 12-Source Multi-Atlas NW Europe Synthesis)
  rx0 <- 8.0; ry0 <- 150.5; rw <- 196.0; rh <- 149.4
  laea_crs <- "+proj=laea +lat_0=55.6 +lon_0=4.6 +datum=WGS84 +units=m +no_defs"
  xlim_m <- c(-940000, 1080000)
  ylim_m <- c(-770000, 770000)

  map_x <- function(xm) rx0 + (xm - xlim_m[1]) / (xlim_m[2] - xlim_m[1]) * rw
  map_y <- function(ym) ry0 + (ylim_m[2] - ym) / (ylim_m[2] - ylim_m[1]) * rh

  frame_poly <- st_sfc(st_polygon(list(rbind(
    c(xlim_m[1], ylim_m[1]), c(xlim_m[2], ylim_m[1]),
    c(xlim_m[2], ylim_m[2]), c(xlim_m[1], ylim_m[2]), c(xlim_m[1], ylim_m[1])
  ))), crs = laea_crs)

  reg_proj <- st_transform(reg_pg, laea_crs) |> st_make_valid()
  p_high   <- suppressWarnings(st_intersection(reg_proj %>% filter(code == "HIGH"),             frame_poly))
  p_cont   <- suppressWarnings(st_intersection(reg_proj %>% filter(code == "CONTINENTAL_ORS"),  frame_poly))
  p_orca   <- suppressWarnings(st_intersection(reg_proj %>% filter(code == "ORCADIAN_LAC"),     frame_poly))
  p_marg   <- suppressWarnings(st_intersection(reg_proj %>% filter(code == "MARGINAL_CLASTIC"), frame_poly))
  p_carb   <- suppressWarnings(st_intersection(reg_proj %>% filter(code == "CARB_PLATFORM"),    frame_poly))
  p_deep   <- suppressWarnings(st_intersection(reg_proj %>% filter(code == "DEEP_MARINE"),      frame_poly))

  intra_hi <- str_elms %>% filter(element_type == "high") %>%
    st_transform(laea_crs) %>% st_make_valid() %>% st_intersection(frame_poly)

  flt_A_princ <- suppressWarnings(st_intersection(st_transform(ukcs_wide_flts, laea_crs), frame_poly))
  flt_A_onsh  <- dev_flts %>%
    filter(source_group == "BGS_DiGMapGB_625", hierarchy == "onshore_major") %>%
    st_transform(laea_crs) %>% st_make_valid() %>% st_intersection(frame_poly)
  tect_proj   <- st_transform(reg_tect, laea_crs)
  flt_A_dev   <- suppressWarnings(st_intersection(tect_proj %>% filter(type == "devonian_fault"),   frame_poly))
  flt_A_sut   <- suppressWarnings(st_intersection(tect_proj %>% filter(type == "suture_lineament"), frame_poly))

  bbox_ll  <- st_as_sfc(st_bbox(c(xmin = -15, ymin = 46, xmax = 29, ymax = 65), crs = 4326))
  coast_eu <- suppressWarnings(st_intersection(ne_coast, bbox_ll)) |> st_transform(laea_crs) |> st_intersection(frame_poly)

  reg_grat <- character(0)
  for (la in c(50, 55, 60)) {
    ln_c <- suppressWarnings(st_intersection(st_transform(st_sfc(st_linestring(cbind(seq(-14, 28, by = 0.5), la)), crs = 4326), laea_crs), frame_poly))
    if (length(ln_c) > 0 && !st_is_empty(ln_c)) reg_grat <- c(reg_grat, sf_line_to_svg(ln_c, map_x, map_y, stroke = "#ffffff", stroke_w = 0.32, stroke_op = 0.28))
  }
  for (lo in c(-5, 0, 5, 10, 15, 20)) {
    ln_c <- suppressWarnings(st_intersection(st_transform(st_sfc(st_linestring(cbind(lo, seq(46, 65, by = 0.5))), crs = 4326), laea_crs), frame_poly))
    if (length(ln_c) > 0 && !st_is_empty(ln_c)) reg_grat <- c(reg_grat, sf_line_to_svg(ln_c, map_x, map_y, stroke = "#ffffff", stroke_w = 0.32, stroke_op = 0.28))
  }

  sbox_sf <- st_transform(cd_box_wgs84, laea_crs)
  sbox_xy <- st_coordinates(sbox_sf)[, 1:2]
  sbox_d  <- paste0("M", sprintf("%.2f,%.2f", map_x(sbox_xy[1,1]), map_y(sbox_xy[1,2])),
                    "L", paste(sprintf("%.2f,%.2f", map_x(sbox_xy[-1,1]), map_y(sbox_xy[-1,2])), collapse = "L"), "Z")

  ll2reg <- function(lon, lat) {
    xy <- st_coordinates(st_transform(st_sfc(st_point(c(lon, lat)), crs = 4326), laea_crs))
    c(map_x(xy[1, 1]), map_y(xy[1, 2]))
  }
  p_well   <- ll2reg(-2.420, 58.512)
  p_fenno  <- ll2reg(12.2,   59.8)
  p_scot   <- ll2reg(-6.8,   56.5)
  p_mnsh   <- ll2reg( 1.2,   55.35)
  p_rfh    <- ll2reg( 9.5,   56.15)
  p_lbh    <- ll2reg( 0.0,   52.15)
  p_balt   <- ll2reg(20.6,   56.6)
  p_pol    <- ll2reg(16.0,   52.7)
  p_ard    <- ll2reg( 4.6,   49.72)
  p_rhen   <- ll2reg(10.0,   52.65)
  p_rhtr   <- ll2reg(10.3,   50.32)
  p_mgch   <- ll2reg(10.1,   49.02)
  p_dev    <- ll2reg(-3.4,   50.48)
  p_wnor   <- ll2reg( 6.45,  61.55)
  p_stz    <- ll2reg(14.6,   54.9)
  p_grn    <- ll2reg( 0.7,   62.0)
  p_cdtag  <- ll2reg(-4.55,  60.15)
  p_wbf    <- ll2reg(-1.2,   60.45)
  p_cns    <- ll2reg( 3.55,  55.55)
  na_A_ang <- north_angle_deg(-9.8, 60.8, laea_crs)

  sb_400_pt <- (400000 / (xlim_m[2] - xlim_m[1])) * rw
  ly1 <- 309.5; ly2 <- 319.3; ly3 <- 329.1; ly4 <- 338.9; ly5 <- 348.7
  lx1 <- 8.0;   lx2 <- 102.5

  paste0(
    '  <g id="PanelA_GlobalAndRegionalGivetian">\n',
    '    <defs>\n',
    sprintf('      <clipPath id="orthoVecClip"><circle cx="%.2f" cy="%.2f" r="%.2f"/></clipPath>\n', cx, cy, R_px),
    sprintf('      <clipPath id="glbRegBoxClip"><path d="%s"/></clipPath>\n', quad_d),
    sprintf('      <clipPath id="regGivClip"><rect x="%.2f" y="%.2f" width="%.2f" height="%.2f"/></clipPath>\n', rx0, ry0, rw, rh),
    '      <radialGradient id="oceanSphere" cx="38%" cy="35%" r="68%">\n',
    '        <stop offset="0%"   stop-color="#366fa1"/>\n',
    '        <stop offset="55%"  stop-color="#1e4d78"/>\n',
    '        <stop offset="100%" stop-color="#0f2c4a"/>\n',
    '      </radialGradient>\n',
    # Panel A & D pure-vector lithofacies patterns
    '      <pattern id="patOrcLake" width="7.8" height="3.4" patternUnits="userSpaceOnUse">\n',
    '        <rect width="7.8" height="3.4" fill="#d7ecf8"/>\n',
    '        <line x1="0.8" y1="1.7" x2="5.0" y2="1.7" stroke="#3b729c" stroke-width="0.38" stroke-opacity="0.62"/>\n',
    '      </pattern>\n',
    '      <pattern id="patShallowLake" width="8.6" height="4.2" patternUnits="userSpaceOnUse">\n',
    '        <rect width="8.6" height="4.2" fill="#d8edf9"/>\n',
    '        <line x1="1.0" y1="2.1" x2="4.6" y2="2.1" stroke="#4c84ad" stroke-width="0.36" stroke-opacity="0.52"/>\n',
    '      </pattern>\n',
    '      <pattern id="patDeepLake" width="5.8" height="2.6" patternUnits="userSpaceOnUse">\n',
    '        <rect width="5.8" height="2.6" fill="#7cb6e0"/>\n',
    '        <line x1="0.4" y1="1.3" x2="4.3" y2="1.3" stroke="#123d63" stroke-width="0.46" stroke-opacity="0.72"/>\n',
    '      </pattern>\n',
    '      <pattern id="patLakeSeis" width="6.0" height="6.0" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">\n',
    '        <rect width="6.0" height="6.0" fill="#cce4f4"/>\n',
    '        <line x1="0" y1="3.0" x2="6.0" y2="3.0" stroke="#5b93ba" stroke-width="0.48" stroke-opacity="0.62"/>\n',
    '      </pattern>\n',
    '      <pattern id="patUplandSeis" width="5.6" height="5.6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">\n',
    '        <rect width="5.6" height="5.6" fill="#dfd2b8"/>\n',
    '        <line x1="0" y1="2.8" x2="5.6" y2="2.8" stroke="#8a7450" stroke-width="0.45" stroke-opacity="0.55"/>\n',
    '      </pattern>\n',
    '      <pattern id="patFanDots" width="4.4" height="4.4" patternUnits="userSpaceOnUse">\n',
    '        <rect width="4.4" height="4.4" fill="#f2e4be"/>\n',
    '        <circle cx="1.2" cy="1.2" r="0.50" fill="#94743b" fill-opacity="0.52"/>\n',
    '        <circle cx="3.3" cy="3.2" r="0.40" fill="#94743b" fill-opacity="0.44"/>\n',
    '      </pattern>\n',
    '      <marker id="marArrow" viewBox="0 0 8 8" refX="6.5" refY="4" markerWidth="4.5" markerHeight="4.5" orient="auto-start-reverse">\n',
    '        <path d="M 1,1.2 L 7,4 L 1,6.8 z" fill="#134c78"/>\n',
    '      </marker>\n',
    '      <marker id="marArrowTeal" viewBox="0 0 8 8" refX="6.5" refY="4" markerWidth="4.8" markerHeight="4.8" orient="auto-start-reverse">\n',
    '        <path d="M 1,1.2 L 7,4 L 1,6.8 z" fill="#0d7c54"/>\n',
    '      </marker>\n',
    '      <marker id="flowArrow" viewBox="0 0 8 8" refX="6.2" refY="4" markerWidth="4.0" markerHeight="4.0" orient="auto">\n',
    '        <path d="M 1,1.4 L 6.8,4 L 1,6.6" fill="none" stroke="#54442d" stroke-width="1.25" stroke-linecap="round" stroke-linejoin="round"/>\n',
    '      </marker>\n',
    '    </defs>\n',
    '    <text x="8" y="20" font-family="Arial, Helvetica, sans-serif" font-size="12.5" font-weight="bold" fill="#1d1d1b">A</text>\n',
    sprintf('    <text x="%.1f" y="20" font-family="Arial, Helvetica, sans-serif" font-size="9.2" font-weight="bold" fill="#1d1d1b" text-anchor="middle">Middle Devonian (~385 Ma)</text>\n', cx),
    sprintf('    <circle cx="%.2f" cy="%.2f" r="%.2f" fill="url(#oceanSphere)" stroke="none"/>\n', cx, cy, R_px),
    '    <g clip-path="url(#orthoVecClip)">\n',
    paste(grat, collapse = "\n"), '\n',
    '      <g id="vec385_shelf">\n',     ortho_sfc_to_paths(ks_shelf_p, "#4f8ec4", "#2e6592", 0.22), '\n      </g>\n',
    '      <g id="vec385_land">\n',      ortho_sfc_to_paths(ks_land_p,  "#d8caa8", "#7d6d50", 0.30), '\n      </g>\n',
    '      <g id="vec385_reg_fused">\n',
    glb_v36_deep, '\n', glb_v36_shlf, '\n', glb_v36_land, '\n', glb_v36_orca, '\n',
    '      </g>\n',
    '      <g id="vec385_modcoast">\n',  paste(mod_paths, collapse = "\n"), '\n      </g>\n',
    sprintf('      <path fill="none" stroke="#ffd84d" stroke-width="0.95" stroke-dasharray="3.2,2.0" d="%s"/>\n', eq_d),
    '    </g>\n',
    sprintf('    <circle cx="%.2f" cy="%.2f" r="%.2f" fill="none" stroke="#1b3a57" stroke-width="0.75"/>\n', cx, cy, R_px),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.4" font-weight="bold" fill="#ffd84d" stroke="#0f2c4a" stroke-width="1.6" paint-order="stroke">Equator</text>\n', eq_pt[1, 1] + 2, eq_pt[1, 2] - 2.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.2" font-weight="bold" fill="#ffffff" stroke="#0f2c4a" stroke-width="1.5" paint-order="stroke" text-anchor="middle">30°S</text>\n', s30_pt[1, 1] - 4.0, s30_pt[1, 2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" font-style="italic" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Laurussia</text>\n', laur_pt[1, 1], laur_pt[1, 2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" font-style="italic" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Gondwana</text>\n', gond_pt[1, 1], gond_pt[1, 2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.4" font-style="italic" fill="#cfe4f7" stroke="#0f2c4a" stroke-width="1.3" paint-order="stroke" text-anchor="middle" transform="rotate(-32 %.1f %.1f)">Rheic Ocean</text>\n', rhe_pt[1, 1] + 1.5, rhe_pt[1, 2] - 0.5, rhe_pt[1, 1] + 1.5, rhe_pt[1, 2] - 0.5),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#2f3f52" stroke-width="0.62" stroke-opacity="0.85"/>\n', q_sw[1, 1], q_sw[1, 2], rx0, ry0),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#2f3f52" stroke-width="0.62" stroke-opacity="0.85"/>\n', q_se[1, 1], q_se[1, 2], rx0 + rw, ry0),
    sprintf('    <path d="%s" fill="none" stroke="#1d1d1b" stroke-width="0.90" stroke-linejoin="round"/>\n', quad_d),
    sprintf('    <circle cx="%.2f" cy="%.2f" r="2.0" fill="#ffffff"/>\n', w_glb[1, 1], w_glb[1, 2]),
    sprintf('    <circle cx="%.2f" cy="%.2f" r="1.35" fill="#e31a1c"/>\n', w_glb[1, 1], w_glb[1, 2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.8" font-weight="bold" fill="#1d1d1b" text-anchor="middle">Givetian (NW Europe &amp; North Sea)</text>\n', rx0 + rw/2, ry0 - 3.6),
    '    <g clip-path="url(#regGivClip)">\n',
    sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#d8caa8"/>\n', rx0, ry0, rw, rh),
    sf_poly_to_svg(p_high,   map_x, map_y, fill = "#d8caa8", stroke = "#8a7a5c", stroke_w = 0.35), '\n',
    sf_poly_to_svg(p_cont,   map_x, map_y, fill = "#eed596", stroke = "#b08c42", stroke_w = 0.38), '\n',
    sf_poly_to_svg(p_marg,   map_x, map_y, fill = "#9fd3c7", stroke = "#4b8c7d", stroke_w = 0.38), '\n',
    sf_poly_to_svg(p_orca,   map_x, map_y, fill = "url(#patOrcLake)", stroke = "#2e6592", stroke_w = 0.44), '\n',
    sf_poly_to_svg(p_carb,   map_x, map_y, fill = "#5ba0d4", stroke = "#275d8a", stroke_w = 0.40), '\n',
    sf_poly_to_svg(p_deep,   map_x, map_y, fill = "#245482", stroke = "#143554", stroke_w = 0.40), '\n',
    sf_poly_to_svg(intra_hi, map_x, map_y, fill = "#cbb692", stroke = "#6e5a3b", stroke_w = 0.30), '\n',
    paste(reg_grat, collapse = "\n"), '\n',
    sf_line_to_svg(coast_eu,    map_x, map_y, stroke = "#2f2a22", stroke_w = 0.34, stroke_op = 0.72), '\n',
    sf_line_to_svg(flt_A_onsh,  map_x, map_y, stroke = "#333333", stroke_w = 0.30, stroke_op = 0.50), '\n',
    sf_line_to_svg(flt_A_princ, map_x, map_y, stroke = "#1d1d1b", stroke_w = 0.55, stroke_op = 0.85), '\n',
    sf_line_to_svg(flt_A_dev,   map_x, map_y, stroke = "#1d1d1b", stroke_w = 0.58, stroke_op = 0.85), '\n',
    sf_line_to_svg(flt_A_sut,   map_x, map_y, stroke = "#262626", stroke_w = 0.55, stroke_op = 0.72, dash = "2.6,1.6"), '\n',
    sprintf('      <path d="%s" fill="none" stroke="#ffffff" stroke-width="1.9" stroke-linejoin="round"/>\n', sbox_d),
    sprintf('      <path d="%s" fill="none" stroke="#e31a1c" stroke-width="1.10" stroke-linejoin="round"/>\n', sbox_d),
    sprintf('      <circle cx="%.2f" cy="%.2f" r="2.35" fill="#ffffff"/><circle cx="%.2f" cy="%.2f" r="1.65" fill="#e31a1c" stroke="#7a0000" stroke-width="0.35"/>\n', p_well[1], p_well[2], p_well[1], p_well[2]),
    # Crisp, hierarchy-ordered, zero-overlap multi-atlas labels (all >= 6.0 pt for journal legibility)
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Fenno-Scandian</text>\n', p_fenno[1] + 2, p_fenno[2] - 2.4),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.8" paint-order="stroke" text-anchor="middle">High</text>\n', p_fenno[1] + 2, p_fenno[2] + 5.6),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.6" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.7" paint-order="stroke" text-anchor="middle">Scottish</text>\n', p_scot[1] + 3.5, p_scot[2] - 2.2),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.6" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.7" paint-order="stroke" text-anchor="middle">Highlands</text>\n', p_scot[1] + 3.5, p_scot[2] + 5.2),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.6" paint-order="stroke" text-anchor="middle">MNSH</text>\n', p_mnsh[1] + 0.5, p_mnsh[2] + 2.0),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(10 %.1f %.1f)">Ringkøbing-Fyn</text>\n', p_rfh[1] + 1.0, p_rfh[2] + 1.0, p_rfh[1] + 1.0, p_rfh[2] + 1.0),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.2" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.6" paint-order="stroke" text-anchor="middle" transform="rotate(14 %.1f %.1f)">London-Brabant</text>\n', p_lbh[1] - 1.0, p_lbh[2] - 1.5, p_lbh[1] - 1.0, p_lbh[2] + 1.5),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.2" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.6" paint-order="stroke" text-anchor="middle" transform="rotate(14 %.1f %.1f)">Massif</text>\n', p_lbh[1] - 1.0, p_lbh[2] + 5.2, p_lbh[1] - 1.0, p_lbh[2] + 1.5),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.1" font-style="italic" font-weight="bold" fill="#175246" stroke="#9fd3c7" stroke-width="1.6" paint-order="stroke" text-anchor="end">Baltic</text>\n', rx0 + rw - 2.6, p_balt[2] - 2.2),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.1" font-style="italic" font-weight="bold" fill="#175246" stroke="#9fd3c7" stroke-width="1.6" paint-order="stroke" text-anchor="end">Basin</text>\n', rx0 + rw - 2.6, p_balt[2] + 4.8),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-style="italic" fill="#6b501c" stroke="#d8caa8" stroke-width="1.6" paint-order="stroke" text-anchor="start">W. Norway</text>\n', p_wnor[1] + 1.5, p_wnor[2] + 1.5),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-style="italic" font-weight="bold" fill="#092947" stroke="#5ba0d4" stroke-width="1.6" paint-order="stroke" text-anchor="middle">N. German-</text>\n', p_pol[1] - 1.5, p_pol[2] - 2.2),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-style="italic" font-weight="bold" fill="#092947" stroke="#5ba0d4" stroke-width="1.6" paint-order="stroke" text-anchor="middle">Polish Basin</text>\n', p_pol[1] - 1.5, p_pol[2] + 4.6),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.3" font-style="italic" font-weight="bold" fill="#dcebf7" stroke="#245482" stroke-width="1.6" paint-order="stroke" text-anchor="middle" transform="rotate(-13 %.1f %.1f)">Rhenohercynian</text>\n', p_rhtr[1] - 1.0, p_rhtr[2] - 2.4, p_rhtr[1] - 1.0, p_rhtr[2]),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.3" font-style="italic" font-weight="bold" fill="#dcebf7" stroke="#245482" stroke-width="1.6" paint-order="stroke" text-anchor="middle" transform="rotate(-13 %.1f %.1f)">Ocean</text>\n', p_rhtr[1] + 0.0, p_rhtr[2] + 4.8, p_rhtr[1] - 1.0, p_rhtr[2]),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" font-weight="bold" fill="#463722" stroke="#d8caa8" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(-11 %.1f %.1f)">Mid-German High</text>\n', p_mgch[1] - 9.0, p_mgch[2] + 1.0, p_mgch[1] - 9.0, p_mgch[2] + 1.0),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-weight="bold" fill="#0b2f52" stroke="#5ba0d4" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Ardennes</text>\n', p_ard[1] - 2.0, p_ard[2] + 2.5),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-style="italic" fill="#0b2f52" stroke="#5ba0d4" stroke-width="1.5" paint-order="stroke" text-anchor="middle">S. Devon</text>\n', p_dev[1] + 2.0, p_dev[2] + 1.5),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.9" font-style="italic" font-weight="bold" fill="#08243d" stroke="#5ba0d4" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(38 %.1f %.1f)">Central</text>\n', p_cns[1] + 2.5, p_cns[2] - 2.4, p_cns[1] + 2.5, p_cns[2]),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.9" font-style="italic" font-weight="bold" fill="#08243d" stroke="#5ba0d4" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(38 %.1f %.1f)">North Sea</text>\n', p_cns[1] + 2.5, p_cns[2] + 4.2, p_cns[1] + 2.5, p_cns[2]),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.8" font-weight="bold" fill="#262626" stroke="#d8caa8" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(28 %.1f %.1f)">STZ-TTZ</text>\n', p_stz[1] + 6.5, p_stz[2] - 5.0, p_stz[1] + 6.5, p_stz[2] - 5.0),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.8" font-weight="bold" fill="#1d1d1b" stroke="#d7ecf8" stroke-width="1.5" paint-order="stroke" transform="rotate(-68 %.1f %.1f)">WBF</text>\n', p_wbf[1] + 0.8, p_wbf[2] + 10.5, p_wbf[1] + 0.8, p_wbf[2] + 10.5),
    sprintf('      <path d="M %.1f,%.1f L %.1f,%.1f" fill="none" stroke="#1b4263" stroke-width="0.82" marker-end="url(#marArrow)"/>\n',
            p_grn[1] - 1.0, ry0 + 17.5, p_grn[1] + 1.5, ry0 + 4.2),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-style="italic" fill="#1b4263" stroke="#d8caa8" stroke-width="1.5" paint-order="stroke" text-anchor="end">To E.</text>\n', p_grn[1] - 5.8, ry0 + 8.5),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.0" font-style="italic" fill="#1b4263" stroke="#d8caa8" stroke-width="1.5" paint-order="stroke" text-anchor="end">Greenland</text>\n', p_grn[1] - 5.8, ry0 + 15.0),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" font-weight="bold" fill="#e31a1c" stroke="#d8caa8" stroke-width="2.1" paint-order="stroke" text-anchor="middle">C</text>\n', p_cdtag[1] - 0.5, p_cdtag[2] + 2.5),
    north_arrow_svg(rx0 + 13.5, ry0 + 21.0, angle_deg = na_A_ang, scale = 0.96, halo = "#d8caa8"),
    sprintf('      <rect x="%.1f" y="%.1f" width="%.1f" height="15.0" rx="1.2" fill="#ffffff" fill-opacity="0.88" stroke="none"/>\n', rx0 + rw - sb_400_pt - 7.0, ry0 + rh - 18.2, sb_400_pt + 5.5),
    sprintf('      <path d="M %.1f,%.1f v 2.6 h %.2f v -2.6" fill="none" stroke="#1d1d1b" stroke-width="0.78"/>\n', rx0 + rw - sb_400_pt - 4.2, ry0 + rh - 8.2, sb_400_pt),
    sprintf('      <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.6" fill="#1d1d1b" text-anchor="middle">400 km</text>\n', rx0 + rw - sb_400_pt/2 - 4.2, ry0 + rh - 9.8),
    '    </g>\n',
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="none" stroke="#1d1d1b" stroke-width="0.75"/>\n', rx0, ry0, rw, rh),
    # 5-row compact multi-atlas Panel A2 legend (10 clean entries, 6.5 pt)
    sprintf('    <rect x="%.1f" y="%.1f" width="7.8" height="5.4" fill="#d8caa8" stroke="#8a7a5c" stroke-width="0.42"/>\n', lx1, ly1 - 4.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Emerged land / highs</text>\n', lx1 + 10.0, ly1),
    sprintf('    <rect x="%.1f" y="%.1f" width="7.8" height="5.4" fill="#eed596" stroke="#b08c42" stroke-width="0.42"/>\n', lx2, ly1 - 4.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Continental / fluvial ORS</text>\n', lx2 + 10.0, ly1),
    sprintf('    <rect x="%.1f" y="%.1f" width="7.8" height="5.4" fill="url(#patOrcLake)" stroke="#2e6592" stroke-width="0.42"/>\n', lx1, ly2 - 4.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Lacustrine (Orcadian)</text>\n', lx1 + 10.0, ly2),
    sprintf('    <rect x="%.1f" y="%.1f" width="7.8" height="5.4" fill="#9fd3c7" stroke="#4b8c7d" stroke-width="0.42"/>\n', lx2, ly2 - 4.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Coastal / marginal deltaic</text>\n', lx2 + 10.0, ly2),
    sprintf('    <rect x="%.1f" y="%.1f" width="7.8" height="5.4" fill="#5ba0d4" stroke="#275d8a" stroke-width="0.42"/>\n', lx1, ly3 - 4.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Carbonate shelf &amp; reefs</text>\n', lx1 + 10.0, ly3),
    sprintf('    <rect x="%.1f" y="%.1f" width="7.8" height="5.4" fill="#245482" stroke="#143554" stroke-width="0.42"/>\n', lx2, ly3 - 4.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Rhenohercynian Ocean</text>\n', lx2 + 10.0, ly3),
    sprintf('    <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#1d1d1b" stroke-width="0.82"/>\n', lx1, ly4 - 2.0, lx1 + 7.8, ly4 - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Devonian fault</text>\n', lx1 + 10.0, ly4),
    sprintf('    <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#262626" stroke-width="0.78" stroke-dasharray="2.2,1.2"/>\n', lx2, ly4 - 2.0, lx2 + 7.8, ly4 - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Caledonian-Tornquist suture</text>\n', lx2 + 10.0, ly4),
    sprintf('    <rect x="%.1f" y="%.1f" width="7.8" height="5.0" fill="none" stroke="#e31a1c" stroke-width="1.00"/>\n', lx1, ly5 - 4.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" fill="#222222">Study area (Panel C)</text>\n', lx1 + 10.0, ly5),
    sprintf('    <circle cx="%.1f" cy="%.1f" r="2.2" fill="#e31a1c" stroke="#7a0000" stroke-width="0.40"/>\n', lx2 + 3.9, ly5 - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" font-weight="bold" fill="#c81010">Well 12/13-1 (this study)</text>\n', lx2 + 10.0, ly5),
    '  </g>\n'
  )
}

# ==============================================================================
# 2. PANEL B: Pure-Vector Orcadian Basin Stratigraphic Column + Key
# ==============================================================================
build_clean_strat_column <- function(x0 = 211, y0 = 12, panel_lab = "B") {
  x_ch0 <- x0 + 2;   x_ch1 <- x_ch0 + 16.5
  x_gp0 <- x_ch1;    x_gp1 <- x_gp0 + 15.5
  x_pf0 <- x_gp1;    x_pf1 <- x_pf0 + 53.0
  x_li0 <- x_pf1;    x_li1 <- x_li0 + 44.0
  x_df0 <- x_li1;    x_df1 <- x_df0 + 93.0
  x_bk  <- x_df1 + 2.0
  box_x <- x_bk + 5.5
  box_w <- 44.5; box_h <- 22.0

  y_top  <- y0 + 26.0; y_carb <- y0 + 40.0; y_uors <- y0 + 74.0
  y_emar <- y0 + 90.5; y_eflg <- y0 + 106.5; y_esst <- y0 + 121.5
  y_uorc <- y0 + 153.5; y_afb1 <- y0 + 153.5; y_afb2 <- y0 + 158.5
  y_lorc <- y0 + 195.0; y_lsrf <- y0 + 209.0; y_stru <- y0 + 252.0; y_base <- y0 + 264.0
  y_fras <- y_uors; y_giv <- y_afb1; y_eif <- y_lsrf; y_ems <- y0 + 236.0

  xm <- function(frac) x_li0 + frac * (x_li1 - x_li0)
  shale_pts <- rbind(
    c(xm(0.15), y_stru - 2), c(xm(0.75), y_stru - 5), c(xm(0.42), y_stru - 9),
    c(xm(0.30), y_stru - 16), c(xm(0.45), y_stru - 22), c(xm(0.20), y_stru - 29),
    c(xm(0.32), y_stru - 35), c(xm(0.15), y_lsrf),
    c(xm(0.95), y_lsrf), c(xm(0.65), y_lorc + 5), c(xm(0.40), y_lorc),
    c(xm(0.55), y_lorc - 8), c(xm(0.25), y_lorc - 15), c(xm(0.45), y_lorc - 22),
    c(xm(0.28), y_lorc - 28), c(xm(0.42), y_afb2),
    c(xm(1.00), y_afb2), c(xm(1.00), y_stru - 2)
  )
  shale_upper_pts <- rbind(
    c(xm(0.42), y_afb1), c(xm(0.25), y_afb1 - 6), c(xm(0.52), y_afb1 - 12),
    c(xm(0.30), y_afb1 - 18), c(xm(0.55), y_afb1 - 24), c(xm(0.38), y_esst),
    c(xm(0.95), y_esst), c(xm(0.92), y_eflg),
    c(xm(0.36), y_eflg - 3), c(xm(0.60), y_eflg - 8), c(xm(0.35), y_eflg - 12),
    c(xm(0.72), y_emar), c(xm(0.88), y_uors + 5), c(xm(1.00), y_uors + 5),
    c(xm(1.00), y_afb1)
  )
  cong_pts <- rbind(
    c(x_li0, y_lsrf), c(xm(0.52), y_lsrf), c(xm(0.88), y_lorc + 7),
    c(xm(0.40), y_lorc), c(xm(0.55), y_lorc - 8), c(xm(0.25), y_lorc - 15),
    c(xm(0.45), y_lorc - 22), c(xm(0.28), y_lorc - 28), c(xm(0.42), y_afb2),
    c(x_li0, y_afb2)
  )
  tayport_pts <- rbind(
    c(xm(0.65), y_top), c(xm(0.82), y_top + 6), c(xm(0.55), y_top + 11),
    c(xm(0.95), y_top + 16), c(x_li1, y_top + 18), c(x_li1, y_top)
  )
  marl_pts <- rbind(
    c(xm(0.32), y_uors), c(xm(0.78), y_uors + 6.5), c(x_li1, y_uors + 6.5), c(x_li1, y_uors)
  )
  poly_str <- function(mat) paste0("M", sprintf("%.2f,%.2f", mat[1,1], mat[1,2]), "L", paste(sprintf("%.2f,%.2f", mat[-1,1], mat[-1,2]), collapse = "L"), "Z")

  w_top <- y_uors; w_bot <- y_afb2 + 7.5; w_x <- x_li1 - 1.5
  tag_mid <- (y_uors + y_esst) / 2; afb_mid <- (y_afb1 + y_afb2) / 2

  ly0 <- y_base + 18.0; lx0 <- x_ch0; lw <- (box_x + box_w) - lx0; lh <- 51.0
  col_xs <- lx0 + c(5, 102, 186); row_ys <- ly0 + c(9, 23, 37); sw_w <- 14.0; sw_h <- 9.0
  leg_items <- list(
    list(1, 1, "#fbf5b8", "Sandstone"), list(1, 2, "url(#patSandSilt)", "Sandstone/siltstone"), list(1, 3, "#fde6b8", "Conglomerate"),
    list(2, 1, "#b4daf5", "Limestone"), list(2, 2, "#d3e8f5", "Marl"), list(2, 3, "#d6d8db", "Shale"),
    list(3, 1, "url(#patMeta)", "Metamorphic"), list(3, 2, "url(#patIntr)", "Intrusive"), list(3, 3, "#9eaad8", "Fish bed / marker")
  )
  leg_svgs <- sapply(leg_items, function(it) {
    cx_i <- col_xs[it[[1]]]; ry_i <- row_ys[it[[2]]]
    sprintf('    <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" stroke="#1d1d1b" stroke-width="0.55"/>\n    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">%s</text>',
            cx_i, ry_i, sw_w, sw_h, it[[3]], cx_i + sw_w + 4.2, ry_i + 7.4, it[[4]])
  })

  paste0(
    '  <g id="PanelB_CleanStratigraphy">\n',
    '    <defs>\n',
    '      <pattern id="patSandSilt" width="6" height="5" patternUnits="userSpaceOnUse"><rect width="6" height="5" fill="#fbf5b8"/><rect y="2.2" width="6" height="1.7" fill="#f7d5be"/></pattern>\n',
    '      <pattern id="patMeta" width="10" height="6" patternUnits="userSpaceOnUse"><rect width="10" height="6" fill="#dfd0be"/><path d="M0,3 Q2.5,1 5,3 T10,3" fill="none" stroke="#5b4d3e" stroke-width="0.55"/></pattern>\n',
    '      <pattern id="patIntr" width="8" height="8" patternUnits="userSpaceOnUse"><rect width="8" height="8" fill="#dfd4c4"/><path d="M4,1.5 V6.5 M1.5,4 H6.5" stroke="#5b4d3e" stroke-width="0.5"/></pattern>\n',
    '      <pattern id="patVolc" width="9" height="8" patternUnits="userSpaceOnUse"><rect width="9" height="8" fill="#f49c82"/><path d="M2,1.5 L3.5,5 L5,1.5" fill="none" stroke="#5a2c20" stroke-width="0.5"/></pattern>\n',
    sprintf('      <clipPath id="stratColClip"><rect x="%.2f" y="%.2f" width="%.2f" height="%.2f"/></clipPath>\n', x_li0, y_top, x_li1 - x_li0, y_base - y_top),
    '    </defs>\n',
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="12.5" font-weight="bold" fill="#1d1d1b">%s</text>\n', x0, y0 + 8.0, panel_lab),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="10.2" font-weight="bold" fill="#1d1d1b" text-anchor="middle">ORCADIAN BASIN</text>\n', (x_li0 + x_li1)/2 + 12, y_top - 5.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">Chrono-</text>\n', (x_ch0 + x_ch1)/2, y_top - 10.8),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">strat.</text>\n', (x_ch0 + x_ch1)/2, y_top - 2.8),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#84aa71" stroke="#333333" stroke-width="0.45"/>\n', x_ch0, y_top,  x_ch1-x_ch0, y_carb-y_top),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#f4e29e" stroke="#333333" stroke-width="0.45"/>\n', x_ch0, y_carb, x_ch1-x_ch0, y_fras-y_carb),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#e8cb7d" stroke="#333333" stroke-width="0.45"/>\n', x_ch0, y_fras, x_ch1-x_ch0, y_giv-y_fras),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#dfc06f" stroke="#333333" stroke-width="0.45"/>\n', x_ch0, y_giv,  x_ch1-x_ch0, y_eif-y_giv),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#d3ab59" stroke="#333333" stroke-width="0.45"/>\n', x_ch0, y_eif,  x_ch1-x_ch0, y_ems-y_eif),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#c99c4a" stroke="#333333" stroke-width="0.45"/>\n', x_ch0, y_ems,  x_ch1-x_ch0, y_base-y_ems),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Carb.</text>\n', (x_ch0+x_ch1)/2+2.3, (y_top+y_carb)/2, (x_ch0+x_ch1)/2+2.3, (y_top+y_carb)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.2" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Fras./</text>\n', (x_ch0+x_ch1)/2-0.8, (y_carb+y_fras)/2, (x_ch0+x_ch1)/2-0.8, (y_carb+y_fras)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.2" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Fam.</text>\n',  (x_ch0+x_ch1)/2+6.4, (y_carb+y_fras)/2, (x_ch0+x_ch1)/2+6.4, (y_carb+y_fras)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Givetian</text>\n', (x_ch0+x_ch1)/2+2.8, (y_fras+y_giv)/2, (x_ch0+x_ch1)/2+2.8, (y_fras+y_giv)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Eifelian</text>\n', (x_ch0+x_ch1)/2+2.8, (y_giv+y_eif)/2, (x_ch0+x_ch1)/2+2.8, (y_giv+y_eif)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Emsian</text>\n',   (x_ch0+x_ch1)/2+2.7, (y_eif+y_ems)/2, (x_ch0+x_ch1)/2+2.7, (y_eif+y_ems)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Pragian</text>\n',  (x_ch0+x_ch1)/2+2.7, (y_ems+y_base)/2, (x_ch0+x_ch1)/2+2.7, (y_ems+y_base)/2),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_gp1, y_top, x_gp1, y_base),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_gp0, y_uors, x_li0, y_uors),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_gp0, y_lsrf, x_li0, y_lsrf),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.2" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Upper ORS</text>\n', (x_gp0+x_gp1)/2+2.4, (y_top+y_uors)/2, (x_gp0+x_gp1)/2+2.4, (y_top+y_uors)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Middle Old Red Group</text>\n', (x_gp0+x_gp1)/2+2.6, (y_uors+y_lsrf)/2, (x_gp0+x_gp1)/2+2.6, (y_uors+y_lsrf)/2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.2" fill="#1d1d1b" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">Lower ORS</text>\n', (x_gp0+x_gp1)/2+2.4, (y_lsrf+y_base)/2, (x_gp0+x_gp1)/2+2.4, (y_lsrf+y_base)/2),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_pf0, y_esst, x_li0, y_esst),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_pf0, y_afb1, x_li0, y_afb1),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b" text-anchor="middle">Buchan</text>\n', (x_pf0+x_pf1)/2, (y_top+y_uors)/2 - 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b" text-anchor="middle">Formation</text>\n', (x_pf0+x_pf1)/2, (y_top+y_uors)/2 + 8.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b" text-anchor="middle">Eday Group</text>\n', (x_pf0+x_pf1)/2, (y_uors+y_esst)/2 + 2.6),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">Upper</text>\n', (x_pf0+x_pf1)/2, (y_esst+y_afb1)/2 - 6.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">Strath Rory</text>\n', (x_pf0+x_pf1)/2, (y_esst+y_afb1)/2 + 2.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">Formation</text>\n', (x_pf0+x_pf1)/2, (y_esst+y_afb1)/2 + 11.2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">Lower</text>\n', (x_pf0+x_pf1)/2, (y_afb2+y_lsrf)/2 - 11.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">Strath Rory</text>\n', (x_pf0+x_pf1)/2, (y_afb2+y_lsrf)/2 - 2.2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" fill="#1d1d1b" text-anchor="middle">Formation</text>\n', (x_pf0+x_pf1)/2, (y_afb2+y_lsrf)/2 + 6.6),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.55" stroke-dasharray="2.0,1.5"/>\n', x_pf0 + 4, y_lsrf, x_li0, y_lsrf),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" fill="#333333" text-anchor="middle">Local unconf.</text>\n', (x_pf0+x_pf1)/2, y_lsrf - 3.0),
    '    <g clip-path="url(#stratColClip)">\n',
    sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#fbf5b8"/>\n', x_li0, y_top, x_li1-x_li0, y_base-y_top),
    sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="url(#patSandSilt)"/>\n', x_li0, y_emar, x_li1-x_li0, y_eflg-y_emar),
    sprintf('      <path d="%s" fill="#fde6b8" stroke="#555555" stroke-width="0.35"/>\n', poly_str(cong_pts)),
    sprintf('      <path d="%s" fill="#d6d8db" stroke="#444444" stroke-width="0.40"/>\n', poly_str(shale_pts)),
    sprintf('      <path d="%s" fill="#d6d8db" stroke="#444444" stroke-width="0.40"/>\n', poly_str(shale_upper_pts)),
    sprintf('      <path d="%s" fill="#d3e8f5" stroke="#444444" stroke-width="0.40"/>\n', poly_str(marl_pts)),
    sprintf('      <path d="%s" fill="#f7d5be" stroke="#555555" stroke-width="0.35"/>\n', poly_str(tayport_pts)),
    sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="2.4" fill="#9fbce6" stroke="#444444" stroke-width="0.35"/>\n', x_li0, y_eflg - 2.4, x_li1-x_li0),
    sprintf('      <polygon points="%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f" fill="#9eaad8" stroke="#333333" stroke-width="0.45"/>\n',
            x_li0, (y_afb1+y_afb2)/2, x_li0+6, y_afb1, x_li1, y_afb1, x_li1, y_afb2, x_li0+6, y_afb2),
    sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="url(#patMeta)" stroke="#444444" stroke-width="0.40"/>\n', x_li0, y_stru, (x_li1-x_li0)*0.55, y_base-y_stru),
    sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="url(#patIntr)" stroke="#444444" stroke-width="0.40"/>\n', x_li0+(x_li1-x_li0)*0.55, y_stru, (x_li1-x_li0)*0.45, y_base-y_stru),
    '    </g>\n',
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="none" stroke="#1d1d1b" stroke-width="0.60"/>\n', x_li0, y_top, x_li1-x_li0, y_base-y_top),
    sprintf('    <rect x="%.2f" y="%.2f" width="5.0" height="1.5" fill="#1d1d1b"/>\n', x_li1 - 6.0, y_uors - 10.5),
    sprintf('    <rect x="%.2f" y="%.2f" width="5.0" height="1.5" fill="#1d1d1b"/>\n', x_li1 - 6.0, y_uors - 7.0),
    sprintf('    <rect x="%.2f" y="%.2f" width="5.0" height="1.5" fill="#1d1d1b"/>\n', x_li1 - 6.0, y_uors - 3.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.4" fill="#1d1d1b">Proximal</text>\n', x_li0 - 6.0, y_base + 9.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.4" fill="#1d1d1b" text-anchor="end">Distal</text>\n', x_li1 + 7.5, y_base + 9.0),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_li1, y_uors, x_df1, y_uors),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_li1, y_emar, x_df1, y_emar),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_li1, y_eflg, x_df1, y_eflg),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_li1, y_esst, x_df1, y_esst),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_li1, y_lorc, x_df1, y_lorc),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#555555" stroke-width="0.45"/>\n', x_li1, y_lsrf, x_df1, y_lsrf),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Tayport Formation</text>\n', x_df0 + 3.5, y_top + 11.0),
    sprintf('    <path d="M %.1f,%.1f h 2.2 v 10.5 h -2.2" fill="none" stroke="#333333" stroke-width="0.5"/>\n', x_df0 + 2.0, y_uors - 12.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Marine incursions</text>\n', x_df0 + 6.5, y_uors - 4.2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Eday Marl Formation</text>\n', x_df0 + 3.5, (y_uors+y_emar)/2 + 2.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Eday Flagstone Fm.</text>\n', x_df0 + 3.5, (y_emar+y_eflg)/2 + 2.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Lower Eday Sandstone</text>\n', x_df0 + 3.5, (y_eflg+y_esst)/2 + 2.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Upper Orcadia Fm.</text>\n', x_df0 + 3.5, (y_esst+y_afb1)/2 + 2.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.4" font-weight="bold" fill="#2c3566">Achanarras Fish Bed(s)</text>\n', x_df0 + 3.0, (y_afb1+y_afb2)/2 + 2.6),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Lower Orcadia Fm.</text>\n', x_df0 + 3.5, (y_afb2+y_lorc)/2 + 2.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.9" fill="#1d1d1b">Lower Strath Rory Fm.</text>\n', x_df0 + 3.5, (y_lorc+y_lsrf)/2 + 2.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Struie Formation</text>\n', x_df0 + 3.5, (y_lsrf+y_stru)/2 + 2.7),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" fill="#1d1d1b">Basement</text>\n', x_df0 + 3.5, (y_stru+y_base)/2 + 2.7),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#d91e18" stroke-width="2.4"/>\n', w_x, w_top, w_x, w_bot),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#d91e18" stroke-width="1.1"/>\n', w_x - 3.5, w_top, w_x + 1.5, w_top),
    sprintf('    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#d91e18" stroke-width="1.1"/>\n', w_x - 3.5, w_bot, w_x + 1.5, w_bot),
    sprintf('    <text x="%.2f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" font-weight="bold" fill="#ffffff" stroke="#ffffff" stroke-width="2.8" text-anchor="middle" transform="rotate(-90 %.2f %.2f)">Well 12/13-1</text>\n',
            w_x - 5.2, (w_top+w_bot)/2, w_x - 5.2, (w_top+w_bot)/2),
    sprintf('    <text x="%.2f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.0" font-weight="bold" fill="#c81010" text-anchor="middle" transform="rotate(-90 %.2f %.2f)">Well 12/13-1</text>\n',
            w_x - 5.2, (w_top+w_bot)/2, w_x - 5.2, (w_top+w_bot)/2),
    sprintf('    <path d="M %.1f,%.2f H %.1f V %.2f H %.1f M %.1f,%.2f H %.1f" fill="none" stroke="#2d2d2d" stroke-width="1.0"/>\n',
            x_bk - 2.5, y_uors, x_bk + 1.8, y_esst, x_bk - 2.5, x_bk + 1.8, tag_mid, box_x),
    sprintf('    <rect x="%.1f" y="%.2f" width="%.1f" height="%.1f" rx="2.2" fill="#363636"/>\n', box_x, tag_mid - box_h/2, box_w, box_h),
    sprintf('    <text x="%.1f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" font-weight="bold" fill="#ffffff" text-anchor="middle">Taghanic</text>\n', box_x + box_w/2, tag_mid - 1.8),
    sprintf('    <text x="%.1f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" font-weight="bold" fill="#ffffff" text-anchor="middle">Crisis</text>\n', box_x + box_w/2, tag_mid + 7.6),
    sprintf('    <path d="M %.1f,%.2f H %.1f V %.2f H %.1f M %.1f,%.2f H %.1f" fill="none" stroke="#2d2d2d" stroke-width="1.0"/>\n',
            x_bk - 2.5, y_afb1 - 0.5, x_bk + 1.8, y_afb2 + 0.5, x_bk - 2.5, x_bk + 1.8, afb_mid, box_x),
    sprintf('    <rect x="%.1f" y="%.2f" width="%.1f" height="%.1f" rx="2.2" fill="#363636"/>\n', box_x, afb_mid - box_h/2, box_w, box_h),
    sprintf('    <text x="%.1f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" font-weight="bold" fill="#ffffff" text-anchor="middle">Kačák</text>\n', box_x + box_w/2, afb_mid - 1.8),
    sprintf('    <text x="%.1f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" font-weight="bold" fill="#ffffff" text-anchor="middle">Event</text>\n', box_x + box_w/2, afb_mid + 7.6),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#ffffff" stroke="#333333" stroke-width="0.60"/>\n', lx0, ly0, lw, lh),
    paste(leg_svgs, collapse = "\n"), '\n',
    '  </g>\n'
  )
}

# ==============================================================================
# 3. PROJECT ALL SHARED OFFICIAL GIS LAYERS FOR PANELS C & D
# ==============================================================================
proj_clip <- function(sf_obj, simp_m = 0) {
  x <- st_transform(sf_obj, cd_crs) |> st_make_valid()
  if (simp_m > 0) x <- suppressWarnings(st_simplify(x, dTolerance = simp_m, preserveTopology = TRUE)) |> st_make_valid()
  suppressWarnings(st_intersection(x, cd_frame_poly))
}

coast_cd <- proj_clip(bgs_coast, simp_m = 240)
ors_cd   <- proj_clip(bgs_ors,   simp_m = 200)
str_cd   <- proj_clip(str_elms,  simp_m = 45)
flt_cd   <- proj_clip(dev_flts,  simp_m = 40)
fac_cd   <- proj_clip(fac_doms,  simp_m = 45)
eday_cd  <- proj_clip(eday_lim,  simp_m = 40)
orc_cd   <- proj_clip(orc_ext,   simp_m = 45)
flow_cd  <- proj_clip(flow_vec,  simp_m = 0)

# Strictly verified official fault hierarchies (stable FID-keyed Palaeozoic bounding faults!)
# Panel D includes Stack-Skerry & Shoal F.Z. (which control West Orkney fans & Shoal High per Bird 2014!)
flt_princ   <- flt_cd %>% filter(hierarchy == "principal")
flt_princ_D <- flt_princ
flt_helm_C  <- flt_cd %>% filter(hierarchy == "post_devonian_reactivated")
flt_link    <- flt_cd %>% filter(hierarchy == "inferred_link")
flt_ork_dev <- flt_cd %>% filter(hierarchy == "onshore_devonian")
flt_sec_off <- flt_cd %>% filter(
  (source_group == "BGS_21CXRM" & hierarchy == "seismic_secondary" & len_km >= 14) |
  (source_group %in% c("NSTA_CNS_MF", "NSTA_NNS_ESP") & hierarchy == "seismic_secondary")
)
flt_onsh_bg <- flt_cd %>% filter(hierarchy == "onshore_major")

# Graticule ticks & grid
get_lon_ticks <- function(map_x_fn, y_bot) {
  out <- character(0)
  for (lo in c(-4, -3, -2, -1)) {
    ln <- st_transform(st_sfc(st_linestring(cbind(lo, seq(56.5, 60.5, by = 0.05))), crs = 4326), cd_crs)
    bot_edge <- st_sfc(st_linestring(rbind(c(xlim_cd[1], ylim_cd[1]), c(xlim_cd[2], ylim_cd[1]))), crs = cd_crs)
    ix <- suppressWarnings(st_intersection(ln, bot_edge))
    if (length(ix) == 0 || st_is_empty(ix)) next
    xt <- map_x_fn(st_coordinates(ix)[1, 1])
    out <- c(out,
      sprintf('  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#1d1d1b" stroke-width="0.65"/>\n', xt, y_bot, xt, y_bot + 3.0),
      sprintf('  <text x="%.2f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" fill="#1d1d1b" text-anchor="middle">%d°W</text>\n', xt, y_bot + 9.8, -lo)
    )
  }
  paste(out, collapse = "")
}

get_lat_ticks <- function(x_right, halo_col = "#ffffff") {
  out <- character(0)
  for (la in c(58, 59)) {
    ln <- st_transform(st_sfc(st_linestring(cbind(seq(-6.0, 0.5, by = 0.05), la)), crs = 4326), cd_crs)
    rt_edge <- st_sfc(st_linestring(rbind(c(xlim_cd[2], ylim_cd[1]), c(xlim_cd[2], ylim_cd[2]))), crs = cd_crs)
    ix <- suppressWarnings(st_intersection(ln, rt_edge))
    if (length(ix) == 0 || st_is_empty(ix)) next
    yt <- map_yCD(st_coordinates(ix)[1, 2])
    out <- c(out,
      sprintf('  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#1d1d1b" stroke-width="0.65"/>\n', x_right - 4.2, yt, x_right, yt),
      sprintf('  <text x="%.2f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" fill="#1d1d1b" stroke="%s" stroke-width="2.0" stroke-linejoin="round" paint-order="stroke" text-anchor="end">%d°N</text>\n',
              x_right - 3.0, yt - 2.6, halo_col, la)
    )
  }
  paste(out, collapse = "")
}

build_cd_grat <- function(map_x_fn, col = "#888888", op = 0.22) {
  out <- character(0)
  for (la in c(58, 59)) {
    ln <- suppressWarnings(st_intersection(st_transform(st_sfc(st_linestring(cbind(seq(-6, 1, by = 0.1), la)), crs = 4326), cd_crs), cd_frame_poly))
    out <- c(out, sf_line_to_svg(ln, map_x_fn, map_yCD, stroke = col, stroke_w = 0.30, stroke_op = op))
  }
  for (lo in c(-4, -3, -2, -1)) {
    ln <- suppressWarnings(st_intersection(st_transform(st_sfc(st_linestring(cbind(lo, seq(56.5, 60.5, by = 0.1))), crs = 4326), cd_crs), cd_frame_poly))
    out <- c(out, sf_line_to_svg(ln, map_x_fn, map_yCD, stroke = col, stroke_w = 0.30, stroke_op = op))
  }
  paste(out, collapse = "\n")
}

# ==============================================================================
# 4. PANEL C BUILDER (Clean Main Fig. 1C = 12/13-1 only; SI Panel A = +11/25-2 ST1)
# ==============================================================================
off_high_C    <- str_cd %>% filter(element_type == "high")
off_basin_C   <- str_cd %>% filter(element_type %in% c("basin", "wob_basin"))
off_dbasin_C  <- str_cd %>% filter(element_type == "deep_basin")
strom_C       <- str_cd %>% filter(element_type == "onshore_inlier")

wc_xy   <- ll2C(-2.4203, 58.5123)
w11_xy  <- ll2C(-3.1425, 58.3122)
p_invC  <- ll2C(-4.22,   57.50)
p_orkC  <- ll2C(-2.36,   59.06)
p_edC   <- ll2C(-2.74,   59.22)
p_strC  <- ll2C(-3.30,   58.97)
p_caithC<- ll2C(-3.55,   58.42)
p_ggfC  <- ll2C(-3.56,   57.95)
p_wbfC  <- ll2C(-2.06,   59.22)
p_wfC   <- ll2C(-1.74,   58.61)
p_bnfC  <- ll2C(-1.60,   57.82)
p_hlmC  <- ll2C(-3.82,   58.02)
p_eobC  <- ll2C(-1.32,   58.94)
p_wfhC  <- ll2C(-1.66,   59.23)
p_crC   <- ll2C(-1.65,   58.73)
p_sbhC  <- ll2C(-1.98,   58.31)
p_wbbC  <- ll2C(-2.32,   58.02)
p_hhC   <- ll2C(-0.96,   58.18)
p_wobC  <- ll2C(-3.89,   59.03)
p_shhiC <- ll2C(-3.54,   59.49)
p_ssfzC <- ll2C(-4.42,   58.88)
p_shfzC <- ll2C(-3.49,   59.26)
p_ssfC  <- ll2C(-4.38,   59.46)
p_bbrfC <- ll2C(-3.26,   58.73)
p_esfC  <- ll2C(-2.90,   58.84)
p_wckC  <- ll2C(-1.42,   58.50)

sin_C1 <- sinistral_arrows_svg(ll2C(-3.88, 57.76), ll2C(-3.55, 58.04), sep = 2.6, len = 11.0)
sin_C2 <- sinistral_arrows_svg(ll2C(-2.14, 59.02), ll2C(-1.90, 59.32), sep = 2.6, len = 11.0)

yc_leg <- 616.0
make_panel_C <- function(show_ref_well = FALSE, panel_lab = "C") {
  c_col1_rows <- if (show_ref_well) {
    paste0(
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="4.8" fill="#f4e29e" stroke="#665822" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 13.0),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Upper ORS (Hoy / Dunnet)</text>\n', cx0 + 16.0, yc_leg + 17.2),
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="4.8" fill="#d69e3a" stroke="#6e4e14" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 22.0),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Middle ORS (Flagstones/Eday)</text>\n', cx0 + 16.0, yc_leg + 26.2),
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="4.8" fill="#964325" stroke="#4d2010" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 31.0),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Lower ORS (Sarclet / Struie)</text>\n', cx0 + 16.0, yc_leg + 35.2),
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="4.8" fill="#8f7a62" stroke="#3d3226" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 40.0),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Stromness basement inlier</text>\n', cx0 + 16.0, yc_leg + 44.2),
      sprintf('  <circle cx="%.1f" cy="%.1f" r="2.3" fill="#e31a1c" stroke="#7a0000" stroke-width="0.45"/>\n', cx0 + 9.0, yc_leg + 51.0),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" font-weight="bold" fill="#c81010">Well 12/13-1 (this study)</text>\n', cx0 + 16.0, yc_leg + 52.8),
      sprintf('  <rect x="%.1f" y="%.1f" width="3.8" height="3.8" fill="#144266" stroke="#1d1d1b" stroke-width="0.35"/>\n', cx0 + 7.1, yc_leg + 57.6),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#144266">Reference well 11/25-2 ST1</text>\n', cx0 + 16.0, yc_leg + 61.2)
    )
  } else {
    paste0(
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="#f4e29e" stroke="#665822" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 11.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.7" fill="#1d1d1b">Upper ORS (Hoy / Dunnet)</text>\n', cx0 + 16.0, yc_leg + 15.8),
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="#d69e3a" stroke="#6e4e14" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 19.9),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.7" fill="#1d1d1b">Middle ORS (Flagstones/Eday)</text>\n', cx0 + 16.0, yc_leg + 24.3),
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="#964325" stroke="#4d2010" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 28.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.7" fill="#1d1d1b">Lower ORS (Sarclet / Struie)</text>\n', cx0 + 16.0, yc_leg + 32.8),
      sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="#8f7a62" stroke="#3d3226" stroke-width="0.38"/>\n', cx0 + 4.5, yc_leg + 36.9),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.7" fill="#1d1d1b">Stromness basement inlier</text>\n', cx0 + 16.0, yc_leg + 41.3),
      sprintf('  <circle cx="%.1f" cy="%.1f" r="2.4" fill="#e31a1c" stroke="#7a0000" stroke-width="0.45"/>\n', cx0 + 9.0, yc_leg + 48.0),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.7" font-weight="bold" fill="#c81010">Well 12/13-1 (this study)</text>\n', cx0 + 16.0, yc_leg + 49.9)
    )
  }

  leg_C_footer <- paste0(
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="68.0" fill="#fafafa" stroke="#bbbbbb" stroke-width="0.45"/>\n', cx0, yc_leg, w_cd),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.9" font-weight="bold" fill="#222222">Onshore geology (BGS 1:625k)</text>\n', cx0 + 4.5, yc_leg + 9.0),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.9" font-weight="bold" fill="#222222">Offshore structure (BGS/NSTA)</text>\n', cx0 + 114.0, yc_leg + 9.0),
    c_col1_rows,
    sprintf('  <rect x="%.1f" y="%.1f" width="4.4" height="4.8" fill="#94c1e6" stroke="#4577a3" stroke-width="0.35"/>\n', cx0 + 114.0, yc_leg + 13.0),
    sprintf('  <rect x="%.1f" y="%.1f" width="4.6" height="4.8" fill="#cde2f3" stroke="#7ca0c0" stroke-width="0.35"/>\n', cx0 + 118.4, yc_leg + 13.0),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Deep basin / depocentre</text>\n', cx0 + 125.5, yc_leg + 17.2),
    sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="4.8" fill="#eaf3fa" stroke="#5682a8" stroke-width="0.45" stroke-dasharray="1.8,1.0"/>\n', cx0 + 114.0, yc_leg + 22.0),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Top Orcadia Fm (BGS [153])</text>\n', cx0 + 125.5, yc_leg + 26.2),
    sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="4.8" fill="#e0cda9" stroke="#967e54" stroke-width="0.38"/>\n', cx0 + 114.0, yc_leg + 31.0),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Structural high / ridge</text>\n', cx0 + 125.5, yc_leg + 35.2),
    sprintf('  <path d="M%.1f,%.1f H%.1f M%.1f,%.1f v2.2 M%.1f,%.1f v2.2" fill="none" stroke="#1d1d1b" stroke-width="0.88"/>\n',
            cx0 + 114.0, yc_leg + 41.8, cx0 + 123.0, cx0 + 116.6, yc_leg + 41.8, cx0 + 120.4, yc_leg + 41.8),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Major normal fault (ticks)</text>\n', cx0 + 125.5, yc_leg + 43.6),
    sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#1d1d1b" stroke-width="1.05"/>\n', cx0 + 114.0, yc_leg + 50.8, cx0 + 123.0, yc_leg + 50.8),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">GGF-WBF fault zone</text>\n', cx0 + 125.5, yc_leg + 52.6),
    sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#1d1d1b" stroke-width="0.82" stroke-dasharray="2.4,1.4"/>\n', cx0 + 114.0, yc_leg + 59.5, cx0 + 123.0, yc_leg + 59.5),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Nearshore fault link (inferred)</text>\n', cx0 + 125.5, yc_leg + 61.2)
  )

  ref_well_svg <- if (show_ref_well) {
    paste0(
      sprintf('    <rect x="%.2f" y="%.2f" width="4.4" height="4.4" fill="#144266" stroke="#ffffff" stroke-width="0.80"/>\n', w11_xy[1] - 2.2, w11_xy[2] - 2.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.5" font-weight="bold" fill="#144266" stroke="#ffffff" stroke-width="2.0" paint-order="stroke">11/25-2 ST1</text>\n', w11_xy[1] + 4.4, w11_xy[2] + 1.6)
    )
  } else ""

  paste0(
    sprintf('  <defs><clipPath id="clipCFrame_%s"><rect x="%.2f" y="%.2f" width="%.2f" height="%.2f"/></clipPath></defs>\n', panel_lab, cx0, y_cd, w_cd, h_cd),
    sprintf('  <g id="PanelC_OfficialGIS_Structure_%s" clip-path="url(#clipCFrame_%s)">\n', panel_lab, panel_lab),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#f9fbfd"/>\n', cx0, y_cd, w_cd, h_cd),
    sf_poly_to_svg(orc_cd,       map_xC, map_yCD, fill = "#eaf3fa", stroke = "#5682a8", stroke_w = 0.44, fill_op = 0.72, dash = "2.6,1.5"), '\n',
    sf_poly_to_svg(off_basin_C,  map_xC, map_yCD, fill = "#cde2f3", stroke = "#7ca0c0", stroke_w = 0.30, fill_op = 0.88), '\n',
    sf_poly_to_svg(off_dbasin_C, map_xC, map_yCD, fill = "#94c1e6", stroke = "#4577a3", stroke_w = 0.34, fill_op = 0.88), '\n',
    sf_poly_to_svg(off_high_C,   map_xC, map_yCD, fill = "#e0cda9", stroke = "#967e54", stroke_w = 0.34, fill_op = 0.94), '\n',
    build_cd_grat(map_xC, col = "#8e9aa6", op = 0.28), '\n',
    sf_poly_to_svg(coast_cd, map_xC, map_yCD, fill = "#f2f0ea", stroke = "#4a4640", stroke_w = 0.38), '\n',
    sf_poly_to_svg(ors_cd %>% filter(ors_unit == "Lower Old Red Sandstone"),  map_xC, map_yCD, fill = "#964325", stroke = "#4d2010", stroke_w = 0.24), '\n',
    sf_poly_to_svg(ors_cd %>% filter(ors_unit == "Middle Old Red Sandstone"), map_xC, map_yCD, fill = "#d69e3a", stroke = "#6e4e14", stroke_w = 0.24), '\n',
    sf_poly_to_svg(ors_cd %>% filter(ors_unit == "Upper Old Red Sandstone"),  map_xC, map_yCD, fill = "#f4e29e", stroke = "#8a7630", stroke_w = 0.24), '\n',
    sf_poly_to_svg(strom_C,  map_xC, map_yCD, fill = "#8f7a62", stroke = "#3d3226", stroke_w = 0.35), '\n',
    sf_poly_to_svg(coast_cd, map_xC, map_yCD, fill = "none", stroke = "#2e2b26", stroke_w = 0.40), '\n',
    sf_line_to_svg(flt_onsh_bg, map_xC, map_yCD, stroke = "#8c8c8c", stroke_w = 0.28, stroke_op = 0.50), '\n',
    sf_line_to_svg(flt_sec_off, map_xC, map_yCD, stroke = "#4a4a4a", stroke_w = 0.42, stroke_op = 0.72), '\n',
    sf_line_to_svg(flt_ork_dev, map_xC, map_yCD, stroke = "#1d1d1b", stroke_w = 0.56, stroke_op = 0.90), '\n',
    sf_line_to_svg(flt_helm_C,  map_xC, map_yCD, stroke = "#4a4a4a", stroke_w = 0.72, stroke_op = 0.90), '\n',
    sf_line_to_svg(flt_link,    map_xC, map_yCD, stroke = "#1d1d1b", stroke_w = 0.88, stroke_op = 0.95, dash = "2.6,1.6"), '\n',
    sf_line_to_svg(flt_princ,   map_xC, map_yCD, stroke = "#1d1d1b", stroke_w = 0.94, stroke_op = 0.98), '\n',
    make_fault_ticks_svg(flt_princ,   map_xC, map_yCD, spacing_pt = 12.0, tick_len_pt = 2.5, sw = 0.55),
    make_fault_ticks_svg(flt_helm_C,  map_xC, map_yCD, spacing_pt = 12.0, tick_len_pt = 2.1, stroke = "#4a4a4a", sw = 0.48),
    make_fault_ticks_svg(flt_ork_dev, map_xC, map_yCD, spacing_pt =  9.5, tick_len_pt = 1.9, sw = 0.46),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="2.0" paint-order="stroke" text-anchor="middle">ORKNEY</text>\n', p_orkC[1] - 4.0, p_orkC[2] + 3.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" fill="#1d1d1b" stroke="#ffffff" stroke-width="1.6" paint-order="stroke">Eday</text>\n', p_edC[1] + 4.5, p_edC[2] + 1.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" font-style="italic" fill="#3d3226" stroke="#ffffff" stroke-width="1.5" paint-order="stroke" text-anchor="end">Stromness</text>\n', p_strC[1] - 1.5, p_strC[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.7" font-weight="bold" fill="#4d3206" stroke="#d69e3a" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Caithness</text>\n', p_caithC[1] + 7.5, p_caithC[2] + 2.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" font-style="italic" font-weight="bold" fill="#254c73" stroke="#cde2f3" stroke-width="1.5" paint-order="stroke" text-anchor="middle">West Orkney</text>\n', p_wobC[1], p_wobC[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" font-style="italic" font-weight="bold" fill="#254c73" stroke="#cde2f3" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Basin</text>\n', p_wobC[1], p_wobC[2] + 3.6),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#5e4926" stroke="#e0cda9" stroke-width="1.3" paint-order="stroke" text-anchor="middle" transform="rotate(-60 %.1f %.1f)">North Shoal High</text>\n', p_shhiC[1], p_shhiC[2], p_shhiC[1], p_shhiC[2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-style="italic" fill="#1d1d1b" stroke="#f9fbfd" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(-58 %.1f %.1f)">Stack-Skerry F.Z.</text>\n', p_ssfzC[1] - 3.0, p_ssfzC[2] - 1.5, p_ssfzC[1] - 3.0, p_ssfzC[2] - 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-style="italic" fill="#1d1d1b" stroke="#cde2f3" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(-62 %.1f %.1f)">Shoal F.Z.</text>\n', p_shfzC[1] + 2.5, p_shfzC[2] + 1.0, p_shfzC[1] + 2.5, p_shfzC[2] + 1.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-style="italic" fill="#444444" stroke="#f9fbfd" stroke-width="1.5" paint-order="stroke" text-anchor="middle" transform="rotate(-44 %.1f %.1f)">Sula Sgeir F.</text>\n', p_ssfC[1] - 2.0, p_ssfC[2] - 3.0, p_ssfC[1] - 2.0, p_ssfC[2] - 3.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.5" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="1.5" paint-order="stroke" text-anchor="end">BBRF</text>\n', p_bbrfC[1] - 4.5, p_bbrfC[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.5" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="1.5" paint-order="stroke">ESF</text>\n', p_esfC[1] + 2.0, p_esfC[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.7" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="1.8" paint-order="stroke" transform="rotate(-64 %.1f %.1f)">WBF</text>\n', p_wbfC[1] - 4.0, p_wbfC[2] + 2.0, p_wbfC[1] - 4.0, p_wbfC[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.8" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="1.8" paint-order="stroke" transform="rotate(-50 %.1f %.1f)">GGF</text>\n', p_ggfC[1] + 4.5, p_ggfC[2] + 3.5, p_ggfC[1] + 4.5, p_ggfC[2] + 3.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.9" font-style="italic" fill="#333333" stroke="#ffffff" stroke-width="1.6" paint-order="stroke" transform="rotate(-42 %.1f %.1f)">Helmsdale F.</text>\n', p_hlmC[1] - 5.0, p_hlmC[2] - 3.5, p_hlmC[1] - 5.0, p_hlmC[2] - 3.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.3" font-weight="bold" fill="#1d1d1b" stroke="#eaf3fa" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Wick Fault</text>\n', p_wfC[1], p_wfC[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Banff Fault</text>\n', p_bnfC[1] + 2.0, p_bnfC[2] + 6.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.9" font-style="italic" font-weight="bold" fill="#103b63" stroke="#9ac4e6" stroke-width="1.5" paint-order="stroke" text-anchor="middle">East Orkney</text>\n', p_eobC[1], p_eobC[2] - 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.9" font-style="italic" font-weight="bold" fill="#103b63" stroke="#9ac4e6" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Basin</text>\n', p_eobC[1], p_eobC[2] + 4.2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.5" font-weight="bold" fill="#5e4926" stroke="#e0cda9" stroke-width="1.4" paint-order="stroke" text-anchor="middle" transform="rotate(-52 %.1f %.1f)">West Fladen High</text>\n', p_wfhC[1], p_wfhC[2], p_wfhC[1], p_wfhC[2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.9" font-weight="bold" fill="#5e4926" stroke="#e2d0b0" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Caithness Ridge</text>\n', p_crC[1], p_crC[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.7" font-style="italic" font-weight="bold" fill="#103b63" stroke="#94c1e6" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Wick Sub-basin</text>\n', p_wckC[1] - 3.0, p_wckC[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.7" font-weight="bold" fill="#5e4926" stroke="#eaf3fa" stroke-width="1.6" paint-order="stroke" text-anchor="middle">Smith Bank High</text>\n', p_sbhC[1] + 2.0, p_sbhC[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.7" font-style="italic" font-weight="bold" fill="#103b63" stroke="#94c1e6" stroke-width="1.4" paint-order="stroke" text-anchor="middle">West Bank Basin</text>\n', p_wbbC[1], p_wbbC[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" font-weight="bold" fill="#5e4926" stroke="#e0cda9" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Halibut Horst</text>\n', p_hhC[1] - 2.0, p_hhC[2] + 1.5),
    sprintf('    <circle cx="%.2f" cy="%.2f" r="1.3" fill="#1d1d1b"/><text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b" stroke="#ffffff" stroke-width="1.7" paint-order="stroke">Inverness</text>\n',
            p_invC[1], p_invC[2], p_invC[1] + 3.2, p_invC[2] + 2.0),
    ref_well_svg,
    well_1213_circle_svg(wc_xy[1], wc_xy[2], r_dot = 3.1, marine_ring = FALSE),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.3" font-weight="bold" fill="#e31a1c" stroke="#ffffff" stroke-width="2.2" paint-order="stroke">12/13-1</text>\n', wc_xy[1] + 5.0, wc_xy[2] + 2.4),
    north_arrow_svg(cx0 + w_cd - sb_50km - 22.0, y_cd + 17.5, angle_deg = north_angle_deg(-1.4, 59.6, cd_crs), scale = 0.85, halo = "#f9fbfd"),
    sprintf('    <rect x="%.1f" y="%.1f" width="%.1f" height="14.5" rx="1.2" fill="#ffffff" fill-opacity="0.92" stroke="#aaaaaa" stroke-width="0.35"/>\n', cx0 + w_cd - sb_50km - 13.0, y_cd + 4.5, sb_50km + 8.0),
    sprintf('    <path d="M %.1f,%.1f v 3.0 h %.2f v -3.0" fill="none" stroke="#1d1d1b" stroke-width="0.82"/>\n', cx0 + w_cd - sb_50km - 9.0, y_cd + 13.5, sb_50km),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.2" fill="#1d1d1b" text-anchor="middle">50 km</text>\n', cx0 + w_cd - sb_50km/2 - 9.0, y_cd + 12.0),
    '  </g>\n',
    sprintf('  <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="none" stroke="#1d1d1b" stroke-width="0.75"/>\n', cx0, y_cd, w_cd, h_cd),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="11.5" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="2.8" paint-order="stroke">%s</text>\n', cx0 + 6.0, y_cd + 14.5, panel_lab),
    get_lat_ticks(cx0 + w_cd, halo_col = "#f9fbfd"),
    get_lon_ticks(map_xC, y_cd + h_cd),
    leg_C_footer
  )
}

# ==============================================================================
# 5. PANEL D: WALTHER'S-LAW LITERATURE & OFFICIAL GIS FACIES MODEL + 32 WELLS!
# ==============================================================================
fac_unk      <- fac_cd %>% filter(code == "UNKNOWN")
fac_lac_s    <- fac_cd %>% filter(code == "CYCLIC_LAC_SEISMIC")
fac_shal     <- fac_cd %>% filter(code == "SHALLOW_LAKE")
fac_deep     <- fac_cd %>% filter(code == "DEEP_LAKE")
fac_plain    <- fac_cd %>% filter(code == "SANDSTONE_PLAIN")
fac_plain_s  <- fac_cd %>% filter(code == "SANDSTONE_SEISMIC")
fac_fan      <- fac_cd %>% filter(code == "ALLUVIAL_FAN")
fac_fan_s    <- fac_cd %>% filter(code == "ALLUVIAL_FAN_SEISMIC")
fac_upl_s    <- fac_cd %>% filter(code == "UPLAND_SEISMIC")
fac_upl      <- fac_cd %>% filter(code %in% c("UPLAND", "UPLAND_INLIER"))

flow_fluv <- flow_cd %>% filter(flow_type == "fluvial")
flow_mar  <- flow_cd %>% filter(flow_type == "marine")

wells_cd <- st_transform(wells_sf, cd_crs)
in_d     <- lengths(st_intersects(wells_cd, cd_frame_poly)) > 0
w_in     <- wells_cd[in_d, ]
cat(sprintf("Panel D contains %d audited Middle Devonian wells inside frame.\n", nrow(w_in)))

f_cols <- c(
  anoxic_lacustrine = "#0d3b66",
  mixed_lacustrine  = "#4ea0d9",
  sandstone_fluvial = "#e5a01d",
  eday_only         = "#ffffff",
  uors_barren_td    = "#ffffff",
  marginal_marine   = "#0d7c54",
  basement_high     = "#7a5c38",
  basement_eroded   = "#ffffff",
  wob_pt_td         = "#ffffff"
)

# Draw order: offshore basement -> WOB PT -> non-MidDev diamonds -> offshore Dev circles -> BGS offshore squares -> onshore inv-triangles
bt_ord <- c("offshore_hc" = 0L, "bgs_offshore_bh" = 10L, "onshore_bh" = 20L)
fc_ord <- c("basement_high" = 1L, "basement_eroded" = 1L, "wob_pt_td" = 2L, "uors_barren_td" = 3L, "eday_only" = 4L,
            "sandstone_fluvial" = 5L, "mixed_lacustrine" = 6L, "anoxic_lacustrine" = 7L)
w_in <- w_in[order(unname(bt_ord[w_in$bh_type]) + unname(fc_ord[w_in$fclass])), ]

well_svgs <- character(0)
for (i in seq_len(nrow(w_in))) {
  r <- w_in[i, ]
  if (r$well == "12/13-1") next
  xy_m <- st_coordinates(r)[1, ]
  px <- map_xD(xy_m[1]); py <- map_yCD(xy_m[2])
  fc <- r$fclass
  bt <- if ("bh_type" %in% names(r)) r$bh_type else "offshore_hc"
  col_f <- f_cols[fc]
  is_mar <- as_flag(r$has_marine_evap)

  if (bt == "bgs_offshore_bh") {
    # Square coloured by ACTUAL verified Devonian facies (hollow grey square for ?Late Dev/Mesozoic BH81/20)
    hs <- 1.65
    if (fc %in% c("eday_only", "uors_barren_td")) {
      st_c <- if (fc == "eday_only") "#0d7c54" else "#4a4a4a"
      well_svgs <- c(well_svgs,
        sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#ffffff" stroke="#ffffff" stroke-width="0.60"/>\n', px-hs, py-hs, 2*hs, 2*hs),
        sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#ffffff" stroke="%s" stroke-width="0.82"/>\n', px-hs, py-hs, 2*hs, 2*hs, st_c)
      )
    } else {
      well_svgs <- c(well_svgs,
        sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s" stroke="#ffffff" stroke-width="0.65"/>\n', px-hs, py-hs, 2*hs, 2*hs, col_f),
        sprintf('      <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s" stroke="#1d1d1b" stroke-width="0.45"/>\n', px-hs, py-hs, 2*hs, 2*hs, col_f)
      )
    }
  } else if (bt == "onshore_bh") {
    # Inverted triangle coloured by ACTUAL verified BGS-scan facies (hollow green for Eday/UORS TD; brown for basement)
    pts_inv <- sprintf("%.2f,%.2f %.2f,%.2f %.2f,%.2f", px-2.15, py-1.50, px+2.15, py-1.50, px, py+2.25)
    if (fc %in% c("eday_only", "uors_barren_td")) {
      st_c <- if (fc == "eday_only") "#0d7c54" else "#4a4a4a"
      well_svgs <- c(well_svgs,
        sprintf('      <polygon points="%s" fill="#ffffff" stroke="#ffffff" stroke-width="0.65" stroke-linejoin="round"/>\n', pts_inv),
        sprintf('      <polygon points="%s" fill="#ffffff" stroke="%s" stroke-width="0.82" stroke-linejoin="round"/>\n', pts_inv, st_c)
      )
    } else {
      well_svgs <- c(well_svgs,
        sprintf('      <polygon points="%s" fill="%s" stroke="#ffffff" stroke-width="0.65" stroke-linejoin="round"/>\n', pts_inv, col_f),
        sprintf('      <polygon points="%s" fill="%s" stroke="#1d1d1b" stroke-width="0.42" stroke-linejoin="round"/>\n', pts_inv, col_f)
      )
    }
  } else if (fc %in% c("eday_only", "uors_barren_td")) {
    stroke_d <- if (fc == "eday_only") "#0d7c54" else "#4a4a4a"
    d_out <- 2.00; d_in <- 1.72
    pts_o <- sprintf("%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f", px, py-d_out, px+d_out, py, px, py+d_out, px-d_out, py)
    pts_i <- sprintf("%.2f,%.2f %.2f,%.2f %.2f,%.2f %.2f,%.2f", px, py-d_in,  px+d_in,  py, px, py+d_in,  px-d_in,  py)
    well_svgs <- c(well_svgs,
      sprintf('      <polygon points="%s" fill="#ffffff" stroke="#ffffff" stroke-width="0.50" stroke-linejoin="round"/>\n', pts_o),
      sprintf('      <polygon points="%s" fill="#ffffff" stroke="%s" stroke-width="0.82" stroke-linejoin="round"/>\n', pts_i, stroke_d)
    )
  } else if (fc == "basement_high") {
    pts_t <- sprintf("%.2f,%.2f %.2f,%.2f %.2f,%.2f", px, py-2.20, px-2.05, py+1.55, px+2.05, py+1.55)
    well_svgs <- c(well_svgs,
      sprintf('      <polygon points="%s" fill="%s" stroke="#ffffff" stroke-width="0.58"/>\n', pts_t, col_f),
      sprintf('      <polygon points="%s" fill="%s" stroke="#1d1d1b" stroke-width="0.38"/>\n', pts_t, col_f)
    )
  } else if (fc == "basement_eroded") {
    pts_t <- sprintf("%.2f,%.2f %.2f,%.2f %.2f,%.2f", px, py-2.15, px-1.95, py+1.50, px+1.95, py+1.50)
    well_svgs <- c(well_svgs,
      sprintf('      <polygon points="%s" fill="#ffffff" stroke="#ffffff" stroke-width="0.62" stroke-linejoin="round"/>\n', pts_t),
      sprintf('      <polygon points="%s" fill="#ffffff" stroke="#7a5c38" stroke-width="0.85" stroke-linejoin="round"/>\n', pts_t)
    )
  } else if (fc == "wob_pt_td") {
    well_svgs <- c(well_svgs,
      sprintf('      <circle cx="%.2f" cy="%.2f" r="2.35" fill="#ffffff" stroke="#ffffff" stroke-width="0.55"/>\n', px, py),
      sprintf('      <circle cx="%.2f" cy="%.2f" r="2.00" fill="#ffffff" stroke="#333333" stroke-width="0.82"/>\n', px, py),
      sprintf('      <path d="M%.2f,%.2f L%.2f,%.2f M%.2f,%.2f L%.2f,%.2f" stroke="#333333" stroke-width="0.62"/>\n',
              px-1.15, py-1.15, px+1.15, py+1.15, px+1.15, py-1.15, px-1.15, py+1.15)
    )
  } else {
    if (is_mar) {
      well_svgs <- c(well_svgs,
        sprintf('      <circle cx="%.2f" cy="%.2f" r="2.75" fill="none" stroke="#ffffff" stroke-width="1.15"/>\n', px, py),
        sprintf('      <circle cx="%.2f" cy="%.2f" r="2.75" fill="none" stroke="#0d7c54" stroke-width="0.82"/>\n', px, py)
      )
    }
    well_svgs <- c(well_svgs,
      sprintf('      <circle cx="%.2f" cy="%.2f" r="1.95" fill="%s" stroke="#ffffff" stroke-width="0.48"/>\n', px, py, col_f),
      sprintf('      <circle cx="%.2f" cy="%.2f" r="1.75" fill="%s" stroke="#1d1d1b" stroke-width="0.36"/>\n', px, py, col_f)
    )
  }
}
p_edayD <- ll2D(-2.78, 59.19)
well_svgs <- c(well_svgs,
  sprintf('      <circle cx="%.2f" cy="%.2f" r="2.55" fill="none" stroke="#0d7c54" stroke-width="0.95"/>\n', p_edayD[1], p_edayD[2]),
  sprintf('      <circle cx="%.2f" cy="%.2f" r="1.15" fill="#0d7c54" stroke="#ffffff" stroke-width="0.3"/>\n', p_edayD[1], p_edayD[2])
)
star5_pts <- function(cx, cy, r_out = 2.55, r_in = 1.08) {
  angs <- seq(-pi/2, -pi/2 + 2*pi, length.out = 11)[1:10]
  rs   <- rep(c(r_out, r_in), 5)
  paste(sprintf("%.2f,%.2f", cx + rs * cos(angs), cy + rs * sin(angs)), collapse = " ")
}
outcr_m <- st_transform(outcr_sf, cd_crs)
for (k in seq_len(nrow(outcr_m))) {
  xy_o <- st_coordinates(outcr_m[k, ])[1, ]
  ox <- map_xD(xy_o[1]); oy <- map_yCD(xy_o[2])
  oc_col <- f_cols[outcr_m$fclass[k]]
  s_pts  <- star5_pts(ox, oy, r_out = 2.55, r_in = 1.10)
  well_svgs <- c(well_svgs,
    sprintf('      <polygon points="%s" fill="%s" stroke="#ffffff" stroke-width="0.65" stroke-linejoin="round"/>\n', s_pts, oc_col),
    sprintf('      <polygon points="%s" fill="%s" stroke="#1d1d1b" stroke-width="0.38" stroke-linejoin="round"/>\n', s_pts, oc_col)
  )
}

wd_xy   <- ll2D(-2.4203, 58.5123)
p_1214  <- ll2D(-2.2200, 58.5506)
p_1216  <- ll2D(-2.9110, 58.4300)
p_1218  <- ll2D(-2.5169, 58.4697)
p_1223  <- ll2D(-2.4475, 58.2910)
p_1125D <- ll2D(-3.1425, 58.3122)
p_1319  <- ll2D(-1.3918, 58.4121)
p_13192 <- ll2D(-1.3133, 58.3703)
p_13223 <- ll2D(-1.7120, 58.2930)
p_13232 <- ll2D(-1.5850, 58.3100)
p_716   <- ll2D(-0.8809, 59.4006)
p_1402  <- ll2D(-0.6443, 58.8624)
p_1404  <- ll2D(-0.3958, 58.9977)
p_1406  <- ll2D(-0.9342, 58.7961)
p_1408  <- ll2D(-0.4674, 58.7369)
p_14133 <- ll2D(-0.4630, 58.6170)
p_14186 <- ll2D(-0.4560, 58.4180)
p_1419  <- ll2D(-0.3827, 58.3945)
p_1803  <- ll2D(-2.5649, 57.9591)
p_1324  <- ll2D(-1.3663, 58.2373)
p_2004  <- ll2D(-0.3470, 57.8840)
p_2012D <- ll2D(-0.7880, 57.5598)
# New v46 WOB, BGS offshore BH, and Onshore BH callouts
p_20219 <- ll2D(-4.3570, 59.3330)
p_20218 <- ll2D(-4.4410, 59.3790)
p_bh8213<- ll2D(-2.8690, 59.7150)
p_bh8206<- ll2D(-2.6850, 59.6350)
p_bh7706<- ll2D(-3.1600, 59.2490)
p_bh8120<- ll2D(-1.9050, 58.8590)
p_bh7122<- ll2D(-2.4490, 57.6990)
p_bh7217<- ll2D(-2.0330, 57.7370)
p_yesn  <- ll2D(-3.3530, 59.0240)
p_ware  <- ll2D(-3.3320, 58.9600)
p_caul  <- ll2D(-2.9190, 58.8160)
p_doun  <- ll2D(-3.7460, 58.5780)
p_acha  <- ll2D(-3.4520, 58.4720)
p_lybs  <- ll2D(-3.3040, 58.2920)
p_tain  <- ll2D(-3.9870, 57.7970)
p_cars  <- ll2D(-3.9490, 57.5810)
p_altn  <- ll2D(-3.7190, 58.3650)
p_clar  <- ll2D(-3.4660, 57.6960)
p_1410  <- ll2D(-0.2578, 58.3611)
p_1130a <- ll2D(-3.0533, 58.1247)
p_1228  <- ll2D(-2.4820, 58.0270)

p_chD   <- ll2D(-1.76, 58.72)
p_wfhD  <- ll2D(-1.66, 59.23)
p_hhD   <- ll2D(-0.96, 58.12)
p_ghD   <- ll2D(-2.85, 57.52)
p_scarD <- ll2D(-3.92, 58.26)
p_ggfD  <- ll2D(-4.15, 57.62)
p_eobD  <- ll2D(-1.44, 58.96)
p_q7D   <- ll2D(-0.72, 59.56)
p_marD  <- ll2D(-1.05, 58.42)
p_nwoD  <- ll2D(-4.26, 59.62)
p_shoalD<- ll2D(-3.51, 59.48)
p_wobD  <- ll2D(-3.98, 59.10)
p_shlD  <- ll2D(-2.74, 58.18)
p_depD  <- ll2D(-1.18, 58.53)
p_fanD  <- ll2D(-3.79, 58.10)
p_srD   <- ll2D(-3.12, 57.82)

yd_leg <- 616.0
lx_d1  <- dx0 + 4.5;  lx_d2 <- dx0 + 114.5

make_panel_D <- function(show_all_wells = FALSE, show_eday_line = FALSE, panel_lab = "D") {
  leg_d_col2 <- if (show_all_wells) {
    paste0(
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.0" font-weight="bold" fill="#222222">Control (%d wells, 16 outcrops; fill = facies)</text>\n', lx_d2, yd_leg + 7.8, nrow(w_in)),
      # Row 1: Well 12/13-1
      sprintf('  <circle cx="%.1f" cy="%.1f" r="2.8" fill="none" stroke="#0d7c54" stroke-width="0.80"/><circle cx="%.1f" cy="%.1f" r="1.80" fill="#e31a1c" stroke="#7a0000" stroke-width="0.42"/>\n', lx_d2 + 3.8, yd_leg + 13.4, lx_d2 + 3.8, yd_leg + 13.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.0" font-weight="bold" fill="#c81010">Well 12/13-1 (this study)</text>\n', lx_d2 + 9.2, yd_leg + 15.1),
      # Row 2: Distal axial + Playa / shelf (fill colours apply to ALL shapes!)
      sprintf('  <circle cx="%.1f" cy="%.1f" r="1.75" fill="#0d3b66" stroke="#1d1d1b" stroke-width="0.36"/>\n', lx_d2 + 3.8, yd_leg + 20.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#1d1d1b">Distal axial</text>\n', lx_d2 + 8.4, yd_leg + 22.1),
      sprintf('  <circle cx="%.1f" cy="%.1f" r="1.75" fill="#4ea0d9" stroke="#1d1d1b" stroke-width="0.36"/>\n', lx_d2 + 53.0, yd_leg + 20.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#1d1d1b">Playa / shelf</text>\n', lx_d2 + 57.6, yd_leg + 22.1),
      # Row 3: Alluvial sst + Basement
      sprintf('  <circle cx="%.1f" cy="%.1f" r="1.75" fill="#e5a01d" stroke="#1d1d1b" stroke-width="0.36"/>\n', lx_d2 + 3.8, yd_leg + 27.6),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#1d1d1b">Alluvial sst./cgl.</text>\n', lx_d2 + 8.4, yd_leg + 29.3),
      sprintf('  <polygon points="%.1f,%.1f %.1f,%.1f %.1f,%.1f" fill="#7a5c38" stroke="#1d1d1b" stroke-width="0.38"/>\n',
              lx_d2 + 53.0, yd_leg + 25.4, lx_d2 + 50.9, yd_leg + 29.3, lx_d2 + 55.1, yd_leg + 29.3),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#1d1d1b">Basement</text>\n', lx_d2 + 57.6, yd_leg + 29.3),
      # Row 4: Eday/UORS TD + Barren/Early Dev TD
      sprintf('  <polygon points="%.1f,%.1f %.1f,%.1f %.1f,%.1f %.1f,%.1f" fill="#ffffff" stroke="#0d7c54" stroke-width="0.82"/>\n',
              lx_d2 + 3.8, yd_leg + 32.9, lx_d2 + 5.7, yd_leg + 34.8, lx_d2 + 3.8, yd_leg + 36.7, lx_d2 + 1.9, yd_leg + 34.8),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#1d1d1b">Eday/UORS TD</text>\n', lx_d2 + 8.4, yd_leg + 36.5),
      sprintf('  <polygon points="%.1f,%.1f %.1f,%.1f %.1f,%.1f %.1f,%.1f" fill="#ffffff" stroke="#4a4a4a" stroke-width="0.82"/>\n',
              lx_d2 + 53.0, yd_leg + 32.9, lx_d2 + 54.9, yd_leg + 34.8, lx_d2 + 53.0, yd_leg + 36.7, lx_d2 + 51.1, yd_leg + 34.8),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#1d1d1b">Barren/L.Dev TD</text>\n', lx_d2 + 57.6, yd_leg + 36.5),
      # Row 5: WOB Permo-Triassic TD exploration wells
      sprintf('  <circle cx="%.1f" cy="%.1f" r="1.90" fill="#ffffff" stroke="#333333" stroke-width="0.80"/><path d="M%.2f,%.2f L%.2f,%.2f M%.2f,%.2f L%.2f,%.2f" stroke="#333333" stroke-width="0.58"/>\n',
              lx_d2 + 3.8, yd_leg + 42.1, lx_d2 + 2.7, yd_leg + 41.0, lx_d2 + 4.9, yd_leg + 43.2, lx_d2 + 4.9, yd_leg + 41.0, lx_d2 + 2.7, yd_leg + 43.2),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#1d1d1b">WOB Permo-Trias. TD (202/18, 19)</text>\n', lx_d2 + 8.4, yd_leg + 43.8),
      # Row 6: Shape key (orthogonal control types — all coloured by facies!)
      sprintf('  <circle cx="%.1f" cy="%.1f" r="1.55" fill="#d9d9d9" stroke="#1d1d1b" stroke-width="0.40"/>\n', lx_d2 + 3.4, yd_leg + 49.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" fill="#222222">HC</text>\n', lx_d2 + 6.6, yd_leg + 51.0),
      sprintf('  <rect x="%.1f" y="%.1f" width="2.9" height="2.9" fill="#d9d9d9" stroke="#1d1d1b" stroke-width="0.40"/>\n', lx_d2 + 18.8, yd_leg + 47.9),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" fill="#222222">BGS off.</text>\n', lx_d2 + 23.2, yd_leg + 51.0),
      sprintf('  <polygon points="%.1f,%.1f %.1f,%.1f %.1f,%.1f" fill="#d9d9d9" stroke="#1d1d1b" stroke-width="0.38"/>\n',
              lx_d2 + 46.8, yd_leg + 47.8, lx_d2 + 50.4, yd_leg + 47.8, lx_d2 + 48.6, yd_leg + 51.1),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" fill="#222222">Onsh. BH</text>\n', lx_d2 + 51.8, yd_leg + 51.0),
      sprintf('  <polygon points="%s" fill="#d9d9d9" stroke="#1d1d1b" stroke-width="0.38" stroke-linejoin="round"/>\n', star5_pts(lx_d2 + 80.5, yd_leg + 49.4, 2.35, 1.00)),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" fill="#222222">Outcrop (16)</text>\n', lx_d2 + 84.1, yd_leg + 51.0),
      # Row 7: Hollow shape note
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.25" font-style="italic" fill="#555555">Open shape = Mid-Dev unreached / pre-Permian eroded</text>\n', lx_d2 + 1.2, yd_leg + 57.6),
      # Row 8: Eday [258] + +Eday ring
      sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#0d7c54" stroke-width="1.05" stroke-dasharray="2.2,1.3"/>\n', lx_d2, yd_leg + 63.6, lx_d2 + 7.5, yd_leg + 63.6),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#0c5e4b">Eday [258] limit</text>\n', lx_d2 + 9.0, yd_leg + 65.2),
      sprintf('  <circle cx="%.1f" cy="%.1f" r="2.0" fill="none" stroke="#0d7c54" stroke-width="0.85"/>\n', lx_d2 + 53.0, yd_leg + 63.6),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" fill="#0c5e4b">+Eday Marl proved</text>\n', lx_d2 + 57.6, yd_leg + 65.2)
    )
  } else {
    paste0(
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.8" font-weight="bold" fill="#222222">Key features &amp; transport</text>\n', lx_d2, yd_leg + 7.6),
      sprintf('  <circle cx="%.1f" cy="%.1f" r="2.4" fill="#e31a1c" stroke="#7a0000" stroke-width="0.45"/>\n', lx_d2 + 4.5, yd_leg + 13.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" font-weight="bold" fill="#c81010">Well 12/13-1 (this study)</text>\n', lx_d2 + 11.2, yd_leg + 15.2),
      sprintf('  <path d="M%.1f,%.1f H%.1f M%.1f,%.1f v2.2 M%.1f,%.1f v2.2" fill="none" stroke="#1d1d1b" stroke-width="0.85"/>\n',
              lx_d2, yd_leg + 22.0, lx_d2 + 9.0, lx_d2 + 2.6, yd_leg + 22.0, lx_d2 + 6.4, yd_leg + 22.0),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Devonian normal fault (ticks)</text>\n', lx_d2 + 11.2, yd_leg + 23.8),
      sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#1d1d1b" stroke-width="0.90"/>\n', lx_d2, yd_leg + 30.8, lx_d2 + 4.5, yd_leg + 30.8),
      sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#1d1d1b" stroke-width="0.80" stroke-dasharray="1.8,1.0"/>\n', lx_d2 + 5.0, yd_leg + 30.8, lx_d2 + 9.5, yd_leg + 30.8),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">GGF-WBF (dashed: link)</text>\n', lx_d2 + 11.2, yd_leg + 32.5),
      sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#54442d" stroke-width="0.80" marker-end="url(#flowArrow)"/>\n', lx_d2, yd_leg + 39.4, lx_d2 + 8.6, yd_leg + 39.4),
      sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" fill="#1d1d1b">Drainage</text>\n', lx_d2 + 11.2, yd_leg + 41.2)
    )
  }

  leg_D_footer <- paste0(
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="68.0" fill="#fafafa" stroke="#bbbbbb" stroke-width="0.45"/>\n', dx0, yd_leg, w_cd),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.6" font-weight="bold" fill="#222222">Eifelian-Givetian facies (GIS &amp; lit.)</text>\n', lx_d1, yd_leg + 7.8),
    sprintf('  <rect x="%.1f" y="%.1f" width="4.4" height="5.0" fill="#cbb692" stroke="#6e5a3b" stroke-width="0.35"/>\n', lx_d1, yd_leg + 11.4),
    sprintf('  <rect x="%.1f" y="%.1f" width="4.6" height="5.0" fill="url(#patUplandSeis)" stroke="#8a7450" stroke-width="0.35"/>\n', lx_d1 + 4.4, yd_leg + 11.4),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" fill="#1d1d1b">Upland / ridge (hatch: seismic)</text>\n', lx_d1 + 11.0, yd_leg + 15.6),
    sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="url(#patFanDots)" stroke="#9a7e4a" stroke-width="0.38"/>\n', lx_d1, yd_leg + 20.4),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" fill="#1d1d1b">Proximal alluvial fan (outcrop / well)</text>\n', lx_d1 + 11.0, yd_leg + 24.6),
    sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="#f7efd4" stroke="#a59260" stroke-width="0.38"/>\n', lx_d1, yd_leg + 29.4),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" fill="#1d1d1b">Alluvial plain / marginal sst.</text>\n', lx_d1 + 11.0, yd_leg + 33.6),
    sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="url(#patShallowLake)" stroke="#5b93ba" stroke-width="0.35"/>\n', lx_d1, yd_leg + 38.4),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" fill="#1d1d1b">Cyclic / ephemeral playa-lake</text>\n', lx_d1 + 11.0, yd_leg + 42.6),
    sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="url(#patLakeSeis)" stroke="#5b93ba" stroke-width="0.35"/>\n', lx_d1, yd_leg + 47.4),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" fill="#1d1d1b">Cyclic lacustrine (seismic / sparse)</text>\n', lx_d1 + 11.0, yd_leg + 51.6),
    sprintf('  <rect x="%.1f" y="%.1f" width="9.0" height="5.0" fill="url(#patDeepLake)" stroke="#123d63" stroke-width="0.38"/>\n', lx_d1, yd_leg + 56.4),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" fill="#1d1d1b">Distal cyclic anoxic lake</text>\n', lx_d1 + 11.0, yd_leg + 60.6),
    leg_d_col2
  )

  eday_line_svg <- if (show_eday_line) paste0(sf_line_to_svg(eday_cd, map_xD, map_yCD, stroke = "#0d7c54", stroke_w = 1.10, stroke_op = 0.96, dash = "2.8,1.6"), '\n') else ""
  all_wells_svg <- if (show_all_wells) paste(well_svgs, collapse = "") else ""
  eday_lbl_svg  <- if (show_all_wells) sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" font-weight="bold" fill="#0c5e4b" stroke="#d8edf9" stroke-width="1.5" paint-order="stroke">Eday</text>\n', p_edayD[1] + 3.8, p_edayD[2] - 0.8) else ""
  extra_callouts_svg <- if (show_all_wells) {
    paste0(
      # Key Moray Firth & ESP offshore hydrocarbon wells
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" font-weight="bold" fill="#13456e" stroke="#cce4f4" stroke-width="1.5" paint-order="stroke">7/16-1</text>\n', p_716[1] + 3.2, p_716[2] + 1.5),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#3a3a3a" stroke="#cce4f4" stroke-width="1.4" paint-order="stroke" text-anchor="end">14/4-1</text>\n', p_1404[1] - 3.0, p_1404[2] + 4.5),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#3a3a3a" stroke="#cce4f4" stroke-width="1.4" paint-order="stroke">14/2-1</text>\n', p_1402[1] + 3.0, p_1402[2] + 1.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#0c5e4b" stroke="#cce4f4" stroke-width="1.4" paint-order="stroke" text-anchor="end">14/6-1</text>\n', p_1406[1] - 3.0, p_1406[2] + 1.3),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#3a3a3a" stroke="#cce4f4" stroke-width="1.4" paint-order="stroke" text-anchor="end">14/8-1</text>\n', p_1408[1] - 3.2, p_1408[2] + 2.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.0" font-weight="bold" fill="#3a3a3a" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">14/13-3</text>\n', p_14133[1] - 3.0, p_14133[2] + 1.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.0" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">14/18a-6</text>\n', p_14186[1] - 3.2, p_14186[2] - 3.5),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">14/19-11</text>\n', p_1419[1] - 3.4, p_1419[2] + 3.0),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#0c5e4b" stroke="#ffffff" stroke-width="1.5" paint-order="stroke" text-anchor="end">14/19-10</text>\n', p_1410[1] - 4.2, p_1410[2] + 4.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.0" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">11/30a-10</text>\n', p_1130a[1] - 2.8, p_1130a[2] - 1.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.0" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke">12/28-2</text>\n', p_1228[1] + 2.8, p_1228[2] + 1.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#0d3b66" stroke="#7cb6e0" stroke-width="1.4" paint-order="stroke" text-anchor="middle">12/14-1</text>\n', p_1214[1] + 1.0, p_1214[2] + 6.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.0" font-weight="bold" fill="#3a3a3a" stroke="#7cb6e0" stroke-width="1.4" paint-order="stroke" text-anchor="end">12/16-1</text>\n', p_1216[1] - 2.8, p_1216[2] - 2.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">12/18-1</text>\n', p_1218[1] - 3.2, p_1218[2] + 3.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.5" paint-order="stroke">12/23-1</text>\n', p_1223[1] + 3.0, p_1223[2] + 1.5),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#0d3b66" stroke="#7cb6e0" stroke-width="1.5" paint-order="stroke">11/25-2</text>\n', p_1125D[1] + 3.0, p_1125D[2] + 2.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-weight="bold" fill="#0d3b66" stroke="#7cb6e0" stroke-width="1.4" paint-order="stroke">13/19-1</text>\n', p_1319[1] + 3.4, p_1319[2] - 1.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.0" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke">13/19-2</text>\n', p_13192[1] + 3.4, p_13192[2] + 3.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">13/22a-3</text>\n', p_13223[1] - 4.2, p_13223[2] + 5.6),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#13456e" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="middle">13/23-2</text>\n', p_13232[1] + 0.5, p_13232[2] - 4.0),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#7c5200" stroke="#f7efd4" stroke-width="1.5" paint-order="stroke" text-anchor="end">18/3-1</text>\n', p_1803[1] - 3.6, p_1803[2] + 3.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#7c5200" stroke="#f5e9c9" stroke-width="1.4" paint-order="stroke" text-anchor="end">13/24-1</text>\n', p_1324[1] - 3.2, p_1324[2] + 1.5),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.0" font-weight="bold" fill="#0c5e4b" stroke="#f7efd4" stroke-width="1.4" paint-order="stroke" text-anchor="end">20/4-1</text>\n', p_2004[1] - 1.5, p_2004[2] - 3.6),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-weight="bold" fill="#0c5e4b" stroke="#f5e9c9" stroke-width="1.4" paint-order="stroke" text-anchor="end">20/12-3</text>\n', p_2012D[1] - 3.8, p_2012D[2] + 1.5),
      # Group 2: West Orkney Basin deep Permo-Triassic TD exploration wells
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#333333" stroke="#cbb692" stroke-width="1.4" paint-order="stroke">202/18-1</text>\n', p_20218[1] + 2.8, p_20218[2] - 1.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#333333" stroke="#cbb692" stroke-width="1.4" paint-order="stroke">202/19-1</text>\n', p_20219[1] + 3.0, p_20219[2] + 3.2),
      # Group 3: BGS offshore shallow Devonian boreholes (coloured by ACTUAL facies!)
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">BH82/13</text>\n', p_bh8213[1] - 2.6, p_bh8213[2] + 1.3),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke">BH82/06</text>\n', p_bh8206[1] + 2.6, p_bh8206[2] + 1.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#7c5200" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">BH77/06</text>\n', p_bh7706[1] - 2.8, p_bh7706[2] + 1.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-weight="bold" fill="#4a4a4a" stroke="#cce4f4" stroke-width="1.4" paint-order="stroke" text-anchor="middle">BH81/20</text>\n', p_bh8120[1] + 0.5, p_bh8120[2] + 5.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-weight="bold" fill="#7c5200" stroke="#f2e4be" stroke-width="1.4" paint-order="stroke" text-anchor="end">BH71/22</text>\n', p_bh7122[1] - 2.6, p_bh7122[2] + 1.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-weight="bold" fill="#7c5200" stroke="#f2e4be" stroke-width="1.4" paint-order="stroke">BH72/17</text>\n', p_bh7217[1] + 2.6, p_bh7217[2] + 1.2),
      # Group 4: Verified onshore Devonian & basement boreholes (coloured by ACTUAL BGS-scan facies!)
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">Yesnaby 2</text>\n', p_yesn[1] - 2.8, p_yesn[2] - 0.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">Warebeth 1</text>\n', p_ware[1] - 2.8, p_ware[2] + 3.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-weight="bold" fill="#0c5e4b" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke">Cauldhome 1</text>\n', p_caul[1] + 2.6, p_caul[2] + 1.5),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">Dounreay</text>\n', p_doun[1] - 2.8, p_doun[2] - 1.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">Achanarras 9</text>\n', p_acha[1] - 2.8, p_acha[2] + 1.2),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.7" font-weight="bold" fill="#5e4422" stroke="#cbb692" stroke-width="1.4" paint-order="stroke" text-anchor="end">Altnabreac C</text>\n', p_altn[1] - 2.6, p_altn[2] + 0.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">Lybster-1</text>\n', p_lybs[1] - 2.8, p_lybs[2] + 1.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-weight="bold" fill="#124a73" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="end">Tain-1</text>\n', p_tain[1] - 2.8, p_tain[2] + 1.4),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.7" font-weight="bold" fill="#7c5200" stroke="#f7efd4" stroke-width="1.4" paint-order="stroke">Carse of Delnies</text>\n', p_cars[1] + 2.6, p_cars[2] + 1.8),
      sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-weight="bold" fill="#0c5e4b" stroke="#f7efd4" stroke-width="1.4" paint-order="stroke" text-anchor="end">Clarkly Hill 1</text>\n', p_clar[1] - 2.8, p_clar[2] + 1.4)
    )
  } else ""
  hh_dx <- if (show_all_wells) -10.0 else -5.5
  hh_dy <- if (show_all_wells)   7.2 else  2.8
  hh_fs <- if (show_all_wells)   4.2 else  4.6

  paste0(
    sprintf('  <defs><clipPath id="clipDFrame_%s"><rect x="%.2f" y="%.2f" width="%.2f" height="%.2f"/></clipPath></defs>\n', panel_lab, dx0, y_cd, w_cd, h_cd),
    sprintf('  <g id="PanelD_OfficialGIS_Facies_%s" clip-path="url(#clipDFrame_%s)">\n', panel_lab, panel_lab),
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#d8edf9"/>\n', dx0, y_cd, w_cd, h_cd),
    sf_poly_to_svg(fac_lac_s,   map_xD, map_yCD, fill = "url(#patLakeSeis)",    stroke = "#5b93ba", stroke_w = 0.40), '\n',
    sf_poly_to_svg(fac_shal,    map_xD, map_yCD, fill = "url(#patShallowLake)", stroke = "#5e94ba", stroke_w = 0.36), '\n',
    sf_poly_to_svg(fac_deep,    map_xD, map_yCD, fill = "url(#patDeepLake)",    stroke = "#184b73", stroke_w = 0.44), '\n',
    sf_poly_to_svg(fac_plain,   map_xD, map_yCD, fill = "#f7efd4",              stroke = "#a59260", stroke_w = 0.36), '\n',
    sf_poly_to_svg(fac_fan,     map_xD, map_yCD, fill = "url(#patFanDots)",     stroke = "#a38750", stroke_w = 0.38), '\n',
    sf_poly_to_svg(fac_upl_s,   map_xD, map_yCD, fill = "url(#patUplandSeis)",  stroke = "#8a7450", stroke_w = 0.42, dash = "2.4,1.5"), '\n',
    sf_poly_to_svg(fac_upl,     map_xD, map_yCD, fill = "#cbb692",              stroke = "#6e5a3b", stroke_w = 0.44), '\n',
    sf_poly_to_svg(coast_cd,  map_xD, map_yCD, fill = "none", stroke = "#3a352c", stroke_w = 0.38), '\n',
    sf_line_to_svg(flt_sec_off, map_xD, map_yCD, stroke = "#4a4a4a", stroke_w = 0.36, stroke_op = 0.65), '\n',
    sf_line_to_svg(flt_ork_dev, map_xD, map_yCD, stroke = "#2b2b2b", stroke_w = 0.46, stroke_op = 0.82), '\n',
    sf_line_to_svg(flt_link,    map_xD, map_yCD, stroke = "#1d1d1b", stroke_w = 0.76, stroke_op = 0.90, dash = "2.5,1.5"), '\n',
    sf_line_to_svg(flt_princ_D, map_xD, map_yCD, stroke = "#1d1d1b", stroke_w = 0.76, stroke_op = 0.92), '\n',
    make_fault_ticks_svg(flt_princ_D, map_xD, map_yCD, spacing_pt = 12.5, tick_len_pt = 2.3, sw = 0.50),
    eday_line_svg,
    sf_line_to_svg(flow_fluv, map_xD, map_yCD, stroke = "#54442d", stroke_w = 0.68, stroke_op = 0.90, marker_end = "flowArrow"), '\n',
    all_wells_svg,
    well_1213_circle_svg(wd_xy[1], wd_xy[2], r_dot = 3.1, marine_ring = show_all_wells),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Western Upland</text>\n', p_nwoD[1] + 2.0, p_nwoD[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.9" font-style="italic" fill="#59462b" stroke="#cbb692" stroke-width="1.4" paint-order="stroke" text-anchor="middle">(non-ORS basement)</text>\n', p_nwoD[1] + 2.0, p_nwoD[2] + 3.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="3.8" font-style="italic" font-weight="bold" fill="#524024" stroke="#dfd2b8" stroke-width="1.3" paint-order="stroke" text-anchor="middle" transform="rotate(-60 %.1f %.1f)">North Shoal High?</text>\n', p_shoalD[1], p_shoalD[2], p_shoalD[1], p_shoalD[2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="1.5" paint-order="stroke" text-anchor="middle">W. Orkney</text>\n', p_wobD[1], p_wobD[2] - 1.8),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Basin (seis.)</text>\n', p_wobD[1], p_wobD[2] + 3.2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-style="italic" fill="#21537a" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Cyclic /</text>\n', p_shlD[1] - 4.0, p_shlD[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.1" font-style="italic" fill="#21537a" stroke="#d8edf9" stroke-width="1.4" paint-order="stroke" text-anchor="middle">playa-lake</text>\n', p_shlD[1] - 4.0, p_shlD[2] + 3.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.3" font-style="italic" font-weight="bold" fill="#0b2f52" stroke="#7cb6e0" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Distal cyclic</text>\n', p_depD[1] + 0.5, p_depD[2] - 0.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.3" font-style="italic" font-weight="bold" fill="#0b2f52" stroke="#7cb6e0" stroke-width="1.4" paint-order="stroke" text-anchor="middle">anoxic lake</text>\n', p_depD[1] + 0.5, p_depD[2] + 4.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" font-style="italic" fill="#6b562a" stroke="#f2e4be" stroke-width="1.4" paint-order="stroke" text-anchor="middle" transform="rotate(-38 %.1f %.1f)">Alluvial fan</text>\n', p_fanD[1] + 1.5, p_fanD[2] + 1.0, p_fanD[1] + 1.5, p_fanD[2] + 1.0),
    eday_lbl_svg,
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.2" font-style="italic" fill="#184b73" stroke="#cce4f4" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Cyclic lac. (seis.)</text>\n', p_q7D[1], p_q7D[2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.4" font-weight="bold" fill="#524024" stroke="#dfd2b8" stroke-width="1.4" paint-order="stroke" text-anchor="middle" transform="rotate(-52 %.1f %.1f)">West Fladen High?</text>\n', p_wfhD[1], p_wfhD[2], p_wfhD[1], p_wfhD[2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.7" font-weight="bold" fill="#524024" stroke="#dfd2b8" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Caithness Ridge?</text>\n', p_chD[1] + 3.0, p_chD[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.7" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="1.6" paint-order="stroke" text-anchor="middle">East Orkney</text>\n', p_eobD[1], p_eobD[2] - 1.2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.7" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="1.6" paint-order="stroke" text-anchor="middle">Basin (seismic)</text>\n', p_eobD[1], p_eobD[2] + 4.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="%.1f" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Ross-Halibut</text>\n', p_hhD[1] + hh_dx, p_hhD[2] + hh_dy, hh_fs),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="%.1f" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="1.4" paint-order="stroke" text-anchor="middle">High</text>\n', p_hhD[1] + hh_dx, p_hhD[2] + hh_dy + 4.8, hh_fs),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.2" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="1.5" paint-order="stroke" text-anchor="middle">Grampian Highlands</text>\n', p_ghD[1], p_ghD[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" font-style="italic" fill="#463722" stroke="#cbb692" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Scaraben</text>\n', p_scarD[1] - 1.5, p_scarD[2] - 1.2),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.8" font-style="italic" fill="#463722" stroke="#cbb692" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Ridge</text>\n', p_scarD[1] - 1.5, p_scarD[2] + 4.3),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="4.7" font-style="italic" fill="#6b562a" stroke="#f5e9c9" stroke-width="1.4" paint-order="stroke" text-anchor="middle">Alluvial plain</text>\n', p_srD[1] + 5.0, p_srD[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="5.5" font-weight="bold" fill="#1d1d1b" stroke="#f5e9c9" stroke-width="1.6" paint-order="stroke" transform="rotate(-48 %.1f %.1f)">GGF</text>\n',
            p_ggfD[1] + 4.0, p_ggfD[2] + 2.0, p_ggfD[1] + 4.0, p_ggfD[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.2" font-weight="bold" fill="#e31a1c" stroke="#ffffff" stroke-width="2.1" paint-order="stroke" text-anchor="end">12/13-1</text>\n', wd_xy[1] - 5.5, wd_xy[2] - 3.5),
    extra_callouts_svg,
    north_arrow_svg(dx0 + w_cd - 12.0, y_cd + 20.5, angle_deg = north_angle_deg(-0.5, 59.6, cd_crs), scale = 0.85, halo = "#cce4f4"),
    '  </g>\n',
    sprintf('  <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="none" stroke="#1d1d1b" stroke-width="0.75"/>\n', dx0, y_cd, w_cd, h_cd),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="11.5" font-weight="bold" fill="#1d1d1b" stroke="#cbb692" stroke-width="2.2" paint-order="stroke">%s</text>\n', dx0 + 6.0, y_cd + 14.5, panel_lab),
    get_lat_ticks(dx0 + w_cd, halo_col = "#d8edf9"),
    get_lon_ticks(map_xD, y_cd + h_cd),
    leg_D_footer
  )
}

# Shared SVG pattern/marker defs for standalone 2-panel SI companion
si_shared_defs <- paste0(
  '  <defs>\n',
  '    <pattern id="patShallowLake" width="8.6" height="4.2" patternUnits="userSpaceOnUse">\n',
  '      <rect width="8.6" height="4.2" fill="#d8edf9"/>\n',
  '      <line x1="1.0" y1="2.1" x2="4.6" y2="2.1" stroke="#4c84ad" stroke-width="0.36" stroke-opacity="0.52"/>\n',
  '    </pattern>\n',
  '    <pattern id="patDeepLake" width="5.8" height="2.6" patternUnits="userSpaceOnUse">\n',
  '      <rect width="5.8" height="2.6" fill="#7cb6e0"/>\n',
  '      <line x1="0.4" y1="1.3" x2="4.3" y2="1.3" stroke="#123d63" stroke-width="0.46" stroke-opacity="0.72"/>\n',
  '    </pattern>\n',
  '    <pattern id="patLakeSeis" width="6.0" height="6.0" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">\n',
  '      <rect width="6.0" height="6.0" fill="#cce4f4"/>\n',
  '      <line x1="0" y1="3.0" x2="6.0" y2="3.0" stroke="#5b93ba" stroke-width="0.48" stroke-opacity="0.62"/>\n',
  '    </pattern>\n',
  '    <pattern id="patUplandSeis" width="5.6" height="5.6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">\n',
  '      <rect width="5.6" height="5.6" fill="#dfd2b8"/>\n',
  '      <line x1="0" y1="2.8" x2="5.6" y2="2.8" stroke="#8a7450" stroke-width="0.45" stroke-opacity="0.55"/>\n',
  '    </pattern>\n',
  '    <pattern id="patFanDots" width="4.4" height="4.4" patternUnits="userSpaceOnUse">\n',
  '      <rect width="4.4" height="4.4" fill="#f2e4be"/>\n',
  '      <circle cx="1.2" cy="1.2" r="0.50" fill="#94743b" fill-opacity="0.52"/>\n',
  '      <circle cx="3.3" cy="3.2" r="0.40" fill="#94743b" fill-opacity="0.44"/>\n',
  '    </pattern>\n',
  '    <marker id="marArrowTeal" viewBox="0 0 8 8" refX="6.5" refY="4" markerWidth="4.8" markerHeight="4.8" orient="auto-start-reverse">\n',
  '      <path d="M 1,1.2 L 7,4 L 1,6.8 z" fill="#0d7c54"/>\n',
  '    </marker>\n',
  '    <marker id="flowArrow" viewBox="0 0 8 8" refX="6.2" refY="4" markerWidth="4.0" markerHeight="4.0" orient="auto">\n',
  '      <path d="M 1,1.4 L 6.8,4 L 1,6.6" fill="none" stroke="#54442d" stroke-width="1.25" stroke-linecap="round" stroke-linejoin="round"/>\n',
  '    </marker>\n',
  '  </defs>\n'
)

# ==============================================================================
# 1. REARRANGED 3-PANEL MAIN FIGURE 1 (Panels A + B top; LARGE Panel C + Matched Sidebar bottom!)
#    - Panel C = Middle Devonian Palaeogeography & Facies Map (ONLY Well 12/13-1; NO Eday Marl green line!)
#    - Canvas: 493.2 x 670 pt = 174.0 x 236.4 mm (SJG max 174 x 239 mm; ZERO wasted whitespace!)
# ==============================================================================
build_large_panel_C3 <- function() {
  yc3 <- 364.0; xc3 <- 8.0; wc3 <- 316.0; hc3 <- 290.0
  xl3 <- 333.0; wl3 <- 154.0  # Right edge = 487.0 pt (exact alignment with Panel B!)

  c3_crs  <- "+proj=laea +lat_0=58.58 +lon_0=-2.52 +datum=WGS84 +units=m +no_defs"
  xlim_c3 <- c(-131000, 131000)                       # 262.0 km wide (-4.77 W to -0.27 W)
  ylim_c3 <- c(-118000, -118000 + 262000 * hc3 / wc3) # 240.44 km tall (57.51 N to 59.66 N; exact 1:1!)

  mx3 <- function(xm) xc3 + (xm - xlim_c3[1]) / (xlim_c3[2] - xlim_c3[1]) * wc3
  my3 <- function(ym) yc3 + (ylim_c3[2] - ym) / (ylim_c3[2] - ylim_c3[1]) * hc3
  ll3 <- function(lon, lat) {
    xy <- st_coordinates(st_transform(st_sfc(st_point(c(lon, lat)), crs = 4326), c3_crs))
    c(mx3(xy[1, 1]), my3(xy[1, 2]))
  }

  c3_frame <- st_sfc(st_polygon(list(rbind(
    c(xlim_c3[1], ylim_c3[1]), c(xlim_c3[2], ylim_c3[1]),
    c(xlim_c3[2], ylim_c3[2]), c(xlim_c3[1], ylim_c3[2]), c(xlim_c3[1], ylim_c3[1])
  ))), crs = c3_crs)

  pc3 <- function(sf_obj, simp_m = 45) {
    x <- st_transform(sf_obj, c3_crs) |> st_make_valid()
    if (simp_m > 0) x <- suppressWarnings(st_simplify(x, dTolerance = simp_m, preserveTopology = TRUE)) |> st_make_valid()
    suppressWarnings(st_intersection(x, c3_frame))
  }

  coast3 <- pc3(bgs_coast, simp_m = 200)
  flt3   <- pc3(dev_flts,  simp_m = 40)
  fac3   <- pc3(fac_doms,  simp_m = 45)
  flow3  <- pc3(flow_vec,  simp_m = 0)

  fp3   <- flt3 %>% filter(hierarchy == "principal")
  flk3  <- flt3 %>% filter(hierarchy == "inferred_link")
  fork3 <- flt3 %>% filter(hierarchy == "onshore_devonian")
  fhlm3 <- flt3 %>% filter(source_group == "BGS_21CXRM", hierarchy == "post_devonian_reactivated")
  fsec3 <- flt3 %>% filter(
    (source_group == "BGS_21CXRM" & hierarchy == "seismic_secondary" & len_km >= 14) |
    (source_group %in% c("NSTA_CNS_MF", "NSTA_NNS_ESP") & hierarchy == "seismic_secondary")
  )

  f3_unk   <- fac3 %>% filter(code == "UNKNOWN")
  f3_lacs  <- fac3 %>% filter(code == "CYCLIC_LAC_SEISMIC")
  f3_shal  <- fac3 %>% filter(code == "SHALLOW_LAKE")
  f3_deep  <- fac3 %>% filter(code == "DEEP_LAKE")
  f3_plain <- fac3 %>% filter(code == "SANDSTONE_PLAIN")
  f3_fan   <- fac3 %>% filter(code == "ALLUVIAL_FAN")
  f3_upls  <- fac3 %>% filter(code == "UPLAND_SEISMIC")
  f3_upl   <- fac3 %>% filter(code %in% c("UPLAND", "UPLAND_INLIER"))

  fl_fluv3 <- flow3 %>% filter(flow_type == "fluvial")
  fl_mar3  <- flow3 %>% filter(flow_type == "marine")

  # Graticule ticks & subtle grid for Panel C3
  grat3 <- character(0)
  for (la in c(58, 59)) {
    ln <- suppressWarnings(st_intersection(st_transform(st_sfc(st_linestring(cbind(seq(-6, 1, by = 0.1), la)), crs = 4326), c3_crs), c3_frame))
    grat3 <- c(grat3, sf_line_to_svg(ln, mx3, my3, stroke = "#777777", stroke_w = 0.28, stroke_op = 0.22))
  }
  for (lo in c(-4, -3, -2, -1)) {
    ln <- suppressWarnings(st_intersection(st_transform(st_sfc(st_linestring(cbind(lo, seq(56.5, 60.5, by = 0.1))), crs = 4326), c3_crs), c3_frame))
    grat3 <- c(grat3, sf_line_to_svg(ln, mx3, my3, stroke = "#777777", stroke_w = 0.28, stroke_op = 0.22))
  }

  lon_ticks3 <- character(0)
  bot_e3 <- st_sfc(st_linestring(rbind(c(xlim_c3[1], ylim_c3[1]), c(xlim_c3[2], ylim_c3[1]))), crs = c3_crs)
  for (lo in c(-4, -3, -2, -1)) {
    ln <- st_transform(st_sfc(st_linestring(cbind(lo, seq(56.5, 60.5, by = 0.05))), crs = 4326), c3_crs)
    ix <- suppressWarnings(st_intersection(ln, bot_e3))
    if (length(ix) == 0 || st_is_empty(ix)) next
    xt <- mx3(st_coordinates(ix)[1, 1])
    lon_ticks3 <- c(lon_ticks3,
      sprintf('  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#1d1d1b" stroke-width="0.70"/>\n', xt, yc3 + hc3, xt, yc3 + hc3 + 3.2),
      sprintf('  <text x="%.2f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" fill="#1d1d1b" text-anchor="middle">%d°W</text>\n', xt, yc3 + hc3 + 11.4, -lo)
    )
  }

  lat_ticks3 <- character(0)
  rt_e3 <- st_sfc(st_linestring(rbind(c(xlim_c3[2], ylim_c3[1]), c(xlim_c3[2], ylim_c3[2]))), crs = c3_crs)
  for (la in c(58, 59)) {
    ln <- st_transform(st_sfc(st_linestring(cbind(seq(-6.0, 0.5, by = 0.05), la)), crs = 4326), c3_crs)
    ix <- suppressWarnings(st_intersection(ln, rt_e3))
    if (length(ix) == 0 || st_is_empty(ix)) next
    yt <- my3(st_coordinates(ix)[1, 2])
    lat_ticks3 <- c(lat_ticks3,
      sprintf('  <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="#1d1d1b" stroke-width="0.70"/>\n', xc3 + wc3 - 4.4, yt, xc3 + wc3, yt),
      sprintf('  <text x="%.2f" y="%.2f" font-family="Arial, Helvetica, sans-serif" font-size="8.2" fill="#1d1d1b" stroke="#ffffff" stroke-width="2.4" stroke-linejoin="round" paint-order="stroke" text-anchor="end">%d°N</text>\n', xc3 + wc3 - 6.0, yt + 2.8, la)
    )
  }

  # Coordinates for generous, clutter-free labels on LARGE Panel C3
  w12_3  <- ll3(-2.4203, 58.5123)
  p_nwo3 <- ll3(-4.33,   59.37)
  p_sh3  <- ll3(-3.52,   59.41)
  p_wob3 <- ll3(-3.89,   59.06)
  p_ork3 <- ll3(-2.60,   59.04)
  p_cai3 <- ll3(-3.36,   58.45)
  p_shl3 <- ll3(-2.14,   58.23)
  p_dep3 <- ll3(-1.62,   58.53)
  p_fan3 <- ll3(-3.80,   58.09)
  p_q73  <- ll3(-0.74,   59.42)
  p_wfh3 <- ll3(-1.66,   59.23)
  p_ch3  <- ll3(-1.76,   58.72)
  p_eob3 <- ll3(-1.38,   58.95)
  p_hh3  <- ll3(-0.98,   58.06)
  p_gh3  <- ll3(-3.04,   57.58)
  p_tur3 <- ll3(-2.22,   57.64)
  p_sc3  <- ll3(-3.95,   58.25)
  p_sr3  <- ll3(-2.80,   57.84)
  p_ggf3 <- ll3(-3.95,   57.74)
  p_wbf3 <- ll3(-2.06,   59.22)
  p_wf3  <- ll3(-1.66,   58.625)
  p_ss3  <- ll3(-4.42,   58.88)

  sin3_1 <- sinistral_arrows_svg(ll3(-3.82, 57.80), ll3(-3.50, 58.08), sep = 3.0, len = 13.0)
  sin3_2 <- sinistral_arrows_svg(ll3(-2.14, 59.02), ll3(-1.90, 59.32), sep = 3.0, len = 13.0)
  sb50_3 <- (50000 / (xlim_c3[2] - xlim_c3[1])) * wc3

  # Matched-height dedicated Legend Sidebar (x = 333..487, y = 364..654; 7 clean Walther's-Law facies classes!)
  sx <- xl3 + 7.5
  sw <- 15.5; sh <- 9.4
  tx <- sx + sw + 5.2
  y_f0 <- yc3 + 27.5; dy_f <- 20.6
  y_div <- yc3 + 174.5
  y_s0 <- y_div + 21.5; dy_s <- 17.8

  leg_sidebar <- paste0(
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#fafafa" stroke="#bbbbbb" stroke-width="0.55"/>\n', xl3, yc3, wl3, hc3),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.8" font-weight="bold" fill="#1d1d1b">Eifelian-Givetian facies</text>\n', sx, yc3 + 17.0),
    # 7 full-size individual swatches in strict Walther's-Law order
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#cbb692" stroke="#6e5a3b" stroke-width="0.45"/>\n', sx, y_f0 + 0*dy_f, sw, sh),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Emergent upland / basement</text>\n', tx, y_f0 + 0*dy_f + 7.5),
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="url(#patUplandSeis)" stroke="#8a7450" stroke-width="0.45" stroke-dasharray="2.4,1.3"/>\n', sx, y_f0 + 1*dy_f, sw, sh),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Intrabasinal ridge (seismic)</text>\n', tx, y_f0 + 1*dy_f + 7.5),
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="url(#patFanDots)" stroke="#9a7e4a" stroke-width="0.45"/>\n', sx, y_f0 + 2*dy_f, sw, sh),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Proximal alluvial fan</text>\n', tx, y_f0 + 2*dy_f + 7.5),
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="#f7efd4" stroke="#a59260" stroke-width="0.45"/>\n', sx, y_f0 + 3*dy_f, sw, sh),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Alluvial plain / marginal sst.</text>\n', tx, y_f0 + 3*dy_f + 7.5),
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="url(#patShallowLake)" stroke="#5b93ba" stroke-width="0.45"/>\n', sx, y_f0 + 4*dy_f, sw, sh),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Cyclic / ephemeral playa-lake</text>\n', tx, y_f0 + 4*dy_f + 7.5),
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="url(#patLakeSeis)" stroke="#5b93ba" stroke-width="0.45"/>\n', sx, y_f0 + 5*dy_f, sw, sh),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Cyclic lacustrine (seismic)</text>\n', tx, y_f0 + 5*dy_f + 7.5),
    sprintf('  <rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="url(#patDeepLake)" stroke="#123d63" stroke-width="0.45"/>\n', sx, y_f0 + 6*dy_f, sw, sh),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b">Distal cyclic anoxic lake</text>\n', tx, y_f0 + 6*dy_f + 7.5),
    # Divider + Structure & Key Features (clean 5 items including secondary/onshore Devonian faults!)
    sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#cccccc" stroke-width="0.55"/>\n', sx, y_div, xl3 + wl3 - 8.0, y_div),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="8.8" font-weight="bold" fill="#1d1d1b">Structure &amp; key features</text>\n', sx, y_div + 14.0),
    sprintf('  <circle cx="%.1f" cy="%.1f" r="3.4" fill="#ffffff"/><circle cx="%.1f" cy="%.1f" r="2.7" fill="#e31a1c" stroke="#7a0000" stroke-width="0.50"/>\n', sx + sw/2, y_s0 + 0*dy_s + 4.0, sx + sw/2, y_s0 + 0*dy_s + 4.0),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" font-weight="bold" fill="#c81010">Well 12/13-1 (this study)</text>\n', tx, y_s0 + 0*dy_s + 6.8),
    sprintf('  <path d="M%.1f,%.1f H%.1f M%.1f,%.1f v2.8 M%.1f,%.1f v2.8" fill="none" stroke="#1d1d1b" stroke-width="0.95"/>\n',
            sx, y_s0 + 1*dy_s + 3.4, sx + sw, sx + 5.0, y_s0 + 1*dy_s + 3.4, sx + 11.5, y_s0 + 1*dy_s + 3.4),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.7" fill="#1d1d1b">Major Devonian fault (ticks)</text>\n', tx, y_s0 + 1*dy_s + 6.8),
    sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#444444" stroke-width="0.52"/>\n', sx, y_s0 + 2*dy_s + 4.2, sx + sw, y_s0 + 2*dy_s + 4.2),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.7" fill="#1d1d1b">Secondary / onshore fault</text>\n', tx, y_s0 + 2*dy_s + 6.8),
    sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#1d1d1b" stroke-width="1.10"/>\n', sx, y_s0 + 3*dy_s + 4.2, sx + 7.6, y_s0 + 3*dy_s + 4.2),
    sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#1d1d1b" stroke-width="0.92" stroke-dasharray="2.2,1.2"/>\n', sx + 8.4, y_s0 + 3*dy_s + 4.2, sx + sw, y_s0 + 3*dy_s + 4.2),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.7" fill="#1d1d1b">GGF-WBF zone (dash: link)</text>\n', tx, y_s0 + 3*dy_s + 6.8),
    sprintf('  <line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#54442d" stroke-width="0.92" marker-end="url(#flowArrow)"/>\n', sx, y_s0 + 4*dy_s + 4.2, sx + sw - 1.0, y_s0 + 4*dy_s + 4.2),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.7" fill="#1d1d1b">Drainage</text>\n', tx, y_s0 + 4*dy_s + 6.8)
  )

  paste0(
    sprintf('  <defs><clipPath id="clipC3Frame"><rect x="%.2f" y="%.2f" width="%.2f" height="%.2f"/></clipPath></defs>\n', xc3, yc3, wc3, hc3),
    '  <g id="PanelC_LargeMainPalaeogeography" clip-path="url(#clipC3Frame)">\n',
    sprintf('    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="#d8edf9"/>\n', xc3, yc3, wc3, hc3),
    sf_poly_to_svg(f3_lacs,  mx3, my3, fill = "url(#patLakeSeis)",    stroke = "#5b93ba", stroke_w = 0.45), '\n',
    sf_poly_to_svg(f3_shal,  mx3, my3, fill = "url(#patShallowLake)", stroke = "#5e94ba", stroke_w = 0.40), '\n',
    sf_poly_to_svg(f3_deep,  mx3, my3, fill = "url(#patDeepLake)",    stroke = "#184b73", stroke_w = 0.50), '\n',
    sf_poly_to_svg(f3_plain, mx3, my3, fill = "#f7efd4",              stroke = "#a59260", stroke_w = 0.40), '\n',
    sf_poly_to_svg(f3_fan,   mx3, my3, fill = "url(#patFanDots)",     stroke = "#a38750", stroke_w = 0.42), '\n',
    sf_poly_to_svg(f3_upls,  mx3, my3, fill = "url(#patUplandSeis)",  stroke = "#8a7450", stroke_w = 0.46, dash = "2.6,1.5"), '\n',
    sf_poly_to_svg(f3_upl,   mx3, my3, fill = "#cbb692",              stroke = "#6e5a3b", stroke_w = 0.48), '\n',
    paste(grat3, collapse = "\n"), '\n',
    sf_poly_to_svg(coast3,   mx3, my3, fill = "none", stroke = "#3a352c", stroke_w = 0.44), '\n',
    sf_line_to_svg(fsec3,    mx3, my3, stroke = "#444444", stroke_w = 0.44, stroke_op = 0.72), '\n',
    sf_line_to_svg(fhlm3,    mx3, my3, stroke = "#444444", stroke_w = 0.56, stroke_op = 0.80), '\n',
    sf_line_to_svg(fork3,    mx3, my3, stroke = "#2b2b2b", stroke_w = 0.58, stroke_op = 0.88), '\n',
    sf_line_to_svg(flk3,     mx3, my3, stroke = "#1d1d1b", stroke_w = 0.90, stroke_op = 0.92, dash = "2.8,1.6"), '\n',
    sf_line_to_svg(fp3,      mx3, my3, stroke = "#1d1d1b", stroke_w = 0.92, stroke_op = 0.94), '\n',
    make_fault_ticks_svg(fp3,   mx3, my3, spacing_pt = 14.5, tick_len_pt = 2.8, sw = 0.58),
    make_fault_ticks_svg(fork3, mx3, my3, spacing_pt = 12.0, tick_len_pt = 1.9, stroke = "#2b2b2b", sw = 0.44),
    make_fault_ticks_svg(fhlm3, mx3, my3, spacing_pt = 14.5, tick_len_pt = 2.0, stroke = "#444444", sw = 0.44),
    sf_line_to_svg(fl_fluv3, mx3, my3, stroke = "#54442d", stroke_w = 0.80, stroke_op = 0.90, marker_end = "flowArrow"), '\n',
    # ONLY Main Well 12/13-1 (clean bold red circle, NO Eday Marl green ring!)
    well_1213_circle_svg(w12_3[1], w12_3[2], r_dot = 3.8, marine_ring = FALSE),
    # Crisp, generously sized geographic, structural & facies labels (all >= 6.1 pt)
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="2.0" paint-order="stroke" text-anchor="middle">Western Upland</text>\n', p_nwo3[1] + 5.0, p_nwo3[2] - 2.6),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.5" font-style="italic" fill="#59462b" stroke="#cbb692" stroke-width="1.7" paint-order="stroke" text-anchor="middle">(non-ORS basement)</text>\n', p_nwo3[1] + 5.0, p_nwo3[2] + 5.8),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.2" font-style="italic" font-weight="bold" fill="#524024" stroke="#ffffff" stroke-width="2.0" paint-order="stroke" text-anchor="middle" transform="rotate(-60 %.1f %.1f)">North Shoal High?</text>\n', p_sh3[1], p_sh3[2] + 1.5, p_sh3[1], p_sh3[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" font-style="italic" font-weight="bold" fill="#184b73" stroke="#ffffff" stroke-width="2.0" paint-order="stroke" text-anchor="middle">West Orkney</text>\n', p_wob3[1] + 1.0, p_wob3[2] - 2.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" font-style="italic" font-weight="bold" fill="#184b73" stroke="#ffffff" stroke-width="2.0" paint-order="stroke" text-anchor="middle">Basin (seis.)</text>\n', p_wob3[1] + 1.0, p_wob3[2] + 5.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.3" font-style="italic" fill="#1d1d1b" stroke="#ffffff" stroke-width="2.0" paint-order="stroke" text-anchor="middle" transform="rotate(-58 %.1f %.1f)">Stack-Skerry F.Z.</text>\n', p_ss3[1] - 2.5, p_ss3[2] - 1.5, p_ss3[1] - 2.5, p_ss3[2] - 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" font-weight="bold" fill="#1d1d1b" stroke="#d8edf9" stroke-width="2.2" paint-order="stroke" text-anchor="middle">ORKNEY</text>\n', p_ork3[1] + 5.0, p_ork3[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-weight="bold" fill="#1d1d1b" stroke="#d8edf9" stroke-width="2.0" paint-order="stroke" text-anchor="middle">Caithness</text>\n', p_cai3[1], p_cai3[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" font-style="italic" fill="#21537a" stroke="#d8edf9" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Cyclic /</text>\n', p_shl3[1], p_shl3[2] - 2.6),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" font-style="italic" fill="#21537a" stroke="#d8edf9" stroke-width="1.8" paint-order="stroke" text-anchor="middle">playa-lake</text>\n', p_shl3[1], p_shl3[2] + 5.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" font-weight="bold" fill="#0b2f52" stroke="#7cb6e0" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Distal cyclic</text>\n', p_dep3[1] + 1.0, p_dep3[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" font-weight="bold" fill="#0b2f52" stroke="#7cb6e0" stroke-width="1.8" paint-order="stroke" text-anchor="middle">anoxic lake</text>\n', p_dep3[1] + 1.0, p_dep3[2] + 6.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.6" font-style="italic" fill="#6b562a" stroke="#f2e4be" stroke-width="1.7" paint-order="stroke" text-anchor="middle" transform="rotate(-38 %.1f %.1f)">Alluvial fan</text>\n', p_fan3[1] + 2.0, p_fan3[2] + 1.0, p_fan3[1] + 2.0, p_fan3[2] + 1.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="2.0" paint-order="stroke" text-anchor="middle">Cyclic lacustrine</text>\n', p_q73[1] - 3.0, p_q73[2] - 2.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.8" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="2.0" paint-order="stroke" text-anchor="middle">(seismic)</text>\n', p_q73[1] - 3.0, p_q73[2] + 5.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.7" font-weight="bold" fill="#524024" stroke="#dfd2b8" stroke-width="1.8" paint-order="stroke" text-anchor="middle" transform="rotate(-52 %.1f %.1f)">West Fladen High?</text>\n', p_wfh3[1], p_wfh3[2], p_wfh3[1], p_wfh3[2]),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-weight="bold" fill="#524024" stroke="#dfd2b8" stroke-width="2.0" paint-order="stroke" text-anchor="middle">Caithness Ridge?</text>\n', p_ch3[1] + 3.0, p_ch3[2] + 1.8),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="2.0" paint-order="stroke" text-anchor="middle">East Orkney</text>\n', p_eob3[1] - 1.5, p_eob3[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" font-weight="bold" fill="#184b73" stroke="#cce4f4" stroke-width="2.0" paint-order="stroke" text-anchor="middle">Basin (seismic)</text>\n', p_eob3[1] - 1.5, p_eob3[2] + 6.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Ross-Halibut</text>\n', p_hh3[1] - 6.0, p_hh3[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="1.8" paint-order="stroke" text-anchor="middle">High</text>\n', p_hh3[1] - 6.0, p_hh3[2] + 6.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" font-weight="bold" fill="#463722" stroke="#cbb692" stroke-width="2.0" paint-order="stroke" text-anchor="middle">Grampian Highlands</text>\n', p_gh3[1], p_gh3[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.1" font-style="italic" font-weight="bold" fill="#5e4926" stroke="#f2e4be" stroke-width="1.6" paint-order="stroke" text-anchor="middle">Turriff</text>\n', p_tur3[1] + 2.2, p_tur3[2] - 0.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.1" font-style="italic" font-weight="bold" fill="#5e4926" stroke="#f2e4be" stroke-width="1.6" paint-order="stroke" text-anchor="middle">Basin</text>\n', p_tur3[1] + 2.2, p_tur3[2] + 6.4),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" fill="#463722" stroke="#cbb692" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Scaraben</text>\n', p_sc3[1] - 1.0, p_sc3[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" fill="#463722" stroke="#cbb692" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Ridge</text>\n', p_sc3[1] - 1.0, p_sc3[2] + 6.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.0" font-style="italic" fill="#6b562a" stroke="#f7efd4" stroke-width="1.8" paint-order="stroke" text-anchor="middle">Alluvial plain</text>\n', p_sr3[1] + 5.0, p_sr3[2] + 1.5),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.6" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="2.4" paint-order="stroke" transform="rotate(-48 %.1f %.1f)">GGF</text>\n', p_ggf3[1] + 4.0, p_ggf3[2] + 2.0, p_ggf3[1] + 4.0, p_ggf3[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.5" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="2.4" paint-order="stroke" transform="rotate(-64 %.1f %.1f)">WBF</text>\n', p_wbf3[1] - 5.5, p_wbf3[2] + 2.0, p_wbf3[1] - 5.5, p_wbf3[2] + 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="6.6" font-weight="bold" fill="#1d1d1b" stroke="#ffffff" stroke-width="2.1" paint-order="stroke" text-anchor="middle">Wick Fault</text>\n', p_wf3[1] + 2.0, p_wf3[2] - 2.0),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="9.4" font-weight="bold" fill="#e31a1c" stroke="#ffffff" stroke-width="2.6" paint-order="stroke" text-anchor="end">12/13-1</text>\n', w12_3[1] - 6.5, w12_3[2] - 4.0),
    # Crisp pure-vector North arrow in open upper-right corner (aligned to exact local true North!)
    north_arrow_svg(xc3 + wc3 - 13.5, yc3 + 21.5, angle_deg = north_angle_deg(-0.5, 59.5, c3_crs), scale = 1.05, halo = "#cce4f4"),
    # Crisp 50 km scale bar in open SE corner (matches Panel A bottom-right scale bar!)
    sprintf('    <rect x="%.1f" y="%.1f" width="%.1f" height="17.8" rx="1.4" fill="#ffffff" fill-opacity="0.90" stroke="#aaaaaa" stroke-width="0.38"/>\n', xc3 + wc3 - sb50_3 - 13.5, yc3 + hc3 - 22.0, sb50_3 + 9.0),
    sprintf('    <path d="M %.1f,%.1f v 3.4 h %.2f v -3.4" fill="none" stroke="#1d1d1b" stroke-width="0.92"/>\n', xc3 + wc3 - sb50_3 - 9.0, yc3 + hc3 - 10.6, sb50_3),
    sprintf('    <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="7.8" fill="#1d1d1b" text-anchor="middle">50 km</text>\n', xc3 + wc3 - sb50_3/2 - 9.0, yc3 + hc3 - 12.6),
    '  </g>\n',
    sprintf('  <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="none" stroke="#1d1d1b" stroke-width="0.80"/>\n', xc3, yc3, wc3, hc3),
    sprintf('  <text x="%.1f" y="%.1f" font-family="Arial, Helvetica, sans-serif" font-size="12.5" font-weight="bold" fill="#1d1d1b" stroke="#cbb692" stroke-width="2.4" paint-order="stroke">C</text>\n', xc3 + 6.5, yc3 + 15.5),
    paste(lat_ticks3, collapse = ""),
    paste(lon_ticks3, collapse = ""),
    leg_sidebar
  )
}

if (want_fig01) {
  main3_svg <- paste0(
    '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n',
    '<svg xmlns="http://www.w3.org/2000/svg" width="493.2pt" height="670pt" viewBox="0 0 493.2 670">\n',
    '  <rect x="0" y="0" width="493.2" height="670" fill="#ffffff"/>\n',
    build_panel_A_gis(),
    build_clean_strat_column(x0 = 211, y0 = 12, panel_lab = "B"),
    build_large_panel_C3(),
    '</svg>\n'
  )
  export_svg_bundle("Fig01_setting", main3_svg)
}

if (want_si20) {
  si_svg <- paste0(
    '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n',
    '<svg xmlns="http://www.w3.org/2000/svg" width="493.2pt" height="335pt" viewBox="0 0 493.2 335">\n',
    '  <rect x="0" y="0" width="493.2" height="335" fill="#ffffff"/>\n',
    si_shared_defs,
    '  <g transform="translate(0,-357)">\n',
    make_panel_C(show_ref_well = TRUE, panel_lab = "A"),
    make_panel_D(show_all_wells = TRUE, show_eday_line = TRUE, panel_lab = "B"),
    '  </g>\n',
    '</svg>\n'
  )
  export_svg_bundle("FigS20_basin_well_control", si_svg)
}
