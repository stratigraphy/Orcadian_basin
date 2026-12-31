# ==============================================================================
# build_orcadian_gis_v26.R
# 100% VERIFIED OFFICIAL GIS + PRIMARY NDR WELL AUDIT + LITERATURE SYNTHESIS (v26)
# Major v26 evidence-driven upgrades:
#   1. Quadrant 7 (7/16-1) & East Shetland Platform: Replaces BGS [264]'s inaccurate
#      grey "Not proved in wells (unknown)" blanket over Quadrant 7 using official
#      NSTA NNS_ESP (_13_Devonian_Dep_Facies.shp: 'Lacustrine mud- and sandstones'
#      + 'Non-marine deposition and erosion' West Fladen High ridge) calibrated by
#      primary NDR reports for 7/16-1 (548 m Mid-ORS playa claystone/sst + 21.2 ppm U
#      flooding spike over 290 m cored sheetflood Strath Rory sst), 14/2-1 (759 m
#      barren 85%-sand fluvial red beds), 14/4-1 (45.5 m barren ?Devonian varicoloured
#      mudstone/breccia), 14/6-1 (Marshall 1986: latest Givetian-Frasnian UORS with
#      scolecodonts, TOC 0.03-0.26%), and 14/8-1 (155 m red-green silty claystone +
#      dolomite below Carb.). Genuinely undrilled Quads 5-6 (0 wells!) & East Orkney /
#      Dutch Bank (no proved Orcadia Fm) remain honestly mapped as seismic-inferred /
#      unproved cyclic lacustrine (CYCLIC_LAC_SEISMIC).
#   2. Verified Axial Depocentre Recalibration (DEEP_LAKE): Pulls the mud-dominated,
#      frequent-anoxic axial depocentre OFF Orkney (~540 m, 70-85% ephemeral playa per
#      Astin 1990; only 6% laminite+near-laminite per Speed 1999), OFF the zero-well
#      northern edge (>59.35 N), and OFF verified sand-diluted 12/18-1 (66.0% <60 API,
#      U_med 0.27 ppm; Marshall & Hewett 2003 p. 72). Strictly bounds DEEP_LAKE to
#      data-proved NE Caithness (>3 km, TOC up to 9.65%) + GGF/Wick-Halibut axial
#      trough (11/25-2, 12/13-1, 12/14-1, 13/19-1, 14/19-11).
#   3. Full Primary-Audited SI Well Control: Adds 7/16-1, 14/2-1, 14/4-1, reclassifies
#      12/18-1 (mixed_lacustrine) and 14/8-1 (uors_barren_td), includes 14/19-11, and
#      maintains 0.00 km illegal Walther's-Law borders + 100% well-belt agreement!
# ==============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
})
sf_use_s2(FALSE)

in_base <- "C:/Users/Administrator/.gemini/antigravity/brain/1cd5b6d3-125f-4d87-a18e-6bbf3ae2e606/scratch/gis_data"
bgs_o   <- file.path(in_base, "bgs_21cxrm_official")
zbase   <- file.path(in_base, "nsta_zips")
out_dir <- "C:/Users/Administrator/.gemini/antigravity/brain/1cd5b6d3-125f-4d87-a18e-6bbf3ae2e606/scratch/gis_out"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rd84 <- function(p, bb = NULL, geom_type = NULL) {
  x <- suppressWarnings(st_read(p, quiet = TRUE))
  x <- st_transform(x, 4326)
  x <- x[!st_is_empty(x), ]
  x <- suppressWarnings(st_make_valid(x))
  if (!is.null(bb)) {
    x <- suppressWarnings(st_crop(x, bb))
    x <- x[!st_is_empty(x), ]
  }
  if (!is.null(geom_type) && nrow(x) > 0) {
    x <- suppressWarnings(st_collection_extract(x, geom_type))
    x <- x[!st_is_empty(x), ]
  }
  x
}

orient_line <- function(geom, want_dir = c("W2E", "E2W", "S2N", "N2S", "SW2NE", "NE2SW", "NW2SE", "SE2NW")) {
  want_dir <- match.arg(want_dir)
  co <- st_coordinates(geom)[, 1:2, drop = FALSE]
  dx <- co[nrow(co), 1] - co[1, 1]
  dy <- co[nrow(co), 2] - co[1, 2]
  flip <- switch(want_dir,
    W2E   = dx < 0,
    E2W   = dx > 0,
    S2N   = dy < 0,
    N2S   = dy > 0,
    SW2NE = (dx + dy) < 0,
    NE2SW = (dx + dy) > 0,
    NW2SE = (dx - dy) < 0,
    SE2NW = (dx - dy) > 0
  )
  if (flip) co <- co[nrow(co):1, , drop = FALSE]
  st_linestring(co)
}

mk_poly <- function(m) {
  if (!all(m[1, ] == m[nrow(m), ])) m <- rbind(m, m[1, ])
  st_polygon(list(m))
}
chaikin_poly <- function(mat, iter = 2) {
  m <- mat
  if (all(m[1, ] == m[nrow(m), ])) m <- m[-nrow(m), , drop = FALSE]
  for (k in seq_len(iter)) {
    n <- nrow(m); out <- matrix(0, nrow = 2 * n, ncol = 2)
    for (i in seq_len(n)) {
      j <- if (i == n) 1 else i + 1
      out[2*i - 1, ] <- 0.75 * m[i, ] + 0.25 * m[j, ]
      out[2*i,     ] <- 0.25 * m[i, ] + 0.75 * m[j, ]
    }
    m <- out
  }
  rbind(m, m[1, ])
}

# Fixed-metric-scale geological corner smoothers (EPSG:27700 metres)
densify_coords_m <- function(mat, step_m = 4500) {
  m <- mat[, 1:2, drop = FALSE]
  n <- nrow(m)
  if (n < 2L) return(m)
  out <- vector("list", n - 1L)
  for (i in seq_len(n - 1L)) {
    p0 <- m[i, ]; p1 <- m[i + 1L, ]
    d <- sqrt(sum((p1 - p0)^2))
    k <- max(1L, as.integer(ceiling(d / step_m)))
    ts <- seq(0, 1, length.out = k + 1L)[-(k + 1L)]
    out[[i]] <- cbind(p0[1] + ts * (p1[1] - p0[1]), p0[2] + ts * (p1[2] - p0[2]))
  }
  rbind(do.call(rbind, out), m[n, , drop = FALSE])
}

chaikin_closed_m <- function(mat, n_iter = 3L) {
  m <- mat[, 1:2, drop = FALSE]
  if (nrow(m) >= 2L && all(abs(m[1, ] - m[nrow(m), ]) < 1e-4)) m <- m[-nrow(m), , drop = FALSE]
  if (nrow(m) < 3L) return(rbind(m, m[1, , drop = FALSE]))
  for (it in seq_len(n_iter)) {
    n <- nrow(m)
    m2 <- rbind(m[-1L, , drop = FALSE], m[1L, , drop = FALSE])
    out <- matrix(0, nrow = 2L * n, ncol = 2L)
    out[seq(1L, 2L * n, 2L), ] <- 0.75 * m + 0.25 * m2
    out[seq(2L, 2L * n, 2L), ] <- 0.25 * m + 0.75 * m2
    m <- out
  }
  rbind(m, m[1L, , drop = FALSE])
}

chaikin_open_m <- function(mat, n_iter = 3L) {
  m <- mat[, 1:2, drop = FALSE]
  if (nrow(m) < 3L) return(m)
  for (it in seq_len(n_iter)) {
    n <- nrow(m)
    p1 <- m[-n, , drop = FALSE]; p2 <- m[-1L, , drop = FALSE]
    q  <- 0.75 * p1 + 0.25 * p2
    r  <- 0.25 * p1 + 0.75 * p2
    inter <- matrix(0, nrow = 2L * (n - 1L), ncol = 2L)
    inter[seq(1L, 2L * (n - 1L), 2L), ] <- q
    inter[seq(2L, 2L * (n - 1L), 2L), ] <- r
    m <- rbind(m[1L, , drop = FALSE], inter[-c(1L, nrow(inter)), , drop = FALSE], m[n, , drop = FALSE])
  }
  m
}

smooth_geol_line_sf <- function(sf_obj, step_m = 4500, simp_m = 400, n_iter = 3L) {
  if (nrow(sf_obj) == 0) return(sf_obj)
  m_sf <- st_transform(sf_obj, 27700)
  geoms <- st_geometry(m_sf)
  new_g <- lapply(seq_along(geoms), function(i) {
    g <- geoms[[i]]
    if (st_is_empty(g)) return(g)
    if (simp_m > 0) g <- suppressWarnings(st_simplify(g, dTolerance = simp_m, preserveTopology = TRUE))
    smooth_one <- function(ln_mat) {
      co <- as.matrix(ln_mat)[, 1:2, drop = FALSE]
      if (nrow(co) < 2L) return(st_linestring(co))
      st_linestring(chaikin_open_m(densify_coords_m(co, step_m), n_iter))
    }
    if (inherits(g, "LINESTRING")) {
      smooth_one(g)
    } else if (inherits(g, "MULTILINESTRING")) {
      st_multilinestring(lapply(unclass(g), function(x) as.matrix(smooth_one(x))))
    } else {
      g
    }
  })
  st_geometry(m_sf) <- st_sfc(new_g, crs = 27700)
  st_transform(m_sf, 4326)
}

smooth_geol_poly_m <- function(sfc_m, step_m = 5600, simp_m = 550, n_iter = 3L) {
  if (length(sfc_m) == 0 || all(st_is_empty(sfc_m))) return(sfc_m)
  is_sf_obj <- inherits(sfc_m, "sf")
  g_in <- if (is_sf_obj) st_geometry(sfc_m) else sfc_m
  g_out <- lapply(seq_along(g_in), function(i) {
    g <- g_in[[i]]
    if (st_is_empty(g)) return(g)
    if (simp_m > 0) g <- suppressWarnings(st_simplify(g, dTolerance = simp_m, preserveTopology = TRUE))
    smooth_poly <- function(poly_rings) {
      rings <- lapply(poly_rings, function(ring) {
        co <- as.matrix(ring)[, 1:2, drop = FALSE]
        if (nrow(co) < 4L) return(co)
        chaikin_closed_m(densify_coords_m(co, step_m), n_iter)
      })
      st_polygon(rings)
    }
    if (inherits(g, "POLYGON")) {
      smooth_poly(unclass(g))
    } else if (inherits(g, "MULTIPOLYGON")) {
      st_multipolygon(lapply(unclass(g), function(p) unclass(smooth_poly(p))))
    } else {
      g
    }
  })
  res_sfc <- suppressWarnings(st_make_valid(st_buffer(st_sfc(g_out, crs = 27700), 0)))
  if (is_sf_obj) {
    st_geometry(sfc_m) <- res_sfc
    return(sfc_m)
  }
  res_sfc <- suppressWarnings(st_collection_extract(res_sfc, "POLYGON"))
  st_make_valid(st_union(res_sfc))
}

smooth_geol_poly_sf <- function(sf_obj, step_m = 5600, simp_m = 550, n_iter = 3L) {
  if (nrow(sf_obj) == 0) return(sf_obj)
  m_sf <- st_transform(sf_obj, 27700)
  m_sf <- smooth_geol_poly_m(m_sf, step_m = step_m, simp_m = simp_m, n_iter = n_iter)
  st_make_valid(st_transform(m_sf, 4326))
}

# Viewport bbox extended slightly east (-0.18 W) so ALL Quadrant 7 & 14 wells (7/16-1, 14/2-1, 14/4-1, 14/6-1, 14/8-1, 14/19-11) sit inside!
vp_bb     <- st_bbox(c(xmin = -4.85, ymin = 57.30, xmax = -0.10, ymax = 59.78), crs = 4326)
vp_pad_bb <- st_bbox(c(xmin = -5.25, ymin = 57.00, xmax =  0.25, ymax = 60.18), crs = 4326)
scot_bb   <- st_bbox(c(xmin = -7.00, ymin = 56.00, xmax =  0.30, ymax = 61.00), crs = 4326)

# ==============================================================================
# LAYER 0 & 1: Official BGS DiGMapGB-625 Coastline, Onshore ORS & Stromness Inlier
# ==============================================================================
bgs_bed <- rd84(file.path(in_base, "bgs_625k_bedrock_scotland.geojson"), scot_bb, "POLYGON")
bgs_flt <- rd84(file.path(in_base, "bgs_625k_faults_scotland.geojson"), scot_bb, "LINESTRING")

bgs_coast_scot <- bgs_bed %>%
  st_union() %>%
  st_make_valid() %>%
  st_sf(
    name          = "Scotland, Orkney & Fair Isle Coastline (BGS DiGMapGB-625)",
    dataset_layer = "BGS_DiGMapGB_625_Bedrock",
    evidence_type = "official_onshore_mapping",
    source        = "BGS DiGMapGB-625 (1:625,000; Open Government Licence v3.0)",
    geometry      = .
  )

bgs_ors <- bgs_bed %>%
  filter(LEX_RCS %in% c("LORS-CSSM", "MOR-CSSM", "UORS-CSSM", "ORS-CSSM", "ATGK-SCSM", "DRCR-SCON")) %>%
  mutate(
    ors_unit = case_when(
      LEX_RCS %in% c("LORS-CSSM", "ATGK-SCSM", "DRCR-SCON") ~ "Lower Old Red Sandstone",
      LEX_RCS == "MOR-CSSM"  ~ "Middle Old Red Sandstone",
      LEX_RCS == "UORS-CSSM" ~ "Upper Old Red Sandstone",
      TRUE                   ~ "Undifferentiated Old Red Sandstone"
    ),
    dataset_layer = "BGS_DiGMapGB_625_Bedrock",
    evidence_type = "official_onshore_mapping",
    source        = "BGS DiGMapGB-625 (1:625,000; Open Government Licence v3.0)"
  ) %>%
  select(ors_unit, lex_rcs = LEX_RCS, age = AGE, lithology = LITHOLOGY, dataset_layer, evidence_type, source)

ork_inlier_bb <- st_bbox(c(xmin = -3.45, xmax = -3.18, ymin = 58.90, ymax = 59.06), crs = 4326)
stromness_inlier <- bgs_bed %>%
  filter(LEX_RCS == "UIAZ-FELSR") %>%
  st_crop(ork_inlier_bb) %>%
  st_make_valid() %>%
  st_union() %>%
  st_make_valid()

# ==============================================================================
# LAYER 2: devonian_faults.geojson (100% OFFICIAL VECTORS + GEOREF BIRD/UTLEY)
# ==============================================================================
f201 <- rd84(file.path(bgs_o, "201_summary_devonian_carb_faults.geojson"), vp_bb, "LINESTRING") %>%
  mutate(uid = row_number(), len_km = as.numeric(st_length(st_transform(., 27700))) / 1000)

f_wos <- rd84(file.path(zbase, "WoS/_13_Fault_lines_Devonian.shp"), vp_bb, "LINESTRING") %>%
  mutate(uid = row_number(), len_km = as.numeric(st_length(st_transform(., 27700))) / 1000)

f_esp <- rd84(file.path(zbase, "NNS_ESP/_13_Fault_lines_Devonian.shp"), vp_bb, "LINESTRING") %>%
  mutate(uid = row_number(), len_km = as.numeric(st_length(st_transform(., 27700))) / 1000)

bgs201_principal <- list(
  list(fid = 220, name = "Great Glen Fault",                sys = "GGFZ",           kin = "sinistral_transtensional", dip = "SE",  dir = "SW2NE", hier = "principal", bb = TRUE),
  list(fid =  52, name = "Great Glen Fault (offshore)",     sys = "GGFZ",           kin = "sinistral_transtensional", dip = "SE",  dir = "SW2NE", hier = "principal", bb = TRUE),
  list(fid = 144, name = "Walls Boundary Fault (S)",        sys = "GGFZ",           kin = "sinistral_transtensional", dip = "ESE", dir = "SW2NE", hier = "principal", bb = TRUE),
  list(fid = 251, name = "Helmsdale Fault",                 sys = "Helmsdale",      kin = "normal",                   dip = "SE",  dir = "SW2NE", hier = "post_devonian_reactivated", bb = TRUE),
  list(fid =  81, name = "Wick Fault",                      sys = "Wick",           kin = "normal",                   dip = "S",   dir = "W2E",   hier = "principal", bb = TRUE),
  list(fid =  55, name = "Smith Bank North Fault",          sys = "Wick-Smith Bank",kin = "normal",                   dip = "N",   dir = "E2W",   hier = "principal", bb = TRUE),
  list(fid = 156, name = "Smith Bank Fault",                sys = "Smith Bank",     kin = "normal",                   dip = "SE",  dir = "SW2NE", hier = "principal", bb = TRUE),
  list(fid =  65, name = "West Bank Fault N",               sys = "West Bank",      kin = "normal",                   dip = "SE",  dir = "SW2NE", hier = "principal", bb = TRUE),
  list(fid =  66, name = "West Bank Fault S",               sys = "West Bank",      kin = "normal",                   dip = "SE",  dir = "SW2NE", hier = "principal", bb = TRUE),
  list(fid =  60, name = "Central Ridge Fault",             sys = "Central Ridge",  kin = "normal",                   dip = "NW",  dir = "NE2SW", hier = "principal", bb = TRUE),
  list(fid = 147, name = "Caithness Ridge N Fault",         sys = "East Orkney",    kin = "normal",                   dip = "N",   dir = "E2W",   hier = "principal", bb = TRUE),
  list(fid = 146, name = "East Orkney Basin NW Fault",      sys = "East Orkney",    kin = "normal",                   dip = "SE",  dir = "SW2NE", hier = "principal", bb = TRUE),
  list(fid = 141, name = "East Orkney Basin NE Fault",      sys = "East Orkney",    kin = "normal",                   dip = "SW",  dir = "W2E",   hier = "principal", bb = TRUE),
  list(fid =  82, name = "Halibut Fault N (W)",             sys = "Halibut",        kin = "normal",                   dip = "NE",  dir = "SE2NW", hier = "principal", bb = TRUE),
  list(fid =  83, name = "Halibut Fault N (E)",             sys = "Halibut",        kin = "normal",                   dip = "N",   dir = "E2W",   hier = "principal", bb = TRUE),
  list(fid =  84, name = "Halibut Fault S",                 sys = "Halibut",        kin = "normal",                   dip = "S",   dir = "W2E",   hier = "principal", bb = TRUE),
  list(fid =  71, name = "Banff Fault",                     sys = "Banff",          kin = "normal",                   dip = "N",   dir = "E2W",   hier = "principal", bb = TRUE),
  list(fid =  97, name = "Peterhead Ridge N Fault",         sys = "Banff-Buchan",   kin = "normal",                   dip = "N",   dir = "E2W",   hier = "principal", bb = TRUE),
  list(fid = 250, name = "Afforsk / Turriff Basin Fault",   sys = "Turriff",        kin = "normal",                   dip = "E",   dir = "S2N",   hier = "principal", bb = TRUE)
)
p201_fids <- sapply(bgs201_principal, `[[`, "fid")

bgs201_princ_sf <- do.call(rbind, lapply(bgs201_principal, function(sp) {
  row <- f201[f201$FID == sp$fid, ]
  if (nrow(row) == 0) stop("Missing FID in f201: ", sp$fid)
  g   <- orient_line(st_geometry(row)[[1]], sp$dir)
  st_sf(
    fault_name     = sp$name,
    fault_system   = sp$sys,
    kinematics     = sp$kin,
    dip_dir        = sp$dip,
    tick_side      = ifelse(sp$kin == "normal", "right", NA_character_),
    hierarchy      = sp$hier,
    basin_bounding = sp$bb,
    len_km         = round(row$len_km[1], 2),
    source_group   = "BGS_21CXRM",
    dataset_layer  = "BGS_21CXRM_201_DevCarb_Faults",
    evidence_type  = "official_offshore_seismic",
    source         = "BGS 21CXRM MapServer [201]/[149] (Arsenikos et al., 2016 CR16033; OGL v3.0)",
    geometry       = st_sfc(g, crs = 4326)
  )
}))

ggf_wbf_link <- st_sf(
  fault_name     = "GGF-WBF nearshore linkage (inferred)",
  fault_system   = "GGFZ",
  kinematics     = "sinistral_transtensional",
  dip_dir        = "SE",
  tick_side      = NA_character_,
  hierarchy      = "inferred_link",
  basin_bounding = TRUE,
  len_km         = 25.8,
  source_group   = "Literature",
  dataset_layer  = "Tamas2023_Fig1a_GGF_WBF_Link",
  evidence_type  = "inferred_nearshore_link",
  source         = "Inferred nearshore linkage across seismic gap (Watts et al., 2007; Tamas et al., 2023 Fig. 1a)",
  geometry       = st_sfc(st_linestring(matrix(c(-2.992, 58.455, -2.82, 58.53, -2.650, 58.601), ncol = 2, byrow = TRUE)), crs = 4326)
)

bgs201_sec_sf <- f201 %>%
  filter(!(FID %in% p201_fids)) %>%
  mutate(
    fault_name     = ifelse(trimws(Fault_Name) != "" & trimws(Fault_Name) != "000", trimws(Fault_Name), paste0("BGS 21CXRM Seismic Fault (FID ", FID, ")")),
    fault_system   = "Moray Firth / Orcadian Seismic",
    kinematics     = "seismic_fault_undifferentiated",
    dip_dir        = ifelse(trimws(Throw) != "", trimws(Throw), NA_character_),
    tick_side      = NA_character_,
    hierarchy      = "seismic_secondary",
    basin_bounding = FALSE,
    len_km         = round(len_km, 2),
    source_group   = "BGS_21CXRM",
    dataset_layer  = "BGS_21CXRM_201_DevCarb_Faults",
    evidence_type  = "official_offshore_seismic",
    source         = "BGS 21CXRM MapServer [201]/[149] (Arsenikos et al., 2016 CR16033; OGL v3.0)"
  ) %>%
  select(fault_name, fault_system, kinematics, dip_dir, tick_side, hierarchy, basin_bounding, len_km, source_group, dataset_layer, evidence_type, source)

esp_wbf_sf <- do.call(rbind, lapply(seq_len(nrow(f_esp)), function(i) {
  is_wbf <- f_esp$uid[i] == 2
  g <- orient_line(st_geometry(f_esp[i, ])[[1]], "SW2NE")
  st_sf(
    fault_name     = ifelse(is_wbf, "Walls Boundary Fault", paste0("NSTA ESP Devonian Fault #", f_esp$uid[i])),
    fault_system   = ifelse(is_wbf, "GGFZ", "East Shetland Platform"),
    kinematics     = ifelse(is_wbf, "sinistral_transtensional", "seismic_fault_undifferentiated"),
    dip_dir        = ifelse(is_wbf, "ESE", NA_character_),
    tick_side      = NA_character_,
    hierarchy      = ifelse(is_wbf, "principal", "seismic_secondary"),
    basin_bounding = is_wbf,
    len_km         = round(f_esp$len_km[i], 2),
    source_group   = "NSTA_NNS_ESP",
    dataset_layer  = "NSTA_NNS_ESP_13_Fault_lines_Devonian",
    evidence_type  = "official_offshore_seismic",
    source         = "NSTA / Lloyd's Register UKCS NNS & ESP Devonian Faults (OGL v3.0)",
    geometry       = st_sfc(g, crs = 4326)
  )
}))

# Official NSTA CNS_MF NE Dutch Bank Devonian seismic faults (east of East Orkney Basin, outside BGS 21CXRM [201])
f_cns_flts <- rd84(file.path(zbase, "CNS_MF/_13_Fault_lines_Devonian.shp"), vp_bb, "LINESTRING") %>%
  mutate(cid = row_number(), len_km = round(as.numeric(st_length(st_transform(., 27700))) / 1000, 2))
ne_cns_bb  <- st_bbox(c(xmin = -1.15, ymin = 58.74, xmax = -0.10, ymax = 59.80), crs = 4326)
cns_ne_raw <- suppressWarnings(st_crop(f_cns_flts, ne_cns_bb)) %>% filter(len_km >= 10)
cns_ne_sf  <- if (nrow(cns_ne_raw) > 0) {
  cns_ne_raw %>%
    mutate(
      fault_name     = paste0("NSTA Dutch Bank Devonian Fault #", cid),
      fault_system   = "Dutch Bank / East Orkney",
      kinematics     = "seismic_fault_undifferentiated",
      dip_dir        = NA_character_,
      tick_side      = NA_character_,
      hierarchy      = "seismic_secondary",
      basin_bounding = FALSE,
      source_group   = "NSTA_CNS_MF",
      dataset_layer  = "NSTA_CNS_MF_13_Fault_lines_Devonian",
      evidence_type  = "official_offshore_seismic",
      source         = "NSTA / Lloyd's Register UKCS CNS & MF Devonian Faults (OGL v3.0)"
    ) %>%
    select(fault_name, fault_system, kinematics, dip_dir, tick_side, hierarchy, basin_bounding, len_km, source_group, dataset_layer, evidence_type, source)
} else NULL
if (!is.null(cns_ne_sf)) esp_wbf_sf <- rbind(esp_wbf_sf, cns_ne_sf)

dig_dir <- file.path(out_dir, "digitised_literature")
bird_flts_raw <- rd84(file.path(dig_dir, "bird2014_devonian_faults_wgs84.geojson"), vp_bb, "LINESTRING") %>%
  mutate(len_km = round(as.numeric(st_length(st_transform(., 27700))) / 1000, 2))
bird_flts_sf <- bird_flts_raw %>%
  mutate(
    hierarchy      = ifelse(age_phase == "Permo_Triassic", "post_devonian_reactivated", "principal"),
    basin_bounding = TRUE,
    source_group   = "Bird2014_Georef",
    dataset_layer  = "Bird2014_Figs4_12_5_6_and_Bird2015_Fig1",
    evidence_type  = "georeferenced_seismic_mapping"
  ) %>%
  select(fault_name, fault_system, kinematics, dip_dir, tick_side, hierarchy, basin_bounding, len_km, source_group, dataset_layer, evidence_type, source)

wos_sf <- do.call(rbind, lapply(seq_len(nrow(f_wos)), function(i) {
  u_id <- f_wos$uid[i]
  is_f5 <- (u_id == 1)
  g <- orient_line(st_geometry(f_wos[i, ])[[1]], if (is_f5) "N2S" else "S2N")
  st_sf(
    fault_name     = paste0("NSTA WoS Regional Fault #", u_id),
    fault_system   = "West Orkney Basin (NSTA 1:1M)",
    kinematics     = "normal",
    dip_dir        = if (is_f5) "WNW" else "ESE",
    tick_side      = "right",
    hierarchy      = "seismic_secondary",
    basin_bounding = FALSE,
    len_km         = round(f_wos$len_km[i], 2),
    source_group   = "NSTA_WoS",
    dataset_layer  = "NSTA_WoS_13_Fault_lines_Devonian",
    evidence_type  = "official_offshore_seismic",
    source         = "NSTA / Lloyd's Register UKCS WoS Devonian Faults (OGL v3.0)",
    geometry       = st_sfc(g, crs = 4326)
  )
}))
wos_sf <- rbind(bird_flts_sf, wos_sf)

ork_bb <- st_bbox(c(xmin = -4.2, xmax = -2.2, ymin = 58.15, ymax = 59.45), crs = 4326)
flt_ork_all <- st_crop(bgs_flt, ork_bb) %>%
  st_cast("LINESTRING", warn = FALSE) %>%
  mutate(oid = row_number(), len_km = as.numeric(st_length(st_transform(., 27700))) / 1000)

ork_named_specs <- list(
  list(oid = 15, name = "Brough Fault (BBRF)",          dir = "S2N", dip = "E"),
  list(oid = 42, name = "Brims-Risa Fault (BBRF)",      dir = "S2N", dip = "E"),
  list(oid = 34, name = "East Scapa Fault (N)",         dir = "S2N", dip = "E"),
  list(oid = 39, name = "East Scapa Fault (S)",         dir = "S2N", dip = "E"),
  list(oid = 37, name = "North Scapa Fault (W)",        dir = "W2E", dip = "S"),
  list(oid = 38, name = "North Scapa Fault (E)",        dir = "W2E", dip = "S"),
  list(oid = 27, name = "West Mainland-Rousay Fault",   dir = "S2N", dip = "E"),
  list(oid = 26, name = "Birsay-West Mainland Fault",   dir = "S2N", dip = "E"),
  list(oid = 25, name = "Yesnaby-Birsay Fault",         dir = "S2N", dip = "E"),
  list(oid = 29, name = "Eday Fault (S)",               dir = "S2N", dip = "E"),
  list(oid = 30, name = "Eday Fault (N)",               dir = "S2N", dip = "E"),
  list(oid = 14, name = "Bridge of Forss Fault",        dir = "S2N", dip = "E"),
  list(oid =  2, name = "Strathy Fault (N)",            dir = "S2N", dip = "E"),
  list(oid = 10, name = "Strathy Fault (S)",            dir = "S2N", dip = "E"),
  list(oid =  3, name = "Caithness N-S Fault",          dir = "S2N", dip = "E"),
  list(oid = 21, name = "Halkirk-Caithness Fault",      dir = "SE2NW", dip = "NE")
)
ork_named_sf <- do.call(rbind, lapply(ork_named_specs, function(sp) {
  row <- flt_ork_all[sp$oid, ]
  g   <- orient_line(st_geometry(row)[[1]], sp$dir)
  st_sf(
    fault_name     = sp$name,
    fault_system   = "Orkney-Caithness Onshore",
    kinematics     = "normal",
    dip_dir        = sp$dip,
    tick_side      = "right",
    hierarchy      = "onshore_devonian",
    basin_bounding = TRUE,
    len_km         = round(row$len_km[1], 2),
    source_group   = "BGS_DiGMapGB_625",
    dataset_layer  = "BGS_DiGMapGB_625_Faults",
    evidence_type  = "official_onshore_mapping",
    source         = "BGS DiGMapGB-625 Faults (OGL v3.0); Devonian E-dip on BBRF per Utley (2020), Utley et al. (2023 JSG), Dichiarante (2017) & Seranne (1992)",
    geometry       = st_sfc(g, crs = 4326)
  )
}))

bbrf_pf_raw <- rd84(file.path(dig_dir, "utley2023_bbrf_pentland_firth_wgs84.geojson"), vp_bb, "LINESTRING") %>%
  mutate(len_km = round(as.numeric(st_length(st_transform(., 27700))) / 1000, 2))
bbrf_pf_sf <- bbrf_pf_raw %>%
  mutate(
    hierarchy      = "onshore_devonian",
    basin_bounding = TRUE,
    source_group   = "Utley2023_Georef",
    dataset_layer  = "Utley2023_JSG_Fig12_MBES_PentlandFirth",
    evidence_type  = "georeferenced_mbes_mapping"
  ) %>%
  select(fault_name, fault_system, kinematics, dip_dir, tick_side, hierarchy, basin_bounding, len_km, source_group, dataset_layer, evidence_type, source)
ork_named_sf <- rbind(ork_named_sf, bbrf_pf_sf)

# Leather (2021, SJG 57, Figs. 1, 16): Northern continuation of East Scapa Fault from Kirkwall Bay via Egilsay into Westray
esf_westray_sf <- st_sf(
  fault_name     = "East Scapa Fault (Egilsay-Westray ext.)",
  fault_system   = "Orkney-Caithness Onshore",
  kinematics     = "normal",
  dip_dir        = "E",
  tick_side      = "right",
  hierarchy      = "onshore_devonian",
  basin_bounding = TRUE,
  len_km         = 33.2,
  source_group   = "Leather2021_Georef",
  dataset_layer  = "Leather2021_SJG57_Fig1_Westray",
  evidence_type  = "published_geological_mapping",
  source         = "Leather (2021, SJG 57, Figs. 1 & 16) & Speed (1999, PhD thesis, Figs. 6-6 & 6-9): syndepositional E-dipping East Scapa Fault continuing N via Egilsay into Westray transfer zone",
  geometry       = st_sfc(st_linestring(matrix(c(
    -2.9412, 59.0077,
    -2.9380, 59.0800,
    -2.9320, 59.1550,
    -2.9260, 59.2300,
    -2.9350, 59.3050
  ), ncol = 2, byrow = TRUE)), crs = 4326)
)
ork_named_sf <- rbind(ork_named_sf, esf_westray_sf)

ork_named_buf <- st_union(st_buffer(st_transform(ork_named_sf, 27700), 500))
bgs201_onshore_buf <- st_union(st_buffer(st_transform(bgs201_princ_sf %>% filter(fault_system %in% c("GGFZ", "Helmsdale")), 27700), 1500))
excl_buf <- st_union(ork_named_buf, bgs201_onshore_buf)

bgs625_other_all <- st_crop(bgs_flt, vp_bb) %>%
  st_cast("LINESTRING", warn = FALSE) %>%
  mutate(len_km = as.numeric(st_length(st_transform(., 27700))) / 1000) %>%
  filter(len_km >= 5)

keep_625 <- sapply(seq_len(nrow(bgs625_other_all)), function(i) {
  g <- st_transform(st_geometry(bgs625_other_all[i, ]), 27700)
  inter <- suppressWarnings(st_intersection(g, excl_buf))
  if (length(inter) == 0) return(TRUE)
  (as.numeric(sum(st_length(inter))) / as.numeric(st_length(g))) < 0.65
})
bgs625_other_sf <- bgs625_other_all[keep_625, ] %>%
  mutate(
    fault_name     = ifelse(Fault_type == "Thrust Fault", "Moine / Caledonian Thrust", "Onshore Bedrock Fault (BGS 625k)"),
    fault_system   = ifelse(Fault_type == "Thrust Fault", "Moine Thrust Zone", "BGS 625k Onshore"),
    kinematics     = ifelse(Fault_type == "Thrust Fault", "thrust", "fault_at_rockhead"),
    dip_dir        = NA_character_,
    tick_side      = NA_character_,
    hierarchy      = ifelse(len_km >= 15, "onshore_major", "onshore_minor"),
    basin_bounding = FALSE,
    len_km         = round(len_km, 2),
    source_group   = "BGS_DiGMapGB_625",
    dataset_layer  = "BGS_DiGMapGB_625_Faults",
    evidence_type  = "official_onshore_mapping",
    source         = "BGS DiGMapGB-625 Faults (1:625,000; Open Government Licence v3.0)"
  ) %>%
  select(fault_name, fault_system, kinematics, dip_dir, tick_side, hierarchy, basin_bounding, len_km, source_group, dataset_layer, evidence_type, source)

devonian_faults <- rbind(bgs201_princ_sf, ggf_wbf_link, esp_wbf_sf, wos_sf, ork_named_sf, bgs201_sec_sf, bgs625_other_sf)
is_onsh_flt <- devonian_faults$source_group == "BGS_DiGMapGB_625"
is_bird_flt <- devonian_faults$source_group == "Bird2014_Georef"
devonian_faults[is_onsh_flt, ]  <- smooth_geol_line_sf(devonian_faults[is_onsh_flt, ],  step_m = 4500, simp_m = 380, n_iter = 3L)
devonian_faults[is_bird_flt, ]  <- smooth_geol_line_sf(devonian_faults[is_bird_flt, ],  step_m = 3200, simp_m = 160, n_iter = 2L)
devonian_faults[!is_onsh_flt & !is_bird_flt, ] <- smooth_geol_line_sf(devonian_faults[!is_onsh_flt & !is_bird_flt, ], step_m = 7500, simp_m = 550, n_iter = 3L)

# ==============================================================================
# LAYER 3: structural_elements.geojson
# Adds official NSTA NNS_ESP West Fladen High ridge (east of WBF) so SI Panel A
# (Structure) and SI Panel B / Main Panel C (Facies) match 1:1 in the NE!
# ==============================================================================
land_union <- st_geometry(bgs_coast_scot)
esp_fac_raw <- rd84(file.path(zbase, "NNS_ESP/_13_Devonian_Dep_Facies.shp"), vp_pad_bb, "POLYGON")

b203_raw <- rd84(file.path(bgs_o, "203_summary_basins.geojson"), vp_pad_bb, "POLYGON")
b203 <- smooth_geol_poly_sf(b203_raw, step_m = 5600, simp_m = 550, n_iter = 3L) %>%
  st_crop(vp_bb) %>%
  mutate(
    name          = ifelse(lname == "Deep Basins", "Offshore Deep Basin (BGS 21CXRM)", "Offshore Basin (BGS 21CXRM)"),
    element_type  = ifelse(lname == "Deep Basins", "deep_basin", "basin"),
    source_group  = "BGS_21CXRM",
    dataset_layer = "BGS_21CXRM_203_Basins",
    evidence_type = "official_offshore_seismic",
    source        = "BGS 21CXRM MapServer [203] (Arsenikos et al., 2016 CR16033 Fig. 15; OGL v3.0)"
  ) %>%
  select(name, element_type, source_group, dataset_layer, evidence_type, source)

b204 <- rd84(file.path(bgs_o, "204_summary_terraces_shelves.geojson"), vp_pad_bb, "POLYGON") %>%
  smooth_geol_poly_sf(step_m = 5600, simp_m = 550, n_iter = 3L) %>%
  st_crop(vp_bb) %>%
  mutate(
    name          = "Offshore Terrace / Shelf (BGS 21CXRM)",
    element_type  = "terrace",
    source_group  = "BGS_21CXRM",
    dataset_layer = "BGS_21CXRM_204_Terraces",
    evidence_type = "official_offshore_seismic",
    source        = "BGS 21CXRM MapServer [204] (Arsenikos et al., 2016 CR16033 Fig. 15; OGL v3.0)"
  ) %>%
  select(name, element_type, source_group, dataset_layer, evidence_type, source)

b205_off <- rd84(file.path(bgs_o, "205_summary_highs.geojson"), vp_pad_bb, "POLYGON") %>%
  smooth_geol_poly_sf(step_m = 5600, simp_m = 550, n_iter = 3L) %>%
  st_crop(vp_bb)
b205_off <- suppressWarnings(st_difference(b205_off, land_union))
b205_off <- suppressWarnings(st_collection_extract(st_make_valid(b205_off), "POLYGON"))
b205_off <- b205_off %>%
  mutate(
    name          = "Offshore High / Ridge (BGS 21CXRM)",
    element_type  = "high",
    source_group  = "BGS_21CXRM",
    dataset_layer = "BGS_21CXRM_205_Highs",
    evidence_type = "official_offshore_seismic",
    source        = "BGS 21CXRM MapServer [205] (Arsenikos et al., 2016 CR16033 Fig. 15; OGL v3.0)"
  ) %>%
  select(name, element_type, source_group, dataset_layer, evidence_type, source)

# Official NSTA NNS_ESP West Fladen High ridge (east of WBF, north of East Orkney Basin)
wfh_nns_sm <- esp_fac_raw %>%
  filter(grepl("erosion", dep_facies, ignore.case = TRUE)) %>%
  smooth_geol_poly_sf(step_m = 6800, simp_m = 700, n_iter = 3L) %>%
  st_crop(vp_bb)
wfh_nns_sf <- wfh_nns_sm %>%
  mutate(
    name          = "West Fladen High (NSTA NNS_ESP)",
    element_type  = "high",
    source_group  = "NSTA_NNS_ESP",
    dataset_layer = "NSTA_NNS_ESP_13_Devonian_Dep_Facies",
    evidence_type = "official_offshore_seismic",
    source        = "NSTA / Lloyd's Register UKCS NNS & ESP Devonian Dep_Facies (Non-marine deposition and erosion; OGL v3.0)"
  ) %>%
  select(name, element_type, source_group, dataset_layer, evidence_type, source)

b202_off <- rd84(file.path(bgs_o, "202_summary_intrusions.geojson"), vp_pad_bb, "POLYGON") %>%
  smooth_geol_poly_sf(step_m = 5600, simp_m = 550, n_iter = 3L) %>%
  st_crop(vp_bb)
b202_off <- suppressWarnings(st_difference(b202_off, land_union))
b202_off <- suppressWarnings(st_collection_extract(st_make_valid(b202_off), "POLYGON"))
b202_off <- b202_off %>%
  mutate(
    name          = "Offshore Granite Intrusion (BGS 21CXRM)",
    element_type  = "intrusion",
    source_group  = "BGS_21CXRM",
    dataset_layer = "BGS_21CXRM_202_Intrusions",
    evidence_type = "official_offshore_seismic",
    source        = "BGS 21CXRM MapServer [202] (Arsenikos et al., 2016 CR16033; OGL v3.0)"
  ) %>%
  select(name, element_type, source_group, dataset_layer, evidence_type, source)

pg264_pre <- rd84(file.path(bgs_o, "264_palaeo_eifelian_givetian_polygons.geojson"), vp_pad_bb, "POLYGON")
bgs_lac_pre <- st_make_valid(st_union(pg264_pre %>% filter(Key == "Cyclic lacustrine lithofacies")))
wos_fac <- rd84(file.path(zbase, "WoS/_13_Devonian_Dep_Facies.shp"), vp_pad_bb, "POLYGON")
wob_poly_raw <- wos_fac %>% filter(grepl("Alluvial fan", dep_facies, ignore.case = TRUE)) %>% st_union() %>% st_make_valid()
wob_mask <- st_as_sfc(st_bbox(c(xmin = -5.15, ymin = 58.55, xmax = -2.50, ymax = 60.05), crs = 4326))
wob_geom <- suppressWarnings(st_difference(st_intersection(wob_poly_raw, wob_mask), st_union(land_union, bgs_lac_pre)))
wob_geom <- suppressWarnings(st_collection_extract(st_make_valid(wob_geom), "POLYGON"))

bird_shoal_orig <- rd84(file.path(dig_dir, "bird2014_shoal_high_lobes_wgs84.geojson"), vp_pad_bb, "POLYGON")
# Align Shoal High N cleanly between curved F5 (west) and curved F6 (east) per Bird et al. (2015 Fig. 1) & 2026 BGS OR/26/003 Fig. 13!
shoal_n_refined <- mk_poly(chaikin_poly(matrix(c(
  -3.42, 59.82,  -3.24, 59.82,  -3.28, 59.68,  -3.36, 59.56,  -3.45, 59.46,
  -3.52, 59.36,  -3.56, 59.26,  -3.61, 59.17,  -3.66, 59.14,  -3.71, 59.19,
  -3.72, 59.27,  -3.66, 59.34,  -3.60, 59.43,  -3.55, 59.54,  -3.50, 59.66
), ncol = 2, byrow = TRUE), 2))
bird_shoal_raw <- bird_shoal_orig
st_geometry(bird_shoal_raw)[bird_shoal_raw$unit_code == "SHOAL_HIGH_N"] <- st_sfc(shoal_n_refined, crs = 4326)
bird_shoal_raw$source[bird_shoal_raw$unit_code == "SHOAL_HIGH_N"] <-
  "Bird (2014 Fig. 5-6), Bird et al. (2015 Fig. 1) & 2026 BGS 1:10k seabed Lewisian/Wester Ross outcrop (BGS OR/26/003 Fig. 13, RMS 0.04 km)"

bird_lakes_raw <- rd84(file.path(dig_dir, "bird2014_wob_lacustrine_subbasins_wgs84.geojson"), vp_pad_bb, "POLYGON")
bird_upl_raw   <- rd84(file.path(dig_dir, "bird2014_non_ors_western_upland_wgs84.geojson"), vp_pad_bb, "POLYGON")
bird_fans_raw  <- rd84(file.path(dig_dir, "bird2014_unitA_proximal_fans_wgs84.geojson"), vp_pad_bb, "POLYGON")
bird_pcurr_raw <- rd84(file.path(dig_dir, "bird2014_astin1990_palaeocurrents_wgs84.geojson"), vp_bb, "LINESTRING")

wob_upl_pad_box <- st_sfc(mk_poly(matrix(c(-5.25, 58.65, -4.75, 58.65, -4.75, 60.15, -5.25, 60.15), ncol = 2, byrow = TRUE)), crs = 4326)
wob_upl_top_box <- st_sfc(mk_poly(matrix(c(-5.25, 59.72, -3.50, 59.72, -3.50, 60.15, -5.25, 60.15), ncol = 2, byrow = TRUE)), crs = 4326)

bird_shoal_sm <- smooth_geol_poly_sf(bird_shoal_raw, step_m = 5600, simp_m = 550, n_iter = 3L)
bird_lakes_sm <- smooth_geol_poly_sf(bird_lakes_raw, step_m = 5600, simp_m = 550, n_iter = 3L)

shoal_horst_geom <- st_make_valid(st_union(st_geometry(bird_shoal_sm)))
shoal_horst_sf <- bird_shoal_sm %>%
  st_crop(vp_bb) %>%
  mutate(
    name          = unit_name,
    element_type  = "high",
    source_group  = "Bird2014_Georef",
    dataset_layer = "Bird2014_Fig5_6_Shoal_High_Lobes",
    evidence_type = "georeferenced_seismic_mapping"
  ) %>%
  select(name, element_type, source_group, dataset_layer, evidence_type, source)

wob_deep_sf <- bird_lakes_sm %>%
  st_crop(vp_bb) %>%
  mutate(
    name          = unit_name,
    element_type  = "deep_basin",
    source_group  = "Bird2014_Georef",
    dataset_layer = "Bird2014_Fig4_12_LLM_ORS_Depocentres",
    evidence_type = "georeferenced_seismic_mapping"
  ) %>%
  select(name, element_type, source_group, dataset_layer, evidence_type, source)

wob_geom_sm <- st_transform(smooth_geol_poly_m(st_transform(wob_geom, 27700), step_m = 5600, simp_m = 550, n_iter = 3L), 4326)
wob_geom_sm <- suppressWarnings(st_difference(wob_geom_sm, st_union(land_union, shoal_horst_geom)))
wob_geom_sm <- suppressWarnings(st_collection_extract(st_make_valid(st_crop(wob_geom_sm, vp_bb)), "POLYGON"))
wob_sf <- st_sf(
  name          = "West Orkney Basin (composite Devonian + Permo-Triassic; NSTA WoS)",
  element_type  = "wob_basin",
  source_group  = "NSTA_WoS",
  dataset_layer = "NSTA_WoS_13_Devonian_Dep_Facies",
  evidence_type = "official_offshore_seismic",
  source        = "NSTA / Lloyd's Register UKCS West of Shetlands Devonian Dep_Facies (OGL v3.0)",
  geometry      = st_sfc(st_union(wob_geom_sm), crs = 4326)
)

strom_sf <- st_sf(
  name          = "Stromness-Yesnaby Basement Inlier (BGS 625k)",
  element_type  = "onshore_inlier",
  source_group  = "BGS_DiGMapGB_625",
  dataset_layer = "BGS_DiGMapGB_625_Bedrock_UIAZ_FELSR",
  evidence_type = "official_onshore_mapping",
  source        = "BGS DiGMapGB-625 (UIAZ-FELSR; OGL v3.0)",
  geometry      = st_sfc(stromness_inlier, crs = 4326)
)

structural_elements <- rbind(b204, b205_off, wfh_nns_sf, shoal_horst_sf, b203, wob_deep_sf, b202_off, wob_sf, strom_sf)

# ==============================================================================
# LAYER 4: orcadian_facies_domains.geojson (v26 — DATA-VERIFIED WALTHER'S-LAW MODEL)
# ==============================================================================
pg264   <- rd84(file.path(bgs_o, "264_palaeo_eifelian_givetian_polygons.geojson"), vp_pad_bb, "POLYGON")
cns_fac <- rd84(file.path(zbase, "CNS_MF/_13_Devonian_Dep_Facies.shp"), vp_pad_bb, "POLYGON")

to_m <- function(g) st_make_valid(st_transform(g, 27700))
u_m  <- function(sf_obj) {
  if (nrow(sf_obj) == 0) return(st_sfc(crs = 27700))
  st_make_valid(st_union(to_m(st_geometry(sf_obj))))
}
sdiff <- function(a, b) {
  if (length(a) == 0 || st_is_empty(a)) return(st_sfc(crs = 27700))
  if (length(b) == 0 || st_is_empty(b)) return(a)
  res <- suppressWarnings(st_difference(st_make_valid(a), st_make_valid(b)))
  if (length(res) == 0) return(st_sfc(crs = 27700))
  res <- suppressWarnings(st_collection_extract(st_make_valid(res), "POLYGON"))
  if (length(res) == 0) return(st_sfc(crs = 27700))
  st_make_valid(st_union(res))
}
sint <- function(a, b) {
  if (length(a) == 0 || st_is_empty(a) || length(b) == 0 || st_is_empty(b)) return(st_sfc(crs = 27700))
  res <- suppressWarnings(st_intersection(st_make_valid(a), st_make_valid(b)))
  if (length(res) == 0) return(st_sfc(crs = 27700))
  res <- suppressWarnings(st_collection_extract(st_make_valid(res), "POLYGON"))
  if (length(res) == 0) return(st_sfc(crs = 27700))
  st_make_valid(st_union(res))
}
sunion <- function(...) {
  gs <- list(...)
  gs <- gs[sapply(gs, function(x) length(x) > 0 && !all(st_is_empty(x)))]
  if (!length(gs)) return(st_sfc(crs = 27700))
  res <- gs[[1]]
  if (length(gs) > 1) {
    for (k in 2:length(gs)) res <- suppressWarnings(st_make_valid(st_union(res, gs[[k]])))
  }
  res <- suppressWarnings(st_collection_extract(st_make_valid(res), "POLYGON"))
  st_make_valid(st_union(res))
}

vp_m     <- to_m(st_as_sfc(vp_bb))
vp_pad_m <- to_m(st_as_sfc(vp_pad_bb))
sm_p     <- function(g) smooth_geol_poly_m(g, step_m = 6800, simp_m = 800, n_iter = 3L)
sm_p_bg  <- function(g) smooth_geol_poly_m(g, step_m = 9000, simp_m = 1100, n_iter = 3L)

# Extract & uniformly smooth ALL raw BGS [264] + NSTA NNS_ESP components in OSGB metres
g_unk264_m  <- sm_p(u_m(pg264 %>% filter(Key == "Not proved in wells- presence/absence unknown")))
g_lacs264_m <- sm_p(u_m(pg264 %>% filter(Key == "Cyclic lacustrine lithofacies- Inferred from seismic (no well constraint)")))
g_upls264_m <- sm_p_bg(u_m(pg264 %>% filter(Key == "Upland and emergent areas - Inferred from seismic (no well constraint)")))
g_lac264_m  <- sm_p(u_m(pg264 %>% filter(Key == "Cyclic lacustrine lithofacies")))
g_pln264_m  <- sm_p(u_m(pg264 %>% filter(Key == "Sandstone and conglomerate lithofacies")))
g_fan264_m  <- sm_p_bg(u_m(pg264 %>% filter(Key == "Alluvial fan conglomerate and sandstone lithofacies")))
g_upl264_m  <- sm_p_bg(u_m(pg264 %>% filter(Key == "Upland and emergent areas")))
g_strom_m   <- to_m(st_sfc(stromness_inlier, crs = 4326))

# Official NSTA NNS_ESP West Fladen High ridge (east of WBF, north of East Orkney Basin)
g_wfh_nns_m <- sm_p(u_m(esp_fac_raw %>% filter(grepl("erosion", dep_facies, ignore.case = TRUE))))
g_lac_nns_m <- sm_p(u_m(esp_fac_raw %>% filter(grepl("Lacustrine", dep_facies, ignore.case = TRUE))))

# ==============================================================================
# FAULT-BLOCK COUPLING HELPER (Gawthorpe & Leeder 2000; half-graben architecture)
# Every oriented normal fault in devonian_faults has:
#   right side (hw) = downthrown hanging wall (direction of normal-fault ticks)
#   left  side (fw) = upthrown footwall block
# Builds an exact, smooth half-plane polygon strictly on the hw or fw side!
# ==============================================================================
flts_27700 <- st_transform(devonian_faults, 27700)
fault_halfplane_m <- function(fname, width_m = 25000, side = c("hw", "fw"),
                              extend_m = 5000, extend_start_m = extend_m, extend_end_m = extend_m) {
  side <- match.arg(side)
  row <- flts_27700[flts_27700$fault_name == fname, ]
  if (nrow(row) == 0) stop("Missing fault in devonian_faults: ", fname)
  co <- st_coordinates(st_geometry(row)[[1]])[, 1:2, drop = FALSE]
  n  <- nrow(co)
  # Optional arc-length trim from start or end (negative values model half-graben fault-tip relay ramps!)
  if (n >= 2) {
    ds  <- c(0, cumsum(sqrt(diff(co[, 1])^2 + diff(co[, 2])^2)))
    tot <- ds[n]
    if (extend_start_m < 0 && tot > abs(extend_start_m) + 1500) {
      keep <- which(ds >= abs(extend_start_m))
      co <- co[keep, , drop = FALSE]; n <- nrow(co)
      ds <- c(0, cumsum(sqrt(diff(co[, 1])^2 + diff(co[, 2])^2))); tot <- ds[n]
    }
    if (extend_end_m < 0 && tot > abs(extend_end_m) + 1500) {
      keep <- which(ds <= (tot - abs(extend_end_m)))
      co <- co[keep, , drop = FALSE]; n <- nrow(co)
    }
  }
  if (n >= 2) {
    if (extend_start_m > 0) {
      u0 <- co[1, ] - co[2, ]; u0 <- u0 / sqrt(sum(u0^2))
      co <- rbind(co[1, ] + u0 * extend_start_m, co); n <- nrow(co)
    }
    if (extend_end_m > 0) {
      u1 <- co[n, ] - co[n - 1, ]; u1 <- u1 / sqrt(sum(u1^2))
      co <- rbind(co, co[n, ] + u1 * extend_end_m); n <- nrow(co)
    }
  }
  # Compute smoothed unit normals at each vertex
  tang <- matrix(0, n, 2)
  tang[1, ] <- co[2, ] - co[1, ]
  tang[n, ] <- co[n, ] - co[n - 1, ]
  if (n > 2) tang[2:(n - 1), ] <- co[3:n, ] - co[1:(n - 2), ]
  tlen <- sqrt(tang[, 1]^2 + tang[, 2]^2)
  tlen[tlen == 0] <- 1
  ux <- tang[, 1] / tlen; uy <- tang[, 2] / tlen
  # Right normal (hanging wall) = (uy, -ux); Left normal (footwall) = (-uy, ux)
  sgn <- if (side == "hw") 1 else -1
  nx <- sgn * uy; ny <- -sgn * ux
  off <- cbind(co[, 1] + nx * width_m, co[, 2] + ny * width_m)
  ring <- rbind(co, off[n:1, , drop = FALSE], co[1, , drop = FALSE])
  g <- suppressWarnings(st_make_valid(st_buffer(st_sfc(st_polygon(list(ring)), crs = 27700), 0)))
  suppressWarnings(st_collection_extract(g, "POLYGON")) |> st_union()
}

# ==============================================================================
# v43 STRUCTURAL COUPLING FOR WEST FLADEN HIGH?, CAITHNESS RIDGE? & WICK FAULT
#   1. West Fladen High?: Combines BGS [264] WFH arch + NSTA NNS_ESP WFH trunk,
#      fills NSTA's artificial (-2.00 W, 59.00 N) UKCS Quadrant block step cleanly
#      down to East Orkney Basin NW Fault, fillets the NE inner bend (5.5 km closing)
#      so ZERO 90-deg angles remain anywhere, and sets the ridge core 1.75 km back onto
#      its footwall from WBF, EOB NW & EOB NE Faults so its 1.70 km marginal sandstone
#      apron terminates DEAD ON the bounding faults (zero facies crossing faults!).
#   2. Caithness Ridge?: Single continuous horst ridge from official BGS [205] + W BGS [264]
#      strictly between Wick Fault (south) and Caithness Ridge N Fault (north), set back
#      1.75 km from Wick Fault & 1.65 km from F10 (no detached eastern blob, no split in
#      two, and zero sandstone crossing south of Wick Fault!).
#   3. Wick Fault barrier: Enforces Wick Fault (+ eastward structural trend) as a clean
#      boundary so neither marginal sandstone nor seismic/non-seismic fills cross Wick Fault!
# ==============================================================================
wick_hw_m      <- fault_halfplane_m("Wick Fault",                 32000, "hw", extend_start_m = 6000, extend_end_m = 6000)
wick_hw_east_m <- fault_halfplane_m("Wick Fault",                 55000, "hw", extend_start_m = 6000, extend_end_m = 60000)
crn_hw_full_m  <- fault_halfplane_m("Caithness Ridge N Fault",    28000, "hw", extend_start_m = 6000, extend_end_m = 8000)
wbf_nw_fw_m    <- fault_halfplane_m("Walls Boundary Fault",       24000, "fw", extend_m = 4000)
wbfs_nw_fw_m   <- fault_halfplane_m("Walls Boundary Fault (S)",   24000, "fw", extend_m = 4000)

# Continuous East Orkney Basin hanging-wall wedge strictly NORTH of Caithness Ridge (south edge at 58.80 N,
# NEVER touching Caithness Ridge!) bounded on NW/NE by actual curved F11 + F12 fault traces!
f11_co <- st_coordinates(flts_27700[flts_27700$fault_name == "East Orkney Basin NW Fault", ])[, 1:2, drop = FALSE]
f12_co <- st_coordinates(flts_27700[flts_27700$fault_name == "East Orkney Basin NE Fault", ])[, 1:2, drop = FALSE]
u11_sw <- f11_co[1, ] - f11_co[2, ]; u11_sw <- u11_sw / sqrt(sum(u11_sw^2))
u12_se <- f12_co[nrow(f12_co), ] - f12_co[nrow(f12_co) - 1, ]; u12_se <- u12_se / sqrt(sum(u12_se^2))
eob_top_co <- rbind(
  f11_co[1, ] + u11_sw * 18000,
  f11_co,
  f12_co,
  f12_co[nrow(f12_co), ] + u12_se * 18000
)
eob_south_pts <- st_coordinates(to_m(st_sfc(st_multipoint(matrix(c(-0.15, 58.78, -2.55, 58.78), ncol = 2, byrow = TRUE)), crs = 4326)))[, 1:2]
eob_wedge_ring <- rbind(eob_top_co, eob_south_pts, eob_top_co[1, , drop = FALSE])
eob_basin_clip_m <- suppressWarnings(st_make_valid(st_buffer(st_sfc(st_polygon(list(eob_wedge_ring)), crs = 27700), 0))) |>
  st_collection_extract("POLYGON") |> st_union()

# --- A. WEST FLADEN HIGH? (strictly north of EOB NW/NE Faults; zero 90-deg SW quadrant notch or NE inner bend!) ---
wfh_north_zone <- to_m(st_as_sfc(st_bbox(c(xmin = -2.48, ymin = 58.81, xmax = -0.75, ymax = 59.80), crs = 4326)))
# Fill NSTA NNS_ESP's artificial (-2.00 W, 59.00 N) UKCS Quadrant block cutout smoothly down to EOB NW Fault!
wfh_qnotch_fill <- to_m(st_sfc(mk_poly(matrix(c(
  -2.26, 58.85,  -1.74, 59.02,  -1.68, 59.16,  -2.16, 59.16
), ncol = 2, byrow = TRUE)), crs = 4326))
wfh_u264_m <- sint(g_upls264_m, wfh_north_zone)
wfh_raw_m  <- sunion(wfh_u264_m, g_wfh_nns_m, wfh_qnotch_fill)
# Generous 6.0 km morphological closing smooths the NE concave bend between NNE trunk & SE arm -> ZERO 90-deg angle!
wfh_sm_m   <- sm_p(suppressWarnings(st_buffer(st_buffer(wfh_raw_m, 6000), -6000)))
# Set back 1.75 km onto footwall from WBF & EOB NW/NE faults so the 1.70 km marginal sandstone apron stops DEAD ON the faults!
wfh_clip_excl <- st_buffer(sunion(eob_basin_clip_m, wbf_nw_fw_m, wbfs_nw_fw_m), 1750)
wfh_final_m   <- sdiff(wfh_sm_m, wfh_clip_excl)
wfh_final_m   <- sm_p(suppressWarnings(st_buffer(st_buffer(wfh_final_m, 1400), -1400)))
wfh_final_m   <- sdiff(wfh_final_m, st_buffer(sunion(eob_basin_clip_m, wbf_nw_fw_m, wbfs_nw_fw_m), 1750))

# --- B. CAITHNESS RIDGE? (single continuous horst between Wick Fault & Caithness Ridge N Fault; matches BGS [205]!) ---
cr_west_zone <- to_m(st_as_sfc(st_bbox(c(xmin = -2.42, ymin = 58.52, xmax = -0.88, ymax = 58.85), crs = 4326)))
b205_u_m     <- to_m(st_union(st_geometry(b205_off)))
cr_b205_m    <- sint(b205_u_m, cr_west_zone)
cr_u264_m    <- sint(g_upls264_m, to_m(st_as_sfc(st_bbox(c(xmin = -2.42, ymin = 58.52, xmax = -1.25, ymax = 58.85), crs = 4326))))
cr_raw_m     <- sm_p(suppressWarnings(st_buffer(st_buffer(sunion(cr_b205_m, cr_u264_m), 1800), -1800)))
# Set back 1.75 km N of Wick Fault & 1.65 km S of Caithness Ridge N Fault (so marginal sandstone stops DEAD ON Wick Fault & F10!)
cr_excl_m    <- sunion(st_buffer(wick_hw_m, 1750), st_buffer(crn_hw_full_m, 1650), st_buffer(wbfs_nw_fw_m, 1750))
cr_final_m   <- sdiff(cr_raw_m, cr_excl_m)
cr_final_m   <- sm_p(suppressWarnings(st_buffer(st_buffer(cr_final_m, 1000), -1000)))
cr_final_m   <- sdiff(cr_final_m, cr_excl_m)
# Keep ONLY the main continuous horst ridge (> 25 km^2; drops any tiny eastern sliver)
cr_polys     <- suppressWarnings(st_cast(st_collection_extract(st_make_valid(cr_final_m), "POLYGON"), "POLYGON"))
cr_final_m   <- st_make_valid(st_union(cr_polys[as.numeric(st_area(cr_polys)) / 1e6 >= 25]))

g_upls_ne_m  <- sunion(wfh_final_m, cr_final_m)

# QUADRANT 7 (7/16-1 WELL PROOF!) vs UNDRILLED QUADS 5-6 & DUTCH BANK (SEISMIC / UNPROVED):
#   - 7/16-1 (-0.8809, 59.4006) PROVES 548 m Middle ORS playa-lacustrine mudstone/sandstone +
#     21.2 ppm U flooding spike above 290 m cored sheetflood Strath Rory sst (Kerr McGee / Pilling 1997).
#   - Official NSTA NNS_ESP maps Quadrant 7 around 7/16-1 as 'Lacustrine mud- and sandstones'.
#   - West of 7/16-1 in Quadrant 6 (0 wells!) and south in Dutch Bank / East Orkney Basin (14/2-1, 14/4-1,
#     14/6-1, 14/8-1 did NOT prove Middle Devonian Orcadia Fm!), plus offshore >59.35 N north of Orkney
#     (0 wells in Quads 5-6!), Middle Devonian lacustrine facies are SEISMIC-INFERRED / UNPROVED!
# v28: Keep the entire NE offshore east of West Fladen High (East Orkney Basin, Dutch Bank,
#      and sparsely drilled Quadrant 7 around sole well 7/16-1) in unified CYCLIC_LAC_SEISMIC
#      (eliminating the artificial horizontal seam at 59.14 N while keeping 7/16-1 plotted in SI Panel B!).
q7_proved_m <- st_sfc(crs = 27700)

# Fill tiny SE corner below BGS [264] oblique southern edge strictly from official NSTA CNS_MF
south_gap_m <- sdiff(vp_pad_m, u_m(pg264))
cns_m       <- to_m(cns_fac)
cns_upl_m   <- sint(sm_p(u_m(cns_m %>% filter(grepl("Upland", dep_env, ignore.case = TRUE)))), south_gap_m)
cns_pln_m   <- sint(sm_p(u_m(cns_m %>% filter(!grepl("Upland", dep_env, ignore.case = TRUE)))), south_gap_m)

# 1. WEST ORKNEY BASIN & NORTH SUTHERLAND ARCHITECTURE (v48 — fault-coupled & honest seismic-inferred WOB!)
#    - Zero wells have penetrated Devonian strata in the offshore WOB; Bird (2014, pp. 129, 136, 143, 145)
#      explicitly notes major uncertainty in WOB facies and cautions that chaotic seismic Unit A could
#      represent fault-shadow noise. Therefore:
#      (a) Clip Western Upland strictly onto the NW footwall of Stack-Skerry F.Z. (F10, F4-F3, F2).
#      (b) Clip Shoal High? strictly onto the NW footwall of Shoal F.Z. (F6, F7; set back 1.65 km so its
#          1.62 km marginal sandstone rim stops DEAD ON Shoal F.Z. — zero facies crossing faults!).
#      (c) Drop uncalibrated offshore chaotic Unit A fan blobs (wob_fans_m) so solid ALLUVIAL_FAN is reserved
#          strictly for rock/outcrop/well-proved fans (Scaraben, North Sutherland, Grampian, Ross-Halibut),
#          keeping the entire undrilled offshore WOB consistently seismic-inferred (matching East Orkney Basin!).
shoal_hw_m <- sunion(
  fault_halfplane_m("Shoal Fault F6 (Bird 2015 / NSTA / BGS 2026)", 22000, "hw", extend_m = 3000),
  fault_halfplane_m("Shoal Fault F7 (Bird 2015 / NSTA)",            22000, "hw", extend_m = 3000)
)

wob_suth_bridge <- to_m(st_sfc(mk_poly(matrix(c(-5.25, 58.50, -4.42, 58.50, -4.32, 58.72, -5.25, 58.72), ncol = 2, byrow = TRUE)), crs = 4326))
# Use Bird (2014 Fig. 5-6) smooth en-echelon Non-ORS Western Upland directly (do NOT clip by SW basement tails of F4-F3 / F2!)
wob_west_upl_m   <- sm_p(sunion(u_m(bird_upl_raw), to_m(wob_upl_pad_box), to_m(wob_upl_top_box), wob_suth_bridge))
# Set Shoal High? back 1.65 km onto NW footwall of Shoal F.Z. (F6/F7) so its 1.62 km marginal rim stops DEAD ON Shoal F.Z.!
shoal_lobes_raw  <- sm_p(u_m(bird_shoal_raw))
shoal_lobes_m    <- sdiff(shoal_lobes_raw, st_buffer(shoal_hw_m, 1650))
shoal_lobes_m    <- sm_p(suppressWarnings(st_buffer(st_buffer(shoal_lobes_m, 1100), -1100)))
shoal_lobes_m    <- sdiff(shoal_lobes_m, st_buffer(shoal_hw_m, 1650))
# Drop any tiny sliver < 15 km^2
sh_ps <- suppressWarnings(st_cast(st_collection_extract(st_make_valid(shoal_lobes_m), "POLYGON"), "POLYGON"))
if (length(sh_ps) > 0) shoal_lobes_m <- st_make_valid(st_union(sh_ps[as.numeric(st_area(sh_ps)) / 1e6 >= 15]))
wob_lakes_m      <- sm_p(u_m(bird_lakes_raw))

suth_clip_poly <- mk_poly(matrix(c(
  -5.20, 58.30,  -3.82, 58.30,  -3.88, 58.44,  -3.95, 58.53,  -4.00, 58.62,  -5.20, 58.70
), ncol = 2, byrow = TRUE))
suth_coast_m   <- sint(to_m(land_union), to_m(st_sfc(suth_clip_poly, crs = 4326)))
suth_organic_m <- sm_p(suppressWarnings(st_buffer(st_buffer(suth_coast_m, 3400), -2600)))

nw_box_raw_m   <- to_m(st_as_sfc(st_bbox(c(xmin = -5.20, ymin = 58.48, xmax = -2.30, ymax = 60.18), crs = 4326)))
nw_wob_offsh_m <- sdiff(nw_box_raw_m, suth_organic_m)
g_upl_bgs_clean_m <- sdiff(sunion(g_upl264_m, cns_upl_m), nw_wob_offsh_m)

# Well- and fault-calibrated Ross-Halibut / Peterhead basement upland hull (15/15 UPAL=0 basement wells inside UPLAND:
# 13/24a-2, 13/24a-5, 13/29-1, 13/29-2, 13/29b-7, 13/30-1, 14/26-1, 14/26B-4, 14/27a-1, 19/04-1, 19/05-1, 20/01-1, 20/2-1, 20/06-1, 20/07-2)
# Strictly SE of 13/24-1 (-1.366, 58.237), E of 13/28-4 (-1.495, 58.020), N of Peterhead Ridge N Fault / 20/12-2, W of 20/04-1 (-0.340, 57.870)!
ross_bm_hull_m <- to_m(st_sfc(mk_poly(chaikin_poly(matrix(c(
  -1.20, 58.245,   # North flank above 13/24a-2 (-1.206, 58.208), well S of Halibut Fault N (E)
  -1.36, 58.205,   # Encloses 13/24a-5 (-1.343, 58.179) while staying SE of 13/24-1 (-1.366, 58.237)
  -1.425, 58.145,  # Encloses 13/29b-7 (-1.389, 58.135; Dalradian)
  -1.415, 58.080,  # Encloses 13/29-1 (-1.375, 58.096), well E of 13/28-4 (-1.495, 58.020)
  -1.335, 57.935,  # Encloses 19/04-1 (-1.278, 57.941; ACID basement) along Banff Fault footwall
  -1.150, 57.845,  # Sweeps SE toward Peterhead Ridge N Fault
  -0.945, 57.728,  # Encloses 20/06-1 (-0.933, 57.781; schist basement on Peterhead Ridge N Fault footwall) cleanly inside UPLAND!
  -0.610, 57.812,  # Encloses 20/07-2 (-0.643, 57.829; ACID beneath Zechstein) cleanly NW of 20/09-2 (-0.46, 57.72)
  -0.540, 57.910,  # Encloses 20/2-1 (-0.628, 57.900), cleanly W of 20/04-1 (-0.340, 57.870)
  -0.580, 58.080,  # East flank along existing BGS Ross-Halibut margin
  -0.820, 58.220
), ncol = 2, byrow = TRUE), 3)), crs = 4326))
g_upl_bgs_clean_m <- sm_p(suppressWarnings(st_buffer(st_buffer(sunion(g_upl_bgs_clean_m, ross_bm_hull_m), 1600), -1600)))

# Undrilled offshore West Orkney Basin (Permo-Triassic cover proved by 202/19-1, 202/18-1 & BGS shallow boreholes!)
# + East-of-Orkney / East Orkney Basin / Quads 6-7 seismic-inferred lacustrine domain.
# Directly north of Orkney (-3.25 W to -2.64 W), BGS offshore boreholes BH77/06 (Devonian sst), BH82/06 (Devonian
# calcareous mudstone) & BH82/13 (strongly laminated dark-grey Devonian siltstone) directly prove Devonian seabed
# subcrop, whereas BH80/12 (-2.612, 59.601) & BH77/04 (-2.267, 59.145) to the east and BH82/05 (-4.081, 59.566)
# to the west prove Permo-Triassic cover. Keep the proved Orkney-to-BH82/13 corridor in solid SHALLOW_LAKE, and keep
# ALL of the offshore West Orkney Basin (incl. Shoal Sub-basin) strictly inside unified CYCLIC_LAC_SEISMIC!
wob_only_seis <- mk_poly(chaikin_poly(matrix(c(
  -4.65, 58.54,   # Offshore north of Tongue / Whiten Head
  -4.02, 58.62,   # Offshore Strathy Point (onshore Caithness outcrops lie east of Strathy)
  -3.74, 58.67,   # Smoothly south-east of Shoal High (S) & Strathy coast
  -3.54, 58.76,   # Smoothly offshore west of Hoy & Bring Fault eastern mouth
  -3.44, 58.89,   # Smoothly ~5 km offshore west of Stromness / Hoy outcrops
  -3.39, 59.06,   # Smoothly ~5 km offshore west of Birsay / Marwick outcrops
  -3.34, 59.24,   # Curves cleanly west of BH77/06 (-3.160, 59.249; Devonian sst!) & Westray
  -3.28, 59.45,   # Runs smoothly NNE along east flank of Shoal High
  -3.16, 59.68,   # Cleanly west of BH82/13 (-2.869, 59.715; laminated dark-grey Devonian siltstone!)
  -3.05, 60.18,   # Past north frame edge
  -5.25, 60.18,
  -5.25, 58.54
), ncol = 2, byrow = TRUE), 3))
# North-of-WBF / Permo-Triassic subcrop corridor east of BH82/06 (-2.685, 59.635) & west of WBF (BH80/12 = Permo-Triassic!)
ne_ork_pt_seis <- mk_poly(chaikin_poly(matrix(c(
  -2.63, 59.46,   # Just NE of North Ronaldsay & east of BH82/06 (-2.685, 59.635)
  -2.63, 59.62,   # Passes cleanly between Devonian BH82/06 (-2.685) and Permo-Triassic BH80/12 (-2.612)!
  -2.60, 59.78,
  -2.55, 60.18,
  -1.30, 60.18,
  -1.55, 59.58,
  -1.95, 59.44,
  -2.32, 59.42
), ncol = 2, byrow = TRUE), 3))
north_ork_seis_m <- sunion(to_m(st_sfc(wob_only_seis, crs = 4326)), to_m(st_sfc(ne_ork_pt_seis, crs = 4326)))

# Clip NSTA NNS_ESP Lacustrine strictly EAST of Walls Boundary Fault (WBF) so its jagged
# western project-seam never intrudes onto East Orkney west of WBF!
east_of_wbf_poly <- mk_poly(matrix(c(
  -2.66, 58.58,   # South end of WBF (S)
  -2.39, 58.74,   # WBF (S)
  -2.18, 58.96,   # WBF east of Stronsay
  -1.94, 59.26,   # WBF east of Sanday / North Ronaldsay
  -1.66, 59.56,   # WBF near Fair Isle
  -1.35, 60.18,   # North past frame edge
   0.30, 60.18,
   0.30, 58.55,
  -2.66, 58.58
), ncol = 2, byrow = TRUE))
east_of_wbf_m <- to_m(st_sfc(east_of_wbf_poly, crs = 4326))
g_lac_nns_e_m <- sint(g_lac_nns_m, east_of_wbf_m)
g_unk264_e_m  <- sint(g_unk264_m,  east_of_wbf_m)

# Fault-coupled East Orkney Basin + Dutch Bank + sparsely drilled Quads 6-7 (sole well 7/16-1) + North-of-Orkney & WOB (0 wells!)
# Enforce Wick Fault (+ eastern trend) AND East-of-WBF boundary strictly so CYCLIC_LAC_SEISMIC stays 100% NORTH of Wick Fault
# (never crossing Wick Fault into Wick Sub-basin!) and east of WBF/Caithness Ridge!
eob_b203_m    <- sm_p(u_m(b203_raw %>% filter(FID %in% c(31, 32))))
g_lacs_e_only <- sdiff(sint(sunion(g_lacs264_m, eob_b203_m, g_unk264_e_m, g_lac_nns_e_m), east_of_wbf_m), wick_hw_east_m)
# Also fill the small NE corner between Caithness Ridge N Fault & Wick Fault east end cleanly into CYCLIC_LAC_SEISMIC
eob_fill_east <- sdiff(sint(to_m(st_as_sfc(st_bbox(c(xmin = -2.20, ymin = 58.62, xmax = 0.25, ymax = 59.15), crs = 4326))), east_of_wbf_m), wick_hw_east_m)
g_lacs_ne_raw <- sunion(g_lacs_e_only, eob_fill_east, north_ork_seis_m)
g_lacs_ne_m   <- sm_p(suppressWarnings(st_buffer(st_buffer(g_lacs_ne_raw, 1800), -1800)))
# Re-clip strictly north of Wick Fault so ZERO seismic-lake hatch crosses Wick Fault!
g_lacs_ne_m   <- sdiff(g_lacs_ne_m, wick_hw_east_m)
g_lacs_m      <- sint(sdiff(g_lacs_ne_m, sunion(g_upls_ne_m, shoal_lobes_m, g_upl_bgs_clean_m)), vp_m)

# Seismic-inferred intrabasinal ridges: Caithness Ridge? + West Fladen High? (BGS [264] + NSTA NNS_ESP) + Shoal High (Bird 2014 + BGS OR/26/003)
g_upls_m <- sint(sunion(g_upls_ne_m, shoal_lobes_m), vp_m)

g_upl_raw_m <- sm_p(sunion(g_upl_bgs_clean_m, suth_organic_m, wob_west_upl_m))
# Carve out ALL official BGS DiGMapGB-625 mapped Middle ORS onshore outcrops (+350 m clean margin) so ZERO Middle Devonian outcrop sits under UPLAND!
bgs_mors_raw_m <- u_m(bgs_ors %>% filter(ors_unit == "Middle Old Red Sandstone"))
bgs_mors_sm_m  <- smooth_geol_poly_m(suppressWarnings(st_buffer(st_buffer(bgs_mors_raw_m, 900), -450)), step_m = 2800, simp_m = 450, n_iter = 2L)
bgs_mors_out_m <- sunion(bgs_mors_sm_m, st_buffer(bgs_mors_raw_m, 250))
g_upl_carved_m <- sint(sdiff(g_upl_raw_m, sunion(g_upls_m, bgs_mors_out_m)), vp_m)
# Drop any tiny < 5 km2 residual upland slivers created by carving along outcrop boundaries
upl_ps <- suppressWarnings(st_cast(st_collection_extract(st_make_valid(g_upl_carved_m), "POLYGON"), "POLYGON"))
if (length(upl_ps) > 0) {
  upl_keep <- upl_ps[as.numeric(st_area(upl_ps)) / 1e6 >= 5.0]
  g_upl_all_m <- st_make_valid(st_union(upl_keep))
} else {
  g_upl_all_m <- g_upl_carved_m
}

# 2. PROXIMAL ALLUVIAL FANS (BGS [264] + Bird 2014 Unit A + Scaraben-Reay-Strathy basal breccia/fan apron)
#    Onshore geology (Donovan 1973, 1975, 1980; Trewin & Thirlwall 2002; BGS Sheets 110/115E/116W):
#    coarse proximal alluvial fans, screes & basal breccia-conglomerates (Badbea Breccia, Scaraben screes,
#    Dirlot/Reay/Strathy basal conglomerates) flank the steep eastern & northern margins of Scaraben Ridge,
#    linking the Helmsdale-Badbea fan apron continuously northward to the Stack-Skerry Unit A fan belt.
scaraben_e_zone <- to_m(st_sfc(mk_poly(matrix(c(
  -4.12, 58.14,  -3.30, 58.14,  -3.30, 58.58,  -3.96, 58.61,  -4.12, 58.55,  -4.12, 58.14
), ncol = 2, byrow = TRUE)), crs = 4326))
scaraben_n_zone <- to_m(st_sfc(mk_poly(matrix(c(
  -4.50, 58.50,  -3.92, 58.50,  -3.92, 58.68,  -4.50, 58.68,  -4.50, 58.50
), ncol = 2, byrow = TRUE)), crs = 4326))
scar_fan_e_m <- sint(sdiff(st_buffer(g_upl_all_m, 3400), g_upl_all_m), scaraben_e_zone)
scar_fan_n_m <- sint(sdiff(st_buffer(g_upl_all_m, 2500), g_upl_all_m), scaraben_n_zone)
scar_fan_m   <- sunion(scar_fan_e_m, scar_fan_n_m)

# Ross-Halibut High proximal alluvial fan / fanglomerate apron (Strath Rory basal fans shed off active
# Halibut Fault N/S & Ross Granite scarps; Whitbread & Kearsey 2016 CR16032; Marshall et al. 2018)
ross_zone <- to_m(st_sfc(mk_poly(matrix(c(
  -1.65, 57.64,  -0.30, 57.64,  -0.30, 58.36,  -1.65, 58.36,  -1.65, 57.64
), ncol = 2, byrow = TRUE)), crs = 4326))
ross_fan_m <- sint(sdiff(st_buffer(g_upl_all_m, 2800), g_upl_all_m), ross_zone)
# Keep well 13/24-1 (-1.3663, 58.2373; alluvial-plain Strath Rory sst) cleanly outside the proximal fan apron
w1324_clr_m <- st_buffer(to_m(st_sfc(st_point(c(-1.366282, 58.237263)), crs = 4326)), 1800)
ross_fan_m  <- sdiff(ross_fan_m, w1324_clr_m)

# Solid ALLUVIAL_FAN reserved strictly for rock/outcrop/well-proved fans (BGS [264], Scaraben-Strathy, Ross-Halibut);
# uncalibrated offshore WOB chaotic Unit A blobs omitted (Bird 2014 p. 136 warns they may be seismic noise)!
g_fan_raw_m <- sm_p(suppressWarnings(st_buffer(st_buffer(sunion(g_fan264_m, scar_fan_m, ross_fan_m), 900), -900)))
g_fan_all_m <- sint(sdiff(g_fan_raw_m, sunion(g_upl_all_m, g_upls_m)), vp_m)

# 3. ALLUVIAL PLAIN & MARGINAL SANDSTONE / BASAL BRECCIA APRON (FAULT-COUPLED v48!)
#    - SW Inner Moray Firth Beatrice / West Bank apron clipped strictly to SE hanging wall of Smith Bank Fault
#      (ZERO cream sandstone bulging NW across Smith Bank Fault!), enclosing rock-verified alluvial sandstone wells
#      12/26-3, 12/27-2, 12/29-2 & 18/3-1 (with 11/30A-10 right on the Smith Bank Fault scarp), while keeping
#      11/30-6 (73% F4) & 12/28-2 (526 m MORS claystone/shale) inside SHALLOW_LAKE!
#    - Easter Ross / Tarbat Ness embayment NW of GGF opened smoothly to Tain-1 (-3.987, 57.797).
wb_south_margin_m <- to_m(st_sfc(mk_poly(chaikin_poly(matrix(c(
  -3.15, 58.040,   # Passes cleanly SE of 11/30-6 (-3.191, 58.004)
  -3.07, 58.115,   # Meets Smith Bank Fault cleanly right at 11/30A-10 (-3.053, 58.125)!
  -2.95, 58.138,   # Follows Smith Bank Fault strictly on SE side (clipped by sbf_fw_clip_m — ZERO crossing!)
  -2.78, 58.122,
  -2.61, 58.100,   # Encloses 12/27-2 (-2.671, 58.077), stays on NW footwall of West Bank Fault N!
  -2.59, 58.045,
  -2.54, 57.992,   # Sweeps cleanly S of 12/28-2 (-2.482, 58.027) & encloses 18/3-1 (-2.565, 57.959)
  -2.34, 58.030,   # Encloses 12/29-2 (-2.343, 58.001)
  -2.20, 58.030,
  -2.06, 57.995,
  -2.00, 57.940,
  -2.80, 57.910,
  -3.15, 57.940
), ncol = 2, byrow = TRUE), 3)), crs = 4326))

wb_lake_trough_m <- to_m(st_sfc(mk_poly(chaikin_poly(matrix(c(
  -2.55, 58.004, -2.54, 58.038, -2.47, 58.065, -2.55, 58.098,
  -2.51, 58.138, -2.18, 58.120, -2.20, 58.038, -2.45, 58.004
), ncol = 2, byrow = TRUE), 2)), crs = 4326))

# Easter Ross / Tarbat Ness cyclic lake embayment NW of GGF (Tain-1 Geanies/Balintore + Edderton/Cromarty fish beds!)
tain_embay_m <- to_m(st_sfc(mk_poly(chaikin_poly(matrix(c(
  -4.035, 57.790,
  -3.995, 57.835,
  -3.830, 57.940,
  -3.550, 58.060,
  -3.350, 57.960,
  -3.680, 57.850,
  -3.925, 57.772,
  -4.020, 57.772
), ncol = 2, byrow = TRUE), 2)), crs = 4326))

# Fault-coupled footwall plain extensions: South footwall of Halibut Fault N (E) (F14) hosts Ross-Halibut
# alluvial ramp (incl. 13/24-1!) and steps sharply down across F14 into the hanging-wall lake!
hal_e_hw_m   <- fault_halfplane_m("Halibut Fault N (E)", 25000, "hw", extend_m = 4000)
hal_e_fw_m   <- fault_halfplane_m("Halibut Fault N (E)", 12000, "fw", extend_m = 2000)
cr_flt_hw_m  <- fault_halfplane_m("Central Ridge Fault", 18000, "hw", extend_m = 2000)
cr_flt_fw_m  <- fault_halfplane_m("Central Ridge Fault", 10000, "fw", extend_m = 1000)
# Smith Bank Fault NW footwall clip (strictly offshore E of -3.32 W) so SW alluvial plain NEVER crosses NW across Smith Bank Fault!
sbf_clip_zone <- to_m(st_sfc(mk_poly(matrix(c(-3.32, 57.95, -2.55, 57.95, -2.55, 58.30, -3.32, 58.30), ncol=2, byrow=TRUE)), crs=4326))
sbf_fw_clip_m <- sint(fault_halfplane_m("Smith Bank Fault", 22000, "fw", extend_m = 2000), sbf_clip_zone)

# Keep Ross-Halibut alluvial plain bounded sharply on the north by Halibut Fault N (E) (F14)
ross_e_plain_zone <- to_m(st_sfc(mk_poly(matrix(c(-1.45, 58.05, -0.10, 58.05, -0.10, 58.38, -1.45, 58.38), ncol=2, byrow=TRUE)), crs=4326))
ross_f14_ramp_m   <- sint(hal_e_fw_m, ross_e_plain_zone)

upl_fringe_m   <- st_buffer(g_upl_all_m,   2200)
fan_apron_m    <- st_buffer(g_fan_all_m,   2200)
# Tight, crisp 1.62 km fault-parallel marginal sandstone apron wrapping intrabasinal ridges
# (Because West Fladen High?, Caithness Ridge? & Shoal High? are set back 1.65-1.75 km on their footwalls,
# their marginal sandstone aprons stop DEAD ON Wick Fault, EOB NW/NE Faults, WBF & Shoal F.Z.!)
upls_fringe_m  <- st_buffer(g_upls_m,      1620)
strom_fringe_m <- suppressWarnings(st_buffer(st_buffer(g_strom_m, 350), 150) %>% st_buffer(-150))

# Clip raw BGS/CNS alluvial plain off Central Ridge Fault hanging wall BEFORE adding rock-verified
# SW Beatrice / West Bank apron, and ALWAYS clip Wick HW, Halibut HW, Shoal F.Z. HW (outside min_apron) & Smith Bank Fault NW!
g_pln_base_m <- sdiff(sunion(g_pln264_m, cns_pln_m), sunion(wick_hw_m, hal_e_hw_m, cr_flt_hw_m, sbf_fw_clip_m))
marg_bgs_raw <- sunion(g_pln_base_m, upl_fringe_m, fan_apron_m, upls_fringe_m, wb_south_margin_m, ross_f14_ramp_m)
marg_bgs_raw <- sdiff(marg_bgs_raw, sunion(wick_hw_m, hal_e_hw_m, sbf_fw_clip_m))
marg_bgs_sm  <- sm_p(suppressWarnings(st_buffer(st_buffer(marg_bgs_raw, 1400), -1400)))
# Re-enforce minimum 1.62 km plain apron after smoothing so NO upland/ridge/fan ever touches lake directly (Walther's Law = 0.0 km!),
# strictly keeping sandstone off Wick HW, Halibut HW, and NW side of Smith Bank Fault!
min_apron_m  <- sunion(st_buffer(g_upl_all_m, 1750), st_buffer(g_upls_m, 1620), st_buffer(g_fan_all_m, 1750))
marg_bgs_m   <- sunion(sdiff(marg_bgs_sm, sunion(wb_lake_trough_m, tain_embay_m, hal_e_hw_m, wick_hw_m, sbf_fw_clip_m)), strom_fringe_m, min_apron_m)
g_pln_all_m  <- sint(sdiff(marg_bgs_m, sunion(g_upl_all_m, g_upls_m, g_strom_m, g_fan_all_m)), vp_m)

# Unified seismic-inferred lacustrine domain (entire offshore WOB + North-of-Orkney + East Orkney Basin + Dutch Bank + Quad 7)
# Drop any isolated tiny enclosed pocket (< 75 km^2) and enforce strictly NORTH of Wick Fault!
drop_tiny_polys_m <- function(g_m, min_km2 = 75) {
  if (length(g_m) == 0 || all(st_is_empty(g_m))) return(g_m)
  ps <- suppressWarnings(st_cast(st_collection_extract(st_make_valid(g_m), "POLYGON"), "POLYGON"))
  areas <- as.numeric(st_area(ps)) / 1e6
  keep <- ps[areas >= min_km2]
  if (length(keep) == 0) return(st_sfc(crs = 27700))
  st_make_valid(st_union(keep))
}
g_lacs_fillet_m   <- sm_p(suppressWarnings(st_buffer(st_buffer(g_lacs_m, 4500), -4500)))
g_lacs_raw_c      <- sint(sdiff(g_lacs_fillet_m, sunion(wick_hw_east_m, g_upl_all_m, g_upls_m, g_fan_all_m, g_pln_all_m, q7_proved_m)), vp_m)
g_lacs_m          <- drop_tiny_polys_m(g_lacs_raw_c, min_km2 = 75)
tiny_lacs_holes   <- sdiff(g_lacs_raw_c, g_lacs_m)
if (length(tiny_lacs_holes) > 0 && !all(st_is_empty(tiny_lacs_holes))) {
  g_pln_all_m <- sint(sunion(g_pln_all_m, tiny_lacs_holes), vp_m)
}

# 4. FAULT-COUPLED DISTAL CYCLIC ANOXIC LAKE DEPOCENTRE (v41 — ZERO straight end-cap corners, ZERO point circles!)
#    Strictly coupled to the hanging-wall blocks & relay ramps of the real mapped Devonian rift faults:
#      - NW boundary: Great Glen Fault (offshore, F02) + GGF-WBF link (F18) (11/25-2 = 80 m SE of F02; organic SW taper!)
#      - N  boundary: Wick Fault (F04) hanging wall (hugging Caithness Ridge? marginal apron; 12/14-1 = 4.1 km S!)
#      - S / SW / SE boundary: ONE continuous smooth footwall + fault-scarp shelf curve following Smith Bank North Fault (F05),
#        wrapping gently N of sand-diluted 12/18-1, curving smoothly into the Halibut Fault N (W) (F13) relay ramp (ZERO straight
#        end-cap corner!), then tracking a continuous ~1.4 km fault-parallel hanging-wall scarp apron SE along F13 (cleanly putting
#        condensed Ross Granite flank well 13/19-2 [0.9 km NE of F13] in SHALLOW_LAKE and 13/19-1 [2.1 km NE] in DEEP_LAKE —
#        ZERO circular cookie-cutter!), and merging seamlessly onto Halibut Fault N (E) (F14)!
wick_b203_m <- sm_p(u_m(b203_raw %>% filter(FID %in% c(33, 34))))
hal_b203_m  <- sm_p(u_m(b203_raw %>% filter(FID %in% c(29, 30, 35))))

# Smooth fault-bounded hanging-wall axial envelope (v48: calibrated strictly to the 4 proved mud-dominated
# anoxic wells 11/25-2, 12/13-1, 12/14-1 & 13/19-1; NW shoulder glides smoothly along GGF-WBF relay into
# Wick Fault hanging wall with ZERO sharp horn north of Caithness Ridge!)
ggf_trough_ll <- chaikin_poly(matrix(c(
  -3.22, 58.268,  # Smooth organic SW nose south of 11/25-2 (-3.143, 58.312), clipped cleanly by F02!
  -3.04, 58.445,
  -2.80, 58.526,  # Smoothly follows GGF-WBF relay into Wick Fault hanging wall (NO sharp horn at -2.44, 58.65!)
  -2.54, 58.556,  # Generous ~5 km cushion N of 12/13-1 (-2.420, 58.512), cleanly below Caithness Ridge nose!
  -2.22, 58.580,  # Smooth Wick Fault hanging wall enclosing 12/14-1 (-2.220, 58.551)
  -1.82, 58.638,
  -1.45, 58.665,
  -0.92, 58.575,  # Organic eastern plunge inside Wick-Halibut hanging wall (cleanly WEST of 14/18a-6 at -0.456!)
  -0.76, 58.465,
  -0.88, 58.360,
  -1.30, 58.345,
  -1.90, 58.420,  # Full Wick Sub-basin width down toward Smith Bank North Fault (F05)!
  -2.42, 58.425,
  -2.94, 58.326,  # Passes cleanly north of basement-TD well 12/21-3 (-2.948, 58.298; RLG on ACID) while enclosing 11/25-2!
  -3.09, 58.274,
  -3.19, 58.268
), ncol = 2, byrow = TRUE), 3)
axial_env_m <- to_m(st_sfc(mk_poly(ggf_trough_ll), crs = 4326))

# Exact NW/N/SW/SE fault footwall cutoffs (extend_start_m = 0 on wick_fw_m so Wick Fault NEVER shoots SW onto 12/13-1!)
ggf_off_fw_m <- fault_halfplane_m("Great Glen Fault (offshore)",          28000, "fw", extend_m = 8000)
ggf_lnk_fw_m <- fault_halfplane_m("GGF-WBF nearshore linkage (inferred)", 28000, "fw", extend_start_m = 4000, extend_end_m = 0)
wick_fw_m    <- fault_halfplane_m("Wick Fault",                           32000, "fw", extend_start_m = 0, extend_end_m = 6000)
sbn_fw_m     <- fault_halfplane_m("Smith Bank North Fault",               28000, "fw", extend_m = 4000)
hal_e_fw2_m  <- fault_halfplane_m("Halibut Fault N (E)",                  28000, "fw", extend_start_m = 6000,  extend_end_m = 6000)

# ONE continuous, organically curved southern Smith Bank High + Halibut Fault N (W) scarp-apron exclusion polygon:
#   - Wraps locally N of sand-diluted 12/18-1 (-2.517, 58.470), then sweeps cleanly SOUTH down to Smith Bank North Fault
#     east of -2.44 W so 12/13-1 (-2.420, 58.512) & 12/14-1 (-2.220, 58.551) sit in the broad heart of the Wick Sub-basin!
#   - Curves organically into the NW relay ramp of Halibut Fault N (W) (F13), tracks ~1.4 km NE of F13 between
#     13/19-1 (DEEP_LAKE) and 13/19-2 (SHALLOW_LAKE), and merges tangentially onto Halibut Fault N (E) (F14)!
south_shelf_ll <- chaikin_poly(matrix(c(
  -2.82, 58.320,
  -2.67, 58.435,
  -2.54, 58.480,   # Local ramp cleanly N of sand-diluted 12/18-1 (-2.517, 58.470)
  -2.43, 58.462,   # Sweeps smoothly SE south of 12/13-1 (-2.420, 58.512) down toward Smith Bank N Fault!
  -2.28, 58.432,   # Broad Wick Sub-basin axial trough right along Smith Bank North Fault hanging wall!
  -2.06, 58.436,
  -1.88, 58.460,   # Smooth organic curve up into the NW relay ramp of Halibut Fault N (W) (F13)
  -1.74, 58.504,
  -1.64, 58.526,   # Smooth curved apex at NW relay tip of F13
  -1.57, 58.510,   # Follows F13 SE along NE hanging-wall scarp apron
  -1.50, 58.462,
  -1.43, 58.416,
  -1.36, 58.393,   # Passes cleanly between 13/19-1 (-1.392, 58.412) and 13/19-2 (-1.313, 58.370)!
  -1.26, 58.382,   # Continuous smooth scarp curve (ZERO circular cookie-cutter!)
  -1.12, 58.356,
  -0.96, 58.332,   # Merges smoothly onto Halibut Fault N (E) (F14) footwall!
  -0.78, 58.268,
  -0.54, 58.270,
  -0.34, 58.322,
  -0.10, 58.338,
  -0.10, 58.150,
  -2.82, 58.150
), ncol = 2, byrow = TRUE), 3)
south_shelf_m <- to_m(st_sfc(mk_poly(south_shelf_ll), crs = 4326))

# Build fault-coupled axial trough: intersect BGS [203] + axial envelope strictly within axial_env_m so
# eastern Block 14 (14/18a-6, 14/19-11, 14/19-10) stays cleanly in SHALLOW_LAKE (verified cyclic/playa & UORS)!
deep_raw_m  <- sdiff(
  sint(sunion(wick_b203_m, hal_b203_m, axial_env_m), axial_env_m),
  sunion(ggf_off_fw_m, ggf_lnk_fw_m, wbfs_nw_fw_m, wick_fw_m, sbn_fw_m, south_shelf_m, hal_e_fw2_m, to_m(land_union))
)
# Smooth 1.2 km opening + 1.5 km closing removes any sharp tips/re-entrants while preserving full fault alignment!
deep_core_m <- suppressWarnings(st_buffer(st_buffer(deep_raw_m, -1100), 1100)) |> st_make_valid()
deep_core_m <- suppressWarnings(st_buffer(st_buffer(deep_core_m, 1500), -1500)) |> st_make_valid()
# Re-enforce exact continuous fault-block clip (no circular pads, no truncated mid-lake boxes!)
deep_core_m <- sdiff(deep_core_m, sunion(ggf_off_fw_m, ggf_lnk_fw_m, south_shelf_m, hal_e_fw2_m, to_m(land_union)))

# Keep DEEP_LAKE strictly inside BGS [264] CYCLIC_LAC, strictly SOUTH of Wick Fault (hanging wall!),
# and separated by a crisp 1.45 km fault-parallel SHALLOW_LAKE transition from ANY upland/ridge/inlier/fan/plain/seismic lake
# (guarantees Walther's Law = 0.00 km while keeping 12/14-1 [4.1 km S of F04] & 14/19-10 [3.2 km N of F14] cleanly inside DEEP_LAKE!)
non_deep_buf_m <- sunion(
  st_buffer(sunion(g_upl_all_m, g_upls_m, g_strom_m, g_fan_all_m), 2400),
  st_buffer(g_pln_all_m, 1450),
  st_buffer(g_lacs_m, 1500)
)
g_deep_raw <- sint(sdiff(sint(deep_core_m, g_lac264_m), non_deep_buf_m), vp_m)
# Morphological opening (-1250 m -> +1250 m) rounds EVERY acute cusp/horn while remaining a strict subset of g_deep_raw!
g_deep_m   <- sint(suppressWarnings(st_buffer(st_buffer(g_deep_raw, -1250), 1250)) |> st_make_valid(), vp_m)
g_deep_m   <- sdiff(g_deep_m, non_deep_buf_m)

# 5. CYCLIC / EPHEMERAL PLAYA-LAKE (Orkney, Pentland Firth, 12/18-1, 13/19-2, Southern Shelf, West Bank!)
#    Drop any tiny stray enclosed puddles (< 75 km^2) and absorb cleanly into SANDSTONE_PLAIN!
used_m      <- sunion(g_lacs_m, g_upls_m, g_upl_all_m, g_strom_m, g_fan_all_m, g_pln_all_m, g_deep_m)
g_shal_raw  <- sint(sdiff(vp_m, used_m), vp_m)
g_shal_m    <- drop_tiny_polys_m(g_shal_raw, min_km2 = 75)
tiny_holes  <- sdiff(g_shal_raw, g_shal_m)
if (length(tiny_holes) > 0 && !all(st_is_empty(tiny_holes))) {
  g_pln_all_m <- sint(sunion(g_pln_all_m, tiny_holes), vp_m)
}

mk_fac_sf <- function(g_m, code, facies, src_grp, layer, ev, src) {
  if (length(g_m) == 0 || all(st_is_empty(g_m))) return(NULL)
  g84 <- st_make_valid(st_transform(g_m, 4326))
  st_sf(facies = facies, code = code, source_group = src_grp,
        dataset_layer = layer, evidence_type = ev, source = src, geometry = g84)
}

orcadian_facies_domains <- do.call(rbind, Filter(Negate(is.null), list(
  mk_fac_sf(g_lacs_m,     "CYCLIC_LAC_SEISMIC", "Cyclic lacustrine (seismic / sparse wells; WOB, East Orkney, Dutch Bank & Quads 5-7)",
            "BGS_21CXRM_NSTA_Bird2014", "BGS_203_264_NNS_ESP_Bird2014", "seismic_inferred_no_orcadia_wells",
            "BGS 21CXRM [203]/[264] East Orkney Basin + NSTA NNS_ESP Quad 6 (0 wells) + Bird (2014) WOB troughs; Dutch Bank wells (14/2-1, 14/4-1, 14/6-1, 14/8-1) did not prove Orcadia Fm"),
  mk_fac_sf(g_upls_m,     "UPLAND_SEISMIC",     "Intrabasinal ridge (seismic/seabed; Shoal High, Caithness Ridge? & West Fladen High?)",
            "BGS_21CXRM_NSTA_Bird2014", "BGS_264_NNS_ESP_Bird2014_BGS_OR26003", "seismic_and_seabed_mapped",
            "BGS 21CXRM [264] (Caithness Ridge?); NSTA NNS_ESP (West Fladen High?); Bird (2014 Fig. 5-6) & BGS OR/26/003 Fig. 13 (Shoal High)"),
  mk_fac_sf(g_upl_all_m,  "UPLAND",             "Emergent basement upland (Western Upland, Highlands, Ross-Halibut High)",
            "BGS_21CXRM_Bird2014_Wilson2010", "BGS_264_plus_Bird2014_NonORS_Upland", "well_outcrop_and_seismic",
            "Bird (2014) & Wilson et al. (2010) Western Upland + BGS [264]/[625k] + Marshall et al. (2018) Ross Granite High"),
  mk_fac_sf(g_strom_m,    "UPLAND_INLIER",      "Stromness-Yesnaby basement inlier (BGS 625k)",
            "BGS_DiGMapGB_625", "BGS_DiGMapGB_625_UIAZ_FELSR", "official_onshore_mapping",
            "BGS DiGMapGB-625 (UIAZ-FELSR; OGL v3.0); Brown et al. (2019 Fig. 2)"),
  mk_fac_sf(g_fan_all_m,  "ALLUVIAL_FAN",       "Proximal alluvial fan & basal breccia apron (BGS [264], Bird 2014 Unit A, Scaraben-Reay-Strathy & Ross-Halibut High)",
            "BGS_21CXRM_and_Bird2014", "BGS_264_plus_Bird2014_Fig5_10_UnitA", "well_outcrop_and_seismic",
            "BGS 21CXRM [264] (CR16032 Fig. 26) + Bird (2014 Figs. 5-10, 5-15b) Stack-Skerry & Shoal Unit A fans"),
  mk_fac_sf(g_pln_all_m,  "SANDSTONE_PLAIN",    "Alluvial plain & marginal sandstone / basal breccia apron",
            "BGS_21CXRM_and_Literature", "BGS_264_plus_MarginalApron", "well_and_outcrop_constrained",
            "BGS 21CXRM [264] (Strath Rory Fm; 5/5 alluvial-dominated wells); Donovan (1975); Trewin (1986); Brown et al. (2019)"),
  mk_fac_sf(g_shal_m,     "SHALLOW_LAKE",       "Cyclic / ephemeral playa-lake (Caithness, Orkney, 12/18-1 & Moray Firth shelf)",
            "BGS_NSTA_Literature_Wells", "Astin1990_Brown2019_NNS_ESP_Wells", "well_and_outcrop_constrained",
            "Astin (1990 Orkney 70-85% playa); Brown et al. (2019 Fig. 1 Caithness & Orkney marginal/lacustrine); 7/16-1 (548 m Mid-ORS playa + 21.2 ppm U spike, NSTA NNS_ESP); 12/18-1 (66% sst); Moray Firth shelf wells"),
  mk_fac_sf(g_deep_m,     "DEEP_LAKE",          "Distal cyclic anoxic lake (offshore GGF-Wick-Halibut mud-dominated anoxic depocentre)",
            "BGS_203_Brown2019_Wells", "Offshore_GGF_Wick_Halibut_Axis", "offshore_well_and_seismic",
            "Brown et al. (2019 Fig. 1 offshore deep-lake axis E of GGF); BGS [203] Wick-Halibut Graben; 4/4 electrofacies-verified mud-dominated anoxic wells (11/25-2, 12/13-1, 12/14-1, 13/19-1); E margin truncated W of Block 14 (14/18a-6 & 14/19-11 = cyclic playa-lake; 14/19-10 = Tournaisian-UORS)")
)))

cat("\n=== WALTHER'S LAW ADJACENCY AUDIT (shared border km) ===\n")
chk_border <- function(a, b, nm) {
  ix <- suppressWarnings(st_intersection(st_boundary(a), st_boundary(b)))
  km <- if (length(ix) == 0 || all(st_is_empty(ix))) 0 else as.numeric(sum(st_length(ix))) / 1000
  cat(sprintf("  %-38s : %6.2f km\n", nm, km))
}
chk_border(g_upl_all_m, g_deep_m,  "UPLAND <-> DEEP_LAKE (MUST BE 0!)")
chk_border(g_upls_m,    g_deep_m,  "UPLAND_SEISMIC <-> DEEP_LAKE (0!)")
chk_border(g_fan_all_m, g_deep_m,  "ALLUVIAL_FAN <-> DEEP_LAKE (0!)")
chk_border(g_pln_all_m, g_deep_m,  "SANDSTONE_PLAIN <-> DEEP_LAKE (0!)")
chk_border(g_shal_m,    g_deep_m,  "SHALLOW_LAKE <-> DEEP_LAKE")
chk_border(g_pln_all_m, g_shal_m,  "SANDSTONE_PLAIN <-> SHALLOW_LAKE")
chk_border(g_upl_all_m, g_fan_all_m, "UPLAND <-> ALLUVIAL_FAN")
chk_border(g_upl_all_m, g_pln_all_m, "UPLAND <-> SANDSTONE_PLAIN")

# ==============================================================================
# LAYER 5 & 6: eday_marl_marine_limit.geojson & top_orcadia_seismic_extent.geojson
# ==============================================================================
eday_limit <- rd84(file.path(bgs_o, "258_palaeo_givetian_eday_lake_margin.geojson"), vp_pad_bb, "LINESTRING") %>%
  smooth_geol_line_sf(step_m = 7500, simp_m = 550, n_iter = 3L) %>%
  st_crop(vp_bb) %>%
  mutate(
    name          = "Late Givetian inferred Eday Lake / Eday Marl margin (BGS 21CXRM [258])",
    source_group  = "BGS_21CXRM",
    dataset_layer = "BGS_21CXRM_258_Givetian_Eday_Lake_Margin",
    evidence_type = "well_and_outcrop_constrained",
    source        = "BGS 21CXRM MapServer [258] (Whitbread & Kearsey, 2016 CR16032 Fig. 27; OGL v3.0)"
  ) %>%
  select(name, source_group, dataset_layer, evidence_type, source)

orc_ext <- rd84(file.path(bgs_o, "153_extent_top_orcadia.geojson"), vp_pad_bb, "POLYGON") %>%
  smooth_geol_poly_sf(step_m = 5600, simp_m = 550, n_iter = 3L) %>%
  st_crop(vp_bb) %>%
  mutate(
    name          = "Seismically mapped Top Orcadia Formation extent (BGS 21CXRM [153])",
    source_group  = "BGS_21CXRM",
    dataset_layer = "BGS_21CXRM_153_Extent_Top_Orcadia",
    evidence_type = "official_offshore_seismic",
    source        = "BGS 21CXRM MapServer [153] (Arsenikos et al., 2016 CR16033; OGL v3.0)"
  ) %>%
  select(name, source_group, dataset_layer, evidence_type, source)

# ==============================================================================
# LAYER 7: middle_devonian_wells.geojson (46 Primary-Audited Wells!)
# Includes newly NDR-audited 7/16-1, 14/2-1, 14/4-1, 14/6-1, 14/8-1 & 12/18-1!
# ==============================================================================
wells <- read.csv("C:/Users/Administrator/.gemini/antigravity/brain/1cd5b6d3-125f-4d87-a18e-6bbf3ae2e606/scratch/curated_middle_devonian_wells_v12.csv", stringsAsFactors = FALSE) %>%
  filter(!(well %in% c("12/16-1", "14/18A-6")))  # 12/16-1 = proven Carb. outlier; 14/18A-6 = undifferentiated ORS only
to_bool <- function(x) tolower(trimws(as.character(x))) %in% c("true", "t", "1")

wells <- wells %>%
  mutate(
    bh_type         = "offshore_hc",
    has_orcadia     = case_when(well %in% c("12/27-1", "14/8-1", "14/2-1", "14/19-10", "12/21-2") ~ FALSE,
                                well %in% c("11/30A-10", "12/23-1") ~ TRUE,
                                TRUE ~ to_bool(has_orcadia)),
    has_strath_rory = case_when(well %in% c("11/30A-10", "12/23-1", "12/26-3", "12/27-1") ~ TRUE, TRUE ~ to_bool(has_strath_rory)),
    has_afb         = case_when(well %in% c("12/27-1", "12/21-2", "11/30A-10") ~ FALSE, well == "12/23-1" ~ TRUE, TRUE ~ to_bool(has_afb)),
    has_eday_marl   = ifelse(well == "13/22-1", FALSE, to_bool(has_eday_marl)),
    has_marine_evap = ifelse(well == "13/22-1", FALSE, to_bool(has_marine_evap)),
    hit_basement    = to_bool(hit_basement),
    fclass = case_when(
      well %in% c("12/28-1", "14/6-1", "14/19-10", "20/12-3", "20/9-1")               ~ "eday_only",
      well %in% c("14/2-1", "14/8-1", "12/21-2")                                      ~ "uors_barren_td",
      well %in% c("11/30A-10", "12/18-1", "12/23-1", "13/22-1", "13/28-4", "14/19-11") ~ "mixed_lacustrine",
      well %in% c("12/26-3", "12/27-1", "12/27-2", "12/29-2", "18/3-1")               ~ "sandstone_fluvial",
      TRUE ~ fclass
    ),
    src = case_when(
      well == "12/18-1"   ~ "Wick Sub-basin S margin: sand-diluted Orcadia Fm (v47b electrofacies: 82.5% F1-F3, 0.0% U>=6.5 ppm, 17.5% F4; Marshall & Hewett 2003 p. 72)",
      well == "12/23-1"   ~ "Smith Bank High: BGS CR/16/032 (p. 22) & Marshall et al. (2018 Table 1, Fig. 8) prove 907 m condensed Orcadia Fm + Achanarras Fish Bed (2079 m MD; attenuated old GR) over basal Lower Strath Rory granitic conglomerate on schist basement",
      well == "11/30A-10" ~ "Beatrice Block / Smith Bank Fault margin: BGS CR/16/032 & CR/16/035 Table 1 prove 102 m mud-dominated Orcadia Fm (3088-3190 m, NTG 0.18) between Upper (96 m, NTG 0.69) & Lower Strath Rory Fm (149 m, NTG 0.21, basal conglomerate) on granite basement; Perkins et al. (2023) 55% proximal Devonian charge",
      well == "12/21-2"   ~ "SW Inner Moray Firth: composite log proves Permian Rotliegend down to 3491 m over only 27 m undated Pre-Permian breccio-conglomerate (?primary basement)",
      well == "12/26-3"   ~ "SW Inner Moray Firth: v47b electrofacies proves 76.7% F1-F3 (303 m alluvial sst over 172 m marginal red/grey flagstone)",
      well == "12/27-1"   ~ "West Bank footwall: BGS CR/16/032 & CR/16/035 Table 1 prove 626 m Middle Devonian Upper+Lower Strath Rory Fm alluvial sandstone (1720-2346 m, NTG 0.91; 0 m Orcadia Fm) over 971 m tight Pragian-Emsian Struie Fm (NTG 0.01)",
      well == "14/19-10"  ~ "Outer Moray Firth: Robertson Research Report 2180 proves Tournaisian-Late Devonian red/purple shales & calcareous sst (0.9% F5, 0.0% F6; Mid-Dev unreached)",
      well == "14/19-11"  ~ "Outer Moray Firth: composite log + v47b electrofacies prove 867 m cyclic playa/ephemeral lake & sandstone (55.5% F4, 32.3% F2, 10.1% F1, 0.2% F5)",
      well == "14/2-1"    ~ "Dutch Bank Basin: 759 m palynologically barren 85%-sand fluvial red beds (?UORS; v47b: 78% F1-F3, 0% F5-F6; Orcadia Fm unproved)",
      well == "14/6-1"    ~ "East Orkney Basin: latest Givetian-early/mid Frasnian UORS with marine scolecodonts (J.E.A. Marshall 1986; TOC 0.03-0.26%; Orcadia unreached)",
      well == "14/8-1"    ~ "NE Caithness Ridge flank: 155 m light red-brown & pale blue-green silty claystone + white dolomite below Carb. (v47b: 0.8% F5; Orcadia unproved)",
      well == "13/22-1"   ~ "Western Halibut Horst: Middle Eday Sst -> Eday Flagstone -> Lower Eday Sst -> 19 m Upper Orcadia Fm (v47b: 61% F4, 12% F5; Marshall 2018)",
      TRUE ~ src
    )
  )

# Append 4 Marshall (2018 Table 2) wells + 2 newly NDR-audited NE wells (7/16-1 & 14/4-1)!
new_audited_wells <- data.frame(
  well            = c("13/19-2", "13/16a-1", "13/17-1", "13/28-1", "7/16-1", "14/4-1"),
  bh_type         = rep("offshore_hc", 6),
  lon             = c(-1.313330, -1.898831, -1.640022, -1.522004, -0.880900, -0.395800),
  lat             = c( 58.370250, 58.384590, 58.440020, 58.002880,  59.400600,  58.997700),
  fclass          = c("mixed_lacustrine", "eday_only", "eday_only", "eday_only", "mixed_lacustrine", "uors_barren_td"),
  has_orcadia     = c(TRUE,  FALSE, FALSE, FALSE, TRUE,  FALSE),
  has_strath_rory = c(FALSE, FALSE, FALSE, TRUE,  TRUE,  FALSE),
  has_afb         = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  has_eday_marl   = c(TRUE,  TRUE,  TRUE,  TRUE,  FALSE, FALSE),
  has_marine_evap = c(TRUE,  TRUE,  TRUE,  TRUE,  FALSE, FALSE),
  hit_basement    = c(TRUE,  FALSE, FALSE, FALSE, FALSE, FALSE),
  gr_med_all      = c(NA_real_, NA_real_, NA_real_, NA_real_, 89.1, 89.2),
  src             = c(
    "Ross Granite High flank: condensed 13.8 m upper Orcadia Fm on Dalradian/Ross Granite basement + Eday Flagstone + thinning Eday Marl (Marshall 2018 Table 2 & Fig. 6; BGS [133])",
    "Halibut Shelf: TD in Middle Eday Sst beneath Eday Marl (Orcadia unreached; Marshall 2018 Table 2; BGS [133]/[140])",
    "Caithness Graben: TD in Eday Marl (Orcadia unreached; Marshall 2018 Table 2; BGS [140])",
    "SE Inner Moray Firth margin: TD in Lower Eday Sst / Upper Strath Rory Fm beneath Eday Marl (Orcadia unreached; Marshall 2018 Table 2; BGS [133]/[140]/[144])",
    "Quadrant 7 (sole well in Quads 5-7): v47b electrofacies 57.3% F2 + 34.2% F4 + 7.2% F1 + 0.2% F5-F6 (548 m Mid-ORS oxidised playa + 21.1 ppm U spike over 290 m Strath Rory sheetflood sst)",
    "Dutch Bank Basin: 45.5 m palynologically barren ?Devonian red/varicoloured micaceous silty mudstone & white siltstone breccia beneath Kupferschiefer (v47b: 48% F2, 18% F3, 33% F4)"
  ),
  stringsAsFactors = FALSE
)

# v47: ALL 4 verified well/borehole groups with ACTUAL INTERPRETED FACIES in `fclass` + orthogonal `bh_type`!
# - Lossiemouth 4 REMOVED (BGS scan proved Jurassic marine oyster shale on Triassic Stotfield Cherty Rock, zero Devonian!)
# - Carse of Delnies (NH85NW1, 194 m alluvial sst + gypsiferous playa), Acharole 8 (ND25SW10, 150 m Caithness Flagstone),
#   and Altnabreac C (NC94SE1, 300 m Strath Halladale granite basement) ADDED from official BGS scans!
# - 14/18a-6 reclassified mixed_lacustrine (453 m red sst/silt over 249 m cyclic shale, 87% F4, 1.7% U>=6.5);
#   13/23b-5 & 13/24-1 confirmed sandstone_fluvial (weathered granite/gneiss-clast breccias & conglomerates!).
v47_extra_wells <- data.frame(
  well = c(
    # Group 1a: Log-audited missing offshore Moray Firth Devonian hydrocarbon wells (19 wells; 13/22a thinned to 3 key biostrat/log reps)
    "12/16-1", "13/19-3", "13/22a-3", "13/22a-5", "13/22a-27",
    "13/23-2", "13/23-3", "13/23b-5", "13/28a-5", "13/28a-7",
    "14/13-3", "14/18-5", "14/18a-6", "14/23a-1", "14/24-1", "14/24a-4",
    "20/04-1", "20/09-2", "20/12-2",
    # Group 1b: Non-overlapping crystalline basement wells (13 wells from BGS [133] + NDR)
    "12/21-3", "13/24a-2", "13/24a-5", "13/29-2", "13/29b-7", "13/30-1",
    "14/26-1", "14/27a-1", "19/04-1", "19/05-1", "20/01-1", "20/06-1", "20/07-2",
    # Group 2: West Orkney Basin deep exploration wells (Permo-Triassic TD; Devonian unreached)
    "202/19-1", "202/18-1",
    # Group 3: Devonian-proving BGS offshore shallow marine boreholes (6 boreholes — NOW FACIES-CLASSIFIED!)
    "BH82/13", "BH82/06", "BH77/06", "BH81/20", "BH71/22", "BH72/17",
    # Group 4: Verified onshore Devonian & basement boreholes (14 boreholes — ALL BGS-SCAN FACIES-CLASSIFIED!)
    "Yesnaby 2", "Warebeth 1", "Mill of Cairston 3", "Cauldhome 1",
    "Dounreay BH1/2", "Altnabreac C", "Lybster-1", "Houstry of Dunn 4", "Acharole 8", "Achanarras 9", "Loch of Yarrows 1",
    "Tain-1", "Carse of Delnies", "Clarkly Hill 1"
  ),
  bh_type = c(
    rep("offshore_hc", 19),
    rep("offshore_hc", 13),
    rep("offshore_hc", 2),
    rep("bgs_offshore_bh", 6),
    rep("onshore_bh", 14)
  ),
  lon = c(
    -2.911, -1.352, -1.712, -1.782, -1.627,
    -1.585, -1.533, -1.418, -1.421, -1.433,
    -0.463, -0.512, -0.456, -0.554, -0.383, -0.313,
    -0.347, -0.343, -0.698,
    -2.948, -1.206, -1.343, -1.337, -1.389, -1.055,
    -0.913, -0.777, -1.278, -1.103, -0.954, -0.933, -0.643,
    -4.357, -4.441,
    -2.869, -2.685, -3.160, -1.905, -2.449, -2.033,
    -3.353, -3.332, -3.290, -2.919,
    -3.746, -3.719, -3.304, -3.367, -3.347, -3.452, -3.181,
    -3.987, -3.949, -3.466
  ),
  lat = c(
    58.430, 58.338, 58.293, 58.302, 58.314,
    58.310, 58.327, 58.264, 58.109, 58.129,
    58.617, 58.368, 58.418, 58.331, 58.296, 58.304,
    57.884, 57.755, 57.664,
    58.298, 58.208, 58.179, 58.103, 58.135, 58.095,
    58.031, 58.040, 57.941, 57.974, 57.933, 57.781, 57.829,
    59.333, 59.379,
    59.715, 59.635, 59.249, 58.859, 57.699, 57.737,
    59.024, 58.960, 58.976, 58.816,
    58.578, 58.365, 58.292, 58.470, 58.463, 58.472, 58.384,
    57.797, 57.581, 57.696
  ),
  fclass = c(
    # 19 offshore HC wells (electrofacies + composite verified!)
    "uors_barren_td", "uors_barren_td", "mixed_lacustrine", "mixed_lacustrine", "mixed_lacustrine",
    "mixed_lacustrine", "mixed_lacustrine", "sandstone_fluvial", "uors_barren_td", "uors_barren_td",
    "uors_barren_td", "eday_only", "mixed_lacustrine", "uors_barren_td", "uors_barren_td", "sandstone_fluvial",
    "eday_only", "sandstone_fluvial", "uors_barren_td",
    # 13 offshore basement wells
    "basement_eroded", rep("basement_high", 12),
    # 2 WOB Permo-Triassic TD wells
    "wob_pt_td", "wob_pt_td",
    # 6 BGS offshore boreholes (ACTUAL FACIES!)
    "mixed_lacustrine", "mixed_lacustrine", "sandstone_fluvial", "uors_barren_td", "sandstone_fluvial", "sandstone_fluvial",
    # 14 onshore boreholes (ACTUAL VERIFIED FACIES from BGS scans & core logs!)
    "mixed_lacustrine", "mixed_lacustrine", "mixed_lacustrine", "eday_only",
    "mixed_lacustrine", "basement_high", "mixed_lacustrine", "mixed_lacustrine", "mixed_lacustrine", "mixed_lacustrine", "mixed_lacustrine",
    "mixed_lacustrine", "sandstone_fluvial", "eday_only"
  ),
  has_orcadia = c(
    FALSE, FALSE, TRUE, TRUE, TRUE,
    TRUE, TRUE, FALSE, FALSE, FALSE,
    FALSE, FALSE, TRUE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE,
    rep(FALSE, 13),
    FALSE, FALSE,
    TRUE, TRUE, FALSE, FALSE, FALSE, FALSE,
    TRUE, TRUE, TRUE, FALSE,
    TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE,
    TRUE, FALSE, FALSE
  ),
  has_strath_rory = c(
    FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, TRUE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, TRUE,
    FALSE, TRUE, FALSE,
    rep(FALSE, 13),
    FALSE, FALSE,
    FALSE, FALSE, TRUE, FALSE, TRUE, TRUE,
    FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,
    TRUE, TRUE, FALSE
  ),
  has_afb = rep(FALSE, 54),
  has_eday_marl = rep(FALSE, 54),
  has_marine_evap = rep(FALSE, 54),
  hit_basement = c(
    rep(FALSE, 19),
    rep(TRUE, 13),
    FALSE, FALSE,
    rep(FALSE, 6),
    FALSE, TRUE, TRUE, FALSE,
    TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, FALSE
  ),
  gr_med_all = c(
    125.6, 27.9, 77.8, 102.0, 111.0,
    89.8, 78.0, 116.8, 112.5, 119.8,
    82.0, 63.8, 78.6, 83.3, NA_real_, 46.1,
    48.6, 40.3, 85.8,
    rep(NA_real_, 35)
  ),
  src = c(
    "Kerr McGee 12/16-1 composite log + v47b: Barren Red Beds (?Lower Carb/Dev; 65.9% F2, U med 1.73 ppm, 0.7% U>=6.5; Orcadia unproved)",
    "13/19-3 biostrat report: TD 1712 m in weathered basic lavas (K-Ar Late Dev/earliest Carb)",
    "13/22a-3 biostrat & v47b (rep of 24-well Captain cluster): 164 m dated Middle Dev (devonicus-naumovii); 49% F4, 27% F2, 23% F3, U max 15.8 ppm",
    "13/22a-5 biostrat & v47b: Upper-Middle Dev cyclic flagstones (84.5% F4, U max 13.7 ppm)",
    "13/22a-27 v47b (E end of Captain cluster): 55% F2, 42% F4, 1% F5, U max 8.3 ppm",
    "13/23-2 composite SWCs 1-15 & v47b: 457 m cyclic red-brown calcareous sst/siltstone/claystone (97% F4, U max 9.0 ppm)",
    "13/23-3 v47b: 97 m cyclic siltstone/mudstone (86% F4, 14% F2, U max 3.3 ppm)",
    "13/23b-5 Stratlab report: 47 m barren red sst/claystone grading to conglomerate with weathered granite clasts (high U=6.7 ppm = granite clasts!)",
    "13/28a-5 v47b: 141 m flat 113 API, low-U (0.9 ppm) undated red basal breccia-mudstone (95% F2) on Ross-Halibut flank",
    "13/28a-7 composite log & v47b: 233 m flat 120 API, low-U (2.2 ppm) undated conglomerate/breccia (69% F2, 31% F4) below Smith Bank Fm",
    "14/13-3 v47b & mudlog: 99 m undated cyclic red-bed sst/mudstone below Carb. (54% F4, 33% F2, 11% F3)",
    "14/18-5 v47b & BGS [133]: 236 m Upper Devonian Buchan Fm sst/siltstone (93% F2, 7% F3)",
    "14/18a-6 SWCs & v47b: 453 m mottled orange-red calcareous sst (2747-3200 m) over 249 m cyclic dark siltstone/shale (3200-3449 m; 87% F4, U max 14.0 ppm, 1.7% U>=6.5)",
    "14/23a-1 composite log & v47b: 265 m non-diagnostic ?Devonian red-brown calcareous sst & siltstone (33% F2, 33% F3, 34% F4)",
    "14/24-1 completion report: 407 m palynologically barren laminated red sandstone (?Devonian)",
    "14/24a-4 v47b: 54 m clean alluvial sandstone (GR med 46 API, 71% <65 API)",
    "20/04-1 palynology & v47b: 189 m dated Frasnian clean fluvial sandstone (64% F3, 35% F2, 88% <65 API)",
    "20/09-2 v47b & BGS [133]: 225 m clean fluvial sandstone (?Fraserburgh UORS; 80% F3, 89% <65 API)",
    "20/12-2 v47b & well summary: 85 m undated (?)Pre-Permian oxic red mudstone/sandstone (63% F2, 34% F3, U med 1.5 ppm)",
    "BGS [133]: Rotliegend conglomerate directly on crystalline ACID basement at 4182 m",
    "BGS [133]: ACID basement beneath Cretaceous (UPAL 0; Ross-Halibut High)",
    "BGS [133]: Dalradian basement beneath Kimmeridge Clay (UPAL 0; Halibut flank)",
    "BGS [133]: Dalradian basement beneath Oxfordian (UPAL 0; Ross-Halibut High)",
    "13/29b-7 completion & tops: Dalradian Supergroup basement at 3258 m",
    "BGS [133]: ACID basement beneath Oxfordian (UPAL 0; Ross-Halibut High)",
    "BGS [133]: ACID basement beneath Kimmeridge Clay (UPAL 0; Ross-Halibut High)",
    "BGS [133]: ACID basement beneath Oxfordian (UPAL 0; Ross-Halibut High)",
    "BGS [133]: ACID basement beneath Oxfordian (UPAL 0; Ross-Halibut S flank)",
    "BGS [133]: ACID basement beneath Oxfordian (UPAL 0; Ross-Halibut High)",
    "BGS [133]: ACID basement beneath Humber Gp (UPAL 0; Ross-Halibut High)",
    "20/06-1 biostrat & SWCs: weathered metamorphic basement at 2455 m beneath basal conglomerate",
    "BGS [133]: ACID basement beneath Zechstein (UPAL 0; Ross-Halibut SE flank)",
    "BP 202/19-1 (1984; TD 3163 m): deepest WOB well (Sula-Sgier Sub-basin); TD in ~2.9 km Permo-Triassic redbeds, Devonian not reached (Bird 2014)",
    "202/18-1 (1991; TD 3103 m): WOB Sula-Sgier Sub-basin exploration well; TD in Permo-Triassic redbeds, Devonian not reached (Bird 2014)",
    "BGS offshore BH82/13 (TD 3.5 m, N of Orkney): very dark grey strongly laminated calcareous Devonian siltstone (Playa / shelf cyclic)",
    "BGS offshore BH82/06 (TD 1.5 m, N of Orkney): dark brownish-purple hard calcareous Devonian mudstone (Playa / shelf cyclic)",
    "BGS offshore BH77/06 / BH77/81 (TD 11.5 m, NW of Westray): ORS Devonian sandstone (Alluvial / marginal sst.)",
    "BGS offshore BH81/20 (TD 11.5 m, East Orkney Basin): pink-grey cross-bedded micaceous arkose (?Late Devonian to Late Jurassic; barren TD)",
    "BGS offshore BH71/22 (TD 20.5 m, offshore Turriff): red conglomeratic coarse Devonian sandstone & minor marl (Alluvial / marginal sst.)",
    "BGS offshore BH72/17 (TD 30.5 m, offshore Fraserburgh): Devonian sandstone & conglomerate (Alluvial / marginal sst.)",
    "BGS HY21NW1 Yesnaby 2 (1972; 281 m): Lower Stromness Flagstone laminated dark-grey calcareous siltstones, stromatolites & syneresis cracks over Yesnaby Sst (Playa / shelf cyclic)",
    "BGS HY20NW1 Warebeth 1 (1972; 258 m): 186 m Lower Stromness Flagstone rhythmite cycles + Sandwick Fish Bed over Warebeth Red Bed Fm on Moine basement (Playa / shelf cyclic)",
    "BGS HY21SE1 Mill of Cairston 3 (1972; 135 m): dark-grey/black carbonate-rich silty mudstones, syneresis cracks & 6 fish-bed horizons (Playa / shelf cyclic)",
    "BGS ND49SE1 Cauldhome 1, South Ronaldsay (1980; 136 m): TD in Upper Givetian Lower Eday Sandstone (flagstones unreached; Eday/UORS TD)",
    "UK Nirex Dounreay BH1/2 (1990-92; TD 1326/960 m): 375-560 m Eifelian Caithness Flagstone Gp (Achanarras at 196/275 m) over Luachair Fm on Moine basement (Playa / shelf cyclic)",
    "BGS NC94SE1 Altnabreac C (1979; 300 m): Strath Halladale granite/granodiorite crystalline basement (Western Upland / Scaraben basement)",
    "BGS ND23SW2 Lybster-1 / L11/24-3 (2008; 3993 m MD): 1123 m TVT Caithness Flagstone cyclic dark-grey siltstones, carbonaceous shales & thin limestones (Playa / shelf cyclic)",
    "BGS ND25SW8 Houstry of Dunn 4 (1974; 208 m): Caithness Flagstone 'Rhythmite type' Fish Bed dark-grey silty mudstones & fine pale sandstones (Playa / shelf cyclic)",
    "BGS ND25SW10 Acharole 8 (1974; 150 m): Caithness Flagstone cyclic dark-grey silty mudstones, syneresis/sun cracks & fish-bed horizons (Playa / shelf cyclic)",
    "BGS ND15SE1 Achanarras 9 (1974; 138 m): Caithness Flagstone laminated siltstone ('fish bed lithology', <1 mm dark/pale rhythmite with pyrite & bitumen; Playa / shelf cyclic)",
    "BGS ND34SW1 Loch of Yarrows 1 (1974; 100 m): Caithness Flagstone cyclic dark-grey silty mudstones, syneresis/sun cracks & 5 fish-bed horizons (Playa / shelf cyclic)",
    "BGS NH88SW1 / L17/06-1 Tain-1 (1988; 1147 m): 331 m Geanies Fm & 265 m Balintore Fm cyclic grey-brown calcareous siltstone/claystone (bitumen/oil shows) + marginal sst (Playa / shelf cyclic)",
    "BGS NH85NW1 Carse of Delnies, Nairn (1999; 194 m): cross-bedded red-brown calcareous fluvial sandstone over arid playa siltstone with 'millet seed' quartz, gypsum 'birdeyes' & basal pebble cgl (Alluvial sst.)",
    "BGS NJ16NW6 Clarkly Hill 1, Burghead (1964; 144 m): Permo-Triassic Hopeman Sst with ventifacts (0-133.5 m) on Upper ORS Rosebrae fluvial sst (133.5-144.2 m; Mid-Dev unreached)"
  ),
  stringsAsFactors = FALSE
)
wells <- bind_rows(wells, new_audited_wells, v47_extra_wells)

cns_src <- rd84(file.path(zbase, "CNS_MF/_13_Devonian_source_rocks.shp"))
nns_src <- rd84(file.path(zbase, "NNS_ESP/_13_Devonian_source_rocks.shp"))
norm_w <- function(x) toupper(gsub("\\s+", "", gsub("-\\s*", "-", trimws(x))))
src_all <- rbind(
  cns_src %>% mutate(well_key = norm_w(well), nsta_src = ifelse(!is.na(present), "source_rock_present", "devonian_oil_stain")) %>%
    select(well_key, nsta_src, nsta_toc = toc, nsta_hi = hydro_inde, nsta_mat = maturity),
  nns_src %>% mutate(well_key = norm_w(well), nsta_src = ifelse(grepl("present", present), "source_rock_present", "thin_or_absent")) %>%
    select(well_key, nsta_src, nsta_toc = toc, nsta_hi = hydro_inde, nsta_mat = maturity)
)
src_df <- st_drop_geometry(src_all) %>% distinct(well_key, .keep_all = TRUE)

wells <- wells %>%
  mutate(well_key = norm_w(well)) %>%
  left_join(src_df, by = "well_key") %>%
  mutate(
    nsta_src = ifelse(is.na(nsta_src), "not_in_nsta_src_table", nsta_src),
    source_group = "BGS_21CXRM_and_NSTA_NDR_Wells",
    dataset_layer = "BGS_21CXRM_and_UK_NDR_PrimaryReports",
    evidence_type = "well_control"
  ) %>%
  select(-well_key)
wells_sf <- st_as_sf(wells, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# ==============================================================================
# LAYER 8: palaeoflow_vectors.geojson
# ==============================================================================
mk_line <- function(m) st_linestring(m)
bird_flow_sf <- bird_pcurr_raw %>%
  filter(!grepl("Axial SSW drainage across NW Orkney", label)) %>%
  mutate(
    flow_type = "fluvial",
    source_group = ifelse(grepl("Shoal High", label), "Bird2014_Astin1990_Speed1999", "Bird2014_Astin1990"),
    dataset_layer = ifelse(grepl("Shoal High", label), "Bird2014_Fig5_6_Speed1999_Fig3_3_6_10", "Bird2014_Fig5_6_Astin1990_Fig5_6"),
    evidence_type = "georeferenced_palaeocurrent",
    source = ifelse(grepl("Shoal High", label),
                    "Bird (2014) Fig. 5-6; Astin (1990) Fig. 6; Speed (1999) Figs. 3-3, 5-28 & 6-10 (NW fan, Sacquoy Sst)",
                    source)
  ) %>%
  select(flow_type, label, source_group, dataset_layer, evidence_type, source)
# Align NW Orkney (North Shoal High?) fan vector cleanly ESE/SE across Westray/Rousay (Speed 1999 Fig. 3-3 & 6-10)
idx_sh <- grep("Shoal High", bird_flow_sf$label)
if (length(idx_sh) == 1) {
  st_geometry(bird_flow_sf)[idx_sh] <- st_sfc(mk_line(matrix(c(-3.62, 59.19, -3.34, 59.12), ncol = 2, byrow = TRUE)), crs = 4326)
}
# Add Speed (1999, Fig. 5-28c & Fig. 6-10) NE Orkney SW-directed terminal-fan drainage (n = 41 Sanday, n = 38 Eday, n = 20 Faray)
# and Donovan (1973, Fig. 2) western Caithness / Dirlot E-directed fluvial drainage off Moine margin
speed_donovan_flow <- rbind(
  st_sf(flow_type = "fluvial", label = "NE Orkney terminal-fan drainage (SW; Sanday/Eday)",
        source_group = "Speed1999", dataset_layer = "Speed1999_Fig5_28_Fig6_10", evidence_type = "published_palaeocurrent",
        source = "Speed (1999, PhD thesis, Figs. 5-28 & 6-10): SW-directed NE terminal fan (Sanday n=41, Eday n=38, Faray n=20)",
        geometry = st_sfc(mk_line(matrix(c(-2.28, 59.43, -2.54, 59.29), ncol = 2, byrow = TRUE)), crs = 4326)),
  st_sf(flow_type = "fluvial", label = "Western Caithness / Dirlot basin-margin drainage (E)",
        source_group = "Donovan1973_1975", dataset_layer = "Donovan1973_Fig2", evidence_type = "published_palaeocurrent",
        source = "Donovan (1973, SJG 9, Fig. 2): E-directed fluvial transport across western Caithness Moine margin at Dirlot",
        geometry = st_sfc(mk_line(matrix(c(-3.88, 58.51, -3.58, 58.52), ncol = 2, byrow = TRUE)), crs = 4326))
)
bird_flow_sf <- rbind(bird_flow_sf, speed_donovan_flow)

palaeoflow_arrows <- rbind(
  bird_flow_sf,
  st_sf(flow_type = "fluvial", label = "Northern Highlands piedmont drainage (N)",
        source_group = "Literature", dataset_layer = "CR16032_Fig26", evidence_type = "published_palaeocurrent",
        source = "Whitbread & Kearsey (2016 CR16032 Fig. 26)",
        geometry = st_sfc(mk_line(matrix(c(-4.26, 58.08, -3.92, 57.97), ncol = 2, byrow = TRUE)), crs = 4326)),
  st_sf(flow_type = "fluvial", label = "Northern Highlands piedmont drainage (S)",
        source_group = "Literature", dataset_layer = "CR16032_Fig26", evidence_type = "published_palaeocurrent",
        source = "Whitbread & Kearsey (2016 CR16032 Fig. 26)",
        geometry = st_sfc(mk_line(matrix(c(-4.44, 57.80, -4.12, 57.69), ncol = 2, byrow = TRUE)), crs = 4326)),
  st_sf(flow_type = "fluvial", label = "Grampian piedmont drainage (W)",
        source_group = "Literature", dataset_layer = "CR16032_Fig26", evidence_type = "published_palaeocurrent",
        source = "Whitbread & Kearsey (2016 CR16032 Fig. 26)",
        geometry = st_sfc(mk_line(matrix(c(-3.35, 57.54, -3.22, 57.74), ncol = 2, byrow = TRUE)), crs = 4326)),
  st_sf(flow_type = "fluvial", label = "Grampian piedmont drainage (E)",
        source_group = "Literature", dataset_layer = "CR16032_Fig26", evidence_type = "published_palaeocurrent",
        source = "Whitbread & Kearsey (2016 CR16032 Fig. 26)",
        geometry = st_sfc(mk_line(matrix(c(-2.55, 57.56, -2.48, 57.76), ncol = 2, byrow = TRUE)), crs = 4326)),
  st_sf(flow_type = "marine",  label = "Late Givetian marine incursion corridor",
        source_group = "Literature", dataset_layer = "Marshall1996_Fig14_CR16032_Fig27", evidence_type = "published_synthesis",
        source = "Marshall et al. (1996 Fig. 14, 2011); Whitbread & Kearsey (2016 CR16032 Fig. 27)",
        geometry = st_sfc(mk_line(matrix(c(-0.62, 58.48, -1.28, 58.46), ncol = 2, byrow = TRUE)), crs = 4326))
)

# ==============================================================================
# WRITE ALL WGS84 GEOJSON LAYERS + UNIFIED GEOPACKAGE!
# ==============================================================================
write_both <- function(obj, layer_name, gpkg_path, append_gpkg = TRUE) {
  gj <- file.path(out_dir, paste0(layer_name, ".geojson"))
  if (file.exists(gj)) file.remove(gj)
  st_write(obj, gj, driver = "GeoJSON", quiet = TRUE)
  st_write(obj, gpkg_path, layer = layer_name, driver = "GPKG",
           append = append_gpkg, delete_layer = TRUE, quiet = TRUE)
  cat(sprintf("Wrote %-36s | n = %3d | %6.1f KB\n",
              paste0(layer_name, ".geojson"), nrow(obj), file.size(gj) / 1024))
}

gpkg <- file.path(out_dir, "Orcadian_Basin_Devonian_GIS.gpkg")
if (file.exists(gpkg)) file.remove(gpkg)

write_both(bgs_coast_scot,          "bgs_coastline_scotland",            gpkg, append_gpkg = FALSE)
write_both(bgs_ors,                 "bgs_ors_outcrops",                  gpkg, append_gpkg = TRUE)
write_both(devonian_faults,         "devonian_faults",                   gpkg, append_gpkg = TRUE)
write_both(structural_elements,     "structural_elements",               gpkg, append_gpkg = TRUE)
write_both(orcadian_facies_domains, "orcadian_facies_domains",           gpkg, append_gpkg = TRUE)
write_both(eday_limit,              "eday_marl_marine_limit",            gpkg, append_gpkg = TRUE)
write_both(orc_ext,                 "top_orcadia_seismic_extent",        gpkg, append_gpkg = TRUE)
write_both(palaeoflow_arrows,       "palaeoflow_vectors",                gpkg, append_gpkg = TRUE)
write_both(wells_sf,                "middle_devonian_wells",             gpkg, append_gpkg = TRUE)

# ==============================================================================
# LAYER 9: onshore_outcrop_benchmarks.geojson (16 classic published Middle Devonian outcrops!)
# ==============================================================================
outcrop_bench_df <- data.frame(
  site = c(
    "Westray (Surrigarth/Noup Head)", "Sanday (Loth Quarry)", "Rousay (Sacquoy Sst)",
    "Flotta (Head of Banks)", "Burray Ness", "Hoxa Head (S. Ronaldsay)",
    "Baligill / Strathy", "Red Point (Sutherland)", "Brims-Dounreay",
    "Dirlot (W Caithness)", "Wick / Sarclet", "Badbea / Berriedale",
    "Edderton / Strath Rory", "Cromarty (Black Isle)", "Buckie / Tynet Burn", "Gamrie / Turriff"
  ),
  lon = c(
    -2.92, -2.55, -3.05, -3.12, -2.90, -2.99,
    -4.00, -3.93, -3.66, -3.50, -3.08, -3.55,
    -4.16, -4.03, -3.01, -2.41
  ),
  lat = c(
    59.30, 59.24, 59.16, 58.83, 58.85, 58.82,
    58.56, 58.57, 58.59, 58.42, 58.44, 58.18,
    57.83, 57.68, 57.66, 57.60
  ),
  fclass = c(
    "mixed_lacustrine", "mixed_lacustrine", "mixed_lacustrine",
    "mixed_lacustrine", "mixed_lacustrine", "mixed_lacustrine",
    "sandstone_fluvial", "sandstone_fluvial", "mixed_lacustrine",
    "mixed_lacustrine", "mixed_lacustrine", "sandstone_fluvial",
    "sandstone_fluvial", "sandstone_fluvial", "sandstone_fluvial", "sandstone_fluvial"
  ),
  source = c(
    "Speed (1999; 4.84% TOC, HI Type I) & Leather (2021; mudcracks/gypsum)",
    "Speed (1999; Loth Quarry RFF cyclic flagstones & SW terminal fan)",
    "Speed (1999; 80 mm Sacquoy Sst pebbles from NW footwall + RFF cycles)",
    "Speed (1999; peak 7.46% TOC highstand laminite within cyclic RFF)",
    "Speed (1999; distal SE Orkney hanging-wall cycles, >10 m OM-rich)",
    "Speed (1999; southern alluvial-fan margin & cyclic RFF flagstones)",
    "Donovan (1975; marginal Baligill Limestones + braided fluvial sst)",
    "Donovan (1975; rocky-shore stromatolite/laminite + N-flowing braided sst)",
    "Donovan (1980; 155.6 m section: 3.9% Assoc. A vs 90.6% C+D playa)",
    "Donovan (1973; Moine basement islands, lee-side stromatolites & flags)",
    "Donovan (1980) & Andrews (2008; cyclic Caithness Flagstones)",
    "Donovan (1973) & BGS Sheet 110 (Badbea Breccia & Scaraben alluvial fan)",
    "Trewin (1986) & BGS CR/16/032 (Edderton Achanarras fish bed in fluvial sst)",
    "Marshall et al. (1996, 2007; Cromarty Achanarras fish bed in alluvial sst)",
    "Donovan (1975; Buckie highstand Beds + Tynet Burn fish bed in alluvial cgl)",
    "Trewin (1986) & BGS 625k (Gamrie fish bed & Turriff Basin alluvial fan/plain)"
  ),
  stringsAsFactors = FALSE
)
outcrop_bench_sf <- st_as_sf(outcrop_bench_df, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
write_both(outcrop_bench_sf,        "onshore_outcrop_benchmarks",        gpkg, append_gpkg = TRUE)

for (lyr in c("regional_givetian_palaeogeography_v24", "regional_givetian_tectonics_v24",
              "regional_givetian_385Ma_globe_v25", "panelA2_frame_385Ma_v25")) {
  fp_gj <- file.path(out_dir, paste0(lyr, ".geojson"))
  if (file.exists(fp_gj)) {
    obj_l <- st_read(fp_gj, quiet = TRUE)
    st_write(obj_l, gpkg, layer = lyr, driver = "GPKG", append = TRUE, delete_layer = TRUE, quiet = TRUE)
    cat(sprintf("Appended %-36s | n = %3d -> GPKG\n", lyr, nrow(obj_l)))
  }
}

cat("\n=== FACIES PROVENANCE BREAKDOWN (v26) ===\n")
fac_summ <- st_drop_geometry(orcadian_facies_domains) %>%
  select(code, facies, source_group, evidence_type)
print(as.data.frame(fac_summ), row.names = FALSE)

cat("\n=== WELL-TO-FACIES FIT AUDIT (v26 SI FRAME: -4.75..-0.28 W, 57.45..59.75 N) ===\n")
vp_d <- st_as_sfc(st_bbox(c(xmin = -4.75, ymin = 57.45, xmax = -0.16, ymax = 59.78), crs = 4326))
w_d  <- wells_sf[lengths(st_intersects(wells_sf, vp_d)) > 0, ]
wj   <- st_join(w_d, orcadian_facies_domains %>% select(mapped_code = code), left = TRUE)
cat(sprintf("Total primary-audited wells inside SI frame: %d\n", nrow(w_d)))
print(table(Well_Class = wj$fclass, Mapped_Belt = wj$mapped_code, useNA = "ifany"))

cat("\n=== CHECK KEY NE & AXIAL WELLS ===\n")
key_w <- wj %>% filter(well %in% c("7/16-1", "14/2-1", "14/4-1", "14/6-1", "14/8-1", "12/13-1", "12/14-1", "12/18-1", "11/25-2", "13/19-1", "13/19-2", "14/19-11"))
print(st_drop_geometry(key_w %>% select(well, lon, lat, fclass, mapped_code)), row.names = FALSE)
cat(sprintf("\nUnified GeoPackage: %s (%.1f KB)\n", gpkg, file.size(gpkg) / 1024))
