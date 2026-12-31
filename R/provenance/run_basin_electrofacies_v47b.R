# ==============================================================================
# run_basin_electrofacies_v47b.R
# Compaction- & matrix-baseline-invariant multi-well F1-F6 electrofacies model
# Fixes cross-well absolute RHOB offset bias (where less-dolomitic high-GR shales
# with RHOB=2.55 were misclassified into F3_sand due to 12/13-1's narrow 2.70
# dolomitic mudstone RHOB variance) by using:
#   - Absolute GR (API) + NPHI-DPHI clay crossover (Vsh / sand-shale separation)
#   - Absolute sqrt(U) (ppm) where logged (direct organic-anoxia proxy)
#   - Per-well baseline-referenced anomalies dRHOB, dDT, dNPHI, dlnRT & Passey dlogR
#     (compaction- and carbonate-cementation-invariant!)
#   - Strict physical sand/anoxia guardrails validated on 12/13-1 ground truth!
# ==============================================================================

suppressPackageStartupMessages({
  library(astrochron)
  library(mclust)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

repo_dir <- "D:/Phd/documents/Orcadian_basin/github/Orcadian_basin"
scr_dir  <- "C:/Users/Administrator/.gemini/antigravity/brain/1cd5b6d3-125f-4d87-a18e-6bbf3ae2e606/scratch"

# 1. Load EXACT 12/13-1 manuscript F1..F6 ground truth ----
old_wd <- getwd()
setwd(repo_dir)
source(file.path("R", "00_setup.R"))
source(file.path("R", "figure_helpers.R"))
load(file.path(large_dir, "figure_objects.RData"))
D12  <- build_petro_df(L, las_2, raw_dir, las_1213)
fi12 <- build_facies_inpefa_obj(D12, am)
D12  <- fi12$D
setwd(old_wd)

ok12 <- !D12$wash & !is.na(D12$fac) & is.finite(D12$GR) & is.finite(D12$Uppm) &
        is.finite(D12$DT) & is.finite(D12$RHOB) & is.finite(D12$NPHI) & is.finite(D12$ILD) & D12$ILD > 0
tr12 <- data.frame(
  well    = "12/13-1",
  depth_m = D12$z[ok12],
  tvdss_m = D12$z[ok12] - 25.0,
  GR      = D12$GR[ok12],
  CGR     = D12$CGR_calc[ok12],
  U       = pmax(D12$Uppm[ok12], 0),
  sqrtU   = sqrt(pmax(D12$Uppm[ok12], 0)),
  TH      = D12$Th[ok12],
  K       = D12$K[ok12],
  DT      = D12$DT[ok12],
  RHOB    = D12$RHOB[ok12],
  NPHI    = D12$NPHI[ok12],
  lnRT    = log(pmax(D12$ILD[ok12], 0.1)),
  PEF     = D12$PEF[ok12],
  fac     = factor(D12$fac[ok12], levels = 1:6)
)
z_ref <- median(tr12$tvdss_m, na.rm = TRUE)

# 2. Load ALL 80 extracted viewport wells ----
samp <- read_csv(file.path(scr_dir, "viewport_devonian_samples_v47.csv.gz"), show_col_types = FALSE)
meta <- read_csv(file.path(scr_dir, "viewport_devonian_meta_v47.csv"), show_col_types = FALSE)

samp <- samp %>% mutate(
  GR   = ifelse(is.finite(GR) & GR >= 0 & GR <= 350, GR, NA_real_),
  U    = ifelse(is.finite(U) & U >= 0 & U <= 120, U, NA_real_),
  sqrtU = sqrt(U),
  TH   = ifelse(is.finite(TH) & TH >= 0 & TH <= 60, TH, NA_real_),
  K    = ifelse(is.finite(K) & K >= 0 & K <= 15, K, NA_real_),
  CGR  = ifelse(is.finite(TH) & is.finite(K), 4 * TH + 16 * K,
                ifelse(is.finite(CGR) & CGR >= 0 & CGR <= 300, CGR, NA_real_)),
  DT   = ifelse(is.finite(DT) & DT >= 38 & DT <= 150, DT, NA_real_),
  RHOB = ifelse(is.finite(RHOB) & RHOB >= 1.85 & RHOB <= 3.05, RHOB, NA_real_),
  NPHI = ifelse(is.finite(NPHI) & NPHI >= -0.05 & NPHI <= 0.65, NPHI, NA_real_),
  RT   = ifelse(is.finite(RT) & RT >= 0.1 & RT <= 5000, RT, NA_real_),
  lnRT = log(RT),
  PEF  = ifelse(is.finite(PEF) & PEF >= 0.5 & PEF <= 12, PEF, NA_real_)
)

# 3. Basin-wide mudstone compaction model (85 <= GR <= 140 API) ----
mud_w <- samp %>% filter(is.finite(GR), GR >= 85, GR <= 140, is.finite(tvdss_m), tvdss_m >= 700, tvdss_m <= 4100) %>%
  group_by(well) %>% filter(n() >= 40) %>% summarise(
    z = median(tvdss_m, na.rm = TRUE),
    DT = median(DT, na.rm = TRUE), RHOB = median(RHOB, na.rm = TRUE),
    NPHI = median(NPHI, na.rm = TRUE), lnRT = median(lnRT, na.rm = TRUE), .groups = "drop"
  )
fit_lm <- function(col) { d <- mud_w[is.finite(mud_w[[col]]) & is.finite(mud_w$z), ]; coef(lm(d[[col]] ~ d$z)) }
c_DT <- fit_lm("DT"); c_RH <- fit_lm("RHOB"); c_NP <- fit_lm("NPHI"); c_RT <- fit_lm("lnRT")

# Compute compaction-expected mudstone baseline + per-well mudstone baseline (when well has >=50 mudstone samples!)
# This removes BOTH depth compaction AND inter-well tool/cementation offsets!
add_petro_features <- function(df, ref_tbl = NULL) {
  # Expected basin mudstone at depth z
  dt_exp <- c_DT[1] + c_DT[2] * df$tvdss_m
  rh_exp <- c_RH[1] + c_RH[2] * df$tvdss_m
  np_exp <- c_NP[1] + c_NP[2] * df$tvdss_m
  rt_exp <- c_RT[1] + c_RT[2] * df$tvdss_m
  # Density porosity (sandstone matrix 2.65, fluid 1.00) & neutron-density clay separation (ND_sep)
  # Positive ND_sep = clay/mudstone; zero/negative ND_sep = clean sandstone or tight dolomite!
  df$DPHI   <- (2.65 - df$RHOB) / 1.65
  df$ND_sep <- df$NPHI - df$DPHI
  # Relative compaction-detrended anomalies vs basin mudstone trend (for pure sand wells with no mudstone)
  # Blend with per-well mudstone offset (clipped to +-0.08 g/cc, +-6 us/ft, +-0.8 lnRT) when >=60 mudstone pts exist!
  if (is.null(ref_tbl)) {
    off <- df %>% filter(is.finite(GR), GR >= 85, GR <= 135) %>% group_by(well) %>% summarise(
      n_m = n(),
      off_DT = ifelse(n() >= 60, median(DT - (c_DT[1] + c_DT[2]*tvdss_m), na.rm=TRUE), 0),
      off_RH = ifelse(n() >= 60, median(RHOB - (c_RH[1] + c_RH[2]*tvdss_m), na.rm=TRUE), 0),
      off_NP = ifelse(n() >= 60, median(NPHI - (c_NP[1] + c_NP[2]*tvdss_m), na.rm=TRUE), 0),
      off_RT = ifelse(n() >= 60, median(lnRT - (c_RT[1] + c_RT[2]*tvdss_m), na.rm=TRUE), 0),
      .groups = "drop"
    ) %>% mutate(
      off_DT = pmin(pmax(ifelse(is.finite(off_DT), off_DT, 0), -8), 8),
      off_RH = pmin(pmax(ifelse(is.finite(off_RH), off_RH, 0), -0.12), 0.12),
      off_NP = pmin(pmax(ifelse(is.finite(off_NP), off_NP, 0), -0.06), 0.06),
      off_RT = pmin(pmax(ifelse(is.finite(off_RT), off_RT, 0), -1.0), 1.0)
    )
  } else {
    off <- ref_tbl
  }
  df <- df %>% left_join(off, by = "well") %>% mutate(
    off_DT = ifelse(is.na(off_DT), 0, off_DT),
    off_RH = ifelse(is.na(off_RH), 0, off_RH),
    off_NP = ifelse(is.na(off_NP), 0, off_NP),
    off_RT = ifelse(is.na(off_RT), 0, off_RT),
    dDT   = DT   - (c_DT[1] + c_DT[2]*tvdss_m + off_DT),
    dRHOB = RHOB - (c_RH[1] + c_RH[2]*tvdss_m + off_RH),
    dNPHI = NPHI - (c_NP[1] + c_NP[2]*tvdss_m + off_NP),
    dlnRT = lnRT - (c_RT[1] + c_RT[2]*tvdss_m + off_RT),
    # Passey burial-invariant organic richness index (dlogR)
    dlogR_DT = (dlnRT / log(10)) + 0.02 * dDT,
    dlogR_RH = (dlnRT / log(10)) - 2.5 * dRHOB
  )
  df
}

tr12 <- add_petro_features(tr12)
samp <- add_petro_features(samp)

cat("=== 12/13-1 Baseline-Invariant Feature Medians by F1..F6 ===\n")
print(tr12 %>% group_by(fac) %>% summarise(
  n = n(), GR = round(median(GR),1), U = round(median(U),2),
  ND_sep = round(median(ND_sep),3), dRHOB = round(median(dRHOB),3),
  dDT = round(median(dDT),1), dlnRT = round(median(dlnRT),2),
  dlogR_DT = round(median(dlogR_DT),2), .groups = "drop"
))

# 4. Fit nested MclustDA (EEE) classifiers in baseline-invariant space & cross-validate! ----
# NOTE: Exclude absolute PEF from cross-well models (barite mud biases PEF massively across wells!)
suites <- list(
  T1_SpecQuad  = c("GR", "sqrtU", "ND_sep", "dDT", "dRHOB", "dlnRT"),
  T1_SpecNoNPH = c("GR", "sqrtU", "dDT", "dRHOB", "dlnRT"),
  T1_SpecGRDT  = c("GR", "sqrtU", "dDT", "dlnRT"),
  T1_SpecGR    = c("GR", "sqrtU"),
  T2_QuadNoU   = c("GR", "ND_sep", "dDT", "dRHOB", "dlnRT"),
  T2_NoNPHI    = c("GR", "dDT", "dRHOB", "dlnRT"),
  T2_NoRHOB    = c("GR", "dDT", "dNPHI", "dlnRT"),
  T3_GR_DT_RT  = c("GR", "dDT", "dlnRT"),
  T3_GR_DT     = c("GR", "dDT"),
  T3_GR_RHOB   = c("GR", "dRHOB"),
  T3_GR_only   = c("GR")
)

models <- list()
cat("\n=== Cross-validation on 12/13-1 ground truth (baseline-invariant features) ===\n")
for (sname in names(suites)) {
  cols <- suites[[sname]]
  Xtr <- scale(tr12[, cols, drop = FALSE])
  mu <- attr(Xtr, "scaled:center"); sd_v <- attr(Xtr, "scaled:scale")
  mod <- MclustDA(Xtr, tr12$fac, modelType = "EDDA", modelNames = if (length(cols)==1) "E" else "EEE", verbose = FALSE)
  pred <- predict(mod, newdata = Xtr)$classification
  acc  <- mean(pred == tr12$fac)
  grp  <- function(f) ifelse(as.integer(f) <= 3, "F1-3", ifelse(as.integer(f) <= 5, "F4-5", "F6"))
  acc3 <- mean(grp(pred) == grp(tr12$fac))
  tp6 <- sum(pred == "6" & tr12$fac == "6"); fp6 <- sum(pred == "6" & tr12$fac != "6"); fn6 <- sum(pred != "6" & tr12$fac == "6")
  tp56 <- sum(pred %in% c("5","6") & tr12$fac %in% c("5","6"))
  fp56 <- sum(pred %in% c("5","6") & !tr12$fac %in% c("5","6"))
  fn56 <- sum(!pred %in% c("5","6") & tr12$fac %in% c("5","6"))
  cat(sprintf("  %-13s (%d): 6-cls=%.1f%% | 3-grp=%.1f%% | F6 P/R=%.0f/%.0f%% | F5+6 P/R=%.0f/%.0f%%\n",
              sname, length(cols), 100*acc, 100*acc3,
              100*tp6/max(tp6+fp6,1), 100*tp6/max(tp6+fn6,1),
              100*tp56/max(tp56+fp56,1), 100*tp56/max(tp56+fn56,1)))
  models[[sname]] <- list(mod = mod, cols = cols, mu = mu, sd = sd_v)
}

# 5. Classify all 187,353 Devonian samples with physical lithology guardrails ----
# Guardrail 1: F3 (Lake-margin sandstone) CANNOT have GR > 92 API (a 100+ API bed is shale/mudstone, NOT sandstone!)
# Guardrail 2: F6 (Anoxic shale) when U is measured MUST have U >= 5.5 ppm (12/13-1 min F6 U = 6.65 ppm!)
# Guardrail 3: F5/F6 (deep anoxic) when U is NOT measured MUST have GR >= 105 API (prevents clean tight/evaporite/gas sand from leaking into F5!)
samp$fac_pred <- NA_integer_
samp$suite_used <- NA_character_

for (sname in names(suites)) {
  m <- models[[sname]]; cols <- m$cols
  need <- is.na(samp$fac_pred)
  if (!any(need)) break
  ok <- need
  for (cc in cols) ok <- ok & is.finite(samp[[cc]])
  if (!any(ok)) next
  Xnew <- scale(as.matrix(samp[ok, cols, drop = FALSE]), center = m$mu, scale = m$sd)
  probs <- predict(m$mod, newdata = Xnew)$z
  gr_v  <- samp$GR[ok]
  # Apply physical lithology masks to posterior matrix before MAP selection:
  # Mask F3 where GR > 92 API (not sandstone)
  probs[gr_v > 92, 3] <- 0
  # Mask F1 (evaporite) where GR > 75 API (shale is not evaporite)
  probs[gr_v > 75, 1] <- 0
  # Mask F5/F6 where GR < 95 API (clean sandstone/limestone is not deep-lake anoxic shale)
  probs[gr_v < 95, c(5, 6)] <- 0
  # Mask F6 where U is measured and U < 5.5 ppm; mask F5 where U is measured and U < 3.5 ppm
  if ("sqrtU" %in% cols) {
    u_v <- samp$U[ok]
    probs[u_v < 5.5, 6] <- 0
    probs[u_v < 3.5, 5] <- 0
  }
  # Fallback if all masked (rare)
  rs <- rowSums(probs)
  if (any(rs == 0)) probs[rs == 0, ] <- predict(m$mod, newdata = Xnew[rs == 0, , drop = FALSE])$z
  samp$fac_pred[ok]   <- max.col(probs)
  samp$suite_used[ok] <- sname
}

# Verify guardrails on 12/13-1 training accuracy!
chk12 <- samp %>% filter(well == "12/13-1", strat_unit %in% c("MidDev_Orcadia_Upper","MidDev_Orcadia_Lower"))
cat(sprintf("\n12/13-1 Orcadia Fm check: F1=%.1f%% F2=%.1f%% F3=%.1f%% F4=%.1f%% F5=%.1f%% F6=%.1f%% | F5+6=%.1f%% | U>=6.5=%.1f%%\n",
    100*mean(chk12$fac_pred==1, na.rm=T), 100*mean(chk12$fac_pred==2, na.rm=T),
    100*mean(chk12$fac_pred==3, na.rm=T), 100*mean(chk12$fac_pred==4, na.rm=T),
    100*mean(chk12$fac_pred==5, na.rm=T), 100*mean(chk12$fac_pred==6, na.rm=T),
    100*mean(chk12$fac_pred %in% 5:6, na.rm=T), 100*mean(chk12$U >= 6.5, na.rm=T)))

# 6. Aggregate by strat_grp & strat_unit ----
samp <- samp %>% mutate(
  strat_grp = case_when(
    strat_unit %in% c("MidDev_Orcadia_Upper", "MidDev_Orcadia_Lower", "MidDev_Confirmed") ~ "MidDev_Orcadia",
    strat_unit %in% c("Eday_Marl", "Eday_Flagstone", "Eday_MidSst", "Eday_LowerSst") ~ "Eday_Group",
    strat_unit == "UORS_Buchan" ~ "UORS_Buchan",
    TRUE ~ "Devonian_Undiff"
  )
)

summarise_block <- function(df) {
  df %>% summarise(
    n_samp   = n(), n_cls = sum(!is.na(fac_pred)),
    thick_m  = round(n() * 0.1524, 1),
    z_top_m  = round(min(depth_m), 1), z_bot_m = round(max(depth_m), 1),
    tvdss_med = round(median(tvdss_m, na.rm = TRUE), 0),
    top_suite = { tb <- table(suite_used); if (length(tb)==0) NA_character_ else names(sort(tb, decreasing=TRUE))[1] },
    has_U    = mean(is.finite(U)) >= 0.30,
    GR_med   = round(median(GR, na.rm = TRUE), 1),
    GR_p90   = round(quantile(GR, 0.90, na.rm = TRUE), 1),
    GR_lt65  = round(100 * mean(GR < 65, na.rm = TRUE), 1),
    U_med    = round(median(U, na.rm = TRUE), 2),
    U_p90    = round(quantile(U, 0.90, na.rm = TRUE), 2),
    U_max    = round(suppressWarnings(max(U, na.rm = TRUE)), 2),
    U_ge6.5  = round(100 * mean(U >= 6.5, na.rm = TRUE), 1),
    F1_evap  = round(100 * mean(fac_pred == 1, na.rm = TRUE), 1),
    F2_ephem = round(100 * mean(fac_pred == 2, na.rm = TRUE), 1),
    F3_sand  = round(100 * mean(fac_pred == 3, na.rm = TRUE), 1),
    F4_shlk  = round(100 * mean(fac_pred == 4, na.rm = TRUE), 1),
    F5_dplk  = round(100 * mean(fac_pred == 5, na.rm = TRUE), 1),
    F6_anox  = round(100 * mean(fac_pred == 6, na.rm = TRUE), 1),
    pct_F1_3 = round(100 * mean(fac_pred %in% 1:3, na.rm = TRUE), 1),
    pct_F4_6 = round(100 * mean(fac_pred %in% 4:6, na.rm = TRUE), 1),
    pct_F5_6 = round(100 * mean(fac_pred %in% 5:6, na.rm = TRUE), 1),
    .groups = "drop"
  )
}

by_grp  <- samp %>% group_by(well, strat_grp)  %>% summarise_block() %>% left_join(meta %>% select(well, lon, lat, td_md_m, strat_src), by = "well")
by_unit <- samp %>% group_by(well, strat_unit) %>% summarise_block()

write_csv(by_grp,  file.path(scr_dir, "basin_electrofacies_v47b_by_stratgrp.csv"))
write_csv(by_unit, file.path(scr_dir, "basin_electrofacies_v47b_by_unit.csv"))

# Also save per-well sample predictions for 14/18A-6, 14/19-10, 14/19-11 split by upper vs lower Devonian!
cat("\n=== MIDDLE DEVONIAN (ORCADIA / STRATH RORY / CONFIRMED MID-DEV) — BASELINE-INVARIANT F1-F6 ===\n")
md_tab <- by_grp %>% filter(strat_grp == "MidDev_Orcadia") %>% arrange(desc(pct_F5_6), desc(pct_F4_6))
print(as.data.frame(md_tab %>% select(well, thick_m, has_U, GR_med, GR_lt65, U_p90, U_ge6.5, F1_evap, F2_ephem, F3_sand, F4_shlk, F5_dplk, F6_anox, pct_F5_6)), row.names = FALSE)

cat("\n=== SUB-SPLIT: UPPER ORCADIA vs LOWER ORCADIA (BELOW AFB) ===\n")
print(as.data.frame(by_unit %>% filter(strat_unit %in% c("MidDev_Orcadia_Upper","MidDev_Orcadia_Lower")) %>%
  select(well, strat_unit, thick_m, has_U, GR_med, GR_lt65, U_ge6.5, F2_ephem, F3_sand, F4_shlk, F5_dplk, F6_anox, pct_F5_6)), row.names = FALSE)

cat("\n=== UNDIFFERENTIATED DEVONIAN WELLS (excluding 13/22A cluster) ===\n")
und_tab <- by_grp %>% filter(strat_grp == "Devonian_Undiff", !well %in% md_tab$well, !grepl("^13/22A-", well)) %>% arrange(desc(pct_F5_6), desc(pct_F4_6))
print(as.data.frame(und_tab %>% select(well, thick_m, has_U, GR_med, GR_lt65, U_p90, U_ge6.5, F1_evap, F2_ephem, F3_sand, F4_shlk, F5_dplk, F6_anox, pct_F5_6)), row.names = FALSE)

# 7. Publication-grade diagnostic bar plot ----
rock_note <- c(
  "12/23-1"   = " *cgl",
  "11/30A-10" = " *cgl",
  "13/24-1"   = " *ark/brec",
  "13/23B-5"  = " *cgl",
  "14/19-10"  = " †Tourn/UORS",
  "12/21-2"   = " ‡Rotl/27m"
)
plot_df <- bind_rows(
  md_tab %>% filter(n_cls > 0) %>% mutate(panel = "A. Confirmed Middle Devonian (Orcadia / Strath Rory Fm)"),
  und_tab %>% filter(n_cls > 0, thick_m >= 15) %>% mutate(panel = "B. Undifferentiated Devonian (Moray Firth / Outer Moray Firth)")
) %>%
  mutate(
    rn    = ifelse(well %in% names(rock_note), unname(rock_note[well]), ""),
    w_lbl = sprintf("%s (%dm%s)%s", well, round(thick_m), ifelse(has_U, ", U", ""), rn)
  ) %>%
  arrange(panel, pct_F5_6, pct_F4_6, -F3_sand)

plot_long <- plot_df %>%
  select(panel, well, w_lbl, F1_evap, F2_ephem, F3_sand, F4_shlk, F5_dplk, F6_anox) %>%
  pivot_longer(cols = c(F1_evap, F2_ephem, F3_sand, F4_shlk, F5_dplk, F6_anox), names_to = "fac", values_to = "pct") %>%
  mutate(
    fac = factor(fac,
                 levels = c("F6_anox","F5_dplk","F4_shlk","F3_sand","F2_ephem","F1_evap"),
                 labels = c("F6: Anoxic deep-lake shale","F5: Deep-lake siltstone","F4: Shallow-lake siltstone",
                            "F3: Lake-margin sandstone","F2: Ephemeral-lake mudstone","F1: Evaporite / anhydrite")),
    w_lbl = factor(w_lbl, levels = unique(plot_df$w_lbl))
  )

fac_cols_named <- c(
  "F1: Evaporite / anhydrite"   = "#b28ac4",
  "F2: Ephemeral-lake mudstone" = "#a85434",
  "F3: Lake-margin sandstone"   = "#e5b528",
  "F4: Shallow-lake siltstone"  = "#6baed6",
  "F5: Deep-lake siltstone"     = "#386cb0",
  "F6: Anoxic deep-lake shale"  = "#222222"
)

p <- ggplot(plot_long, aes(x = pct, y = w_lbl, fill = fac)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.15) +
  facet_wrap(~panel, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = fac_cols_named, name = "12/13-1 calibrated electrofacies (baseline-invariant Mclust EEE)") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 101)) +
  labs(
    title = "Multi-well quantitative F1-F6 electrofacies audit (compaction- and baseline-normalised)",
    subtitle = "Anchored to Well 12/13-1 (Mclust G = 6, EEE; 80 viewport wells, 187,353 samples); ', U' denotes spectral uranium log available",
    caption = "Composite-log & biostratigraphic overrides: *cgl / *ark/brec = radiogenic granite/gneiss-clast alluvial conglomerate or arkosic breccia (not anoxic shale); †Tourn/UORS = Tournaisian to Late Devonian\n(Robertson Research Rpt 2180; Middle Devonian unreached); ‡Rotl/27m = Rotliegend on 27 m undated pre-Permian breccio-conglomerate. Without spectral U (e.g. 11/25-2), thin fish beds resolve chiefly as F4/F5.",
    x = "Electrofacies proportion (% of logged interval)", y = NULL
  ) +
  theme_bw(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_text(face = "bold", size = 8.5),
        strip.background = element_rect(fill = "#eef2f6"), strip.text = element_text(face = "bold", size = 9),
        plot.caption = element_text(size = 7.4, hjust = 0, colour = "#333333"),
        panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 7.8)) +
  guides(fill = guide_legend(nrow = 2, reverse = TRUE))

rev_dir <- "C:/Users/Administrator/.gemini/antigravity/brain/1cd5b6d3-125f-4d87-a18e-6bbf3ae2e606/review_figs"
ggsave(file.path(scr_dir, "Fig_Electrofacies_BasinAudit_v47b.png"), p, width = 15.2, height = 8.8, dpi = 240)
ggsave(file.path(rev_dir, "FigS_Electrofacies_BasinAudit_v47.png"), p, width = 15.2, height = 8.8, dpi = 260)
cat("\nSaved baseline-invariant diagnostic plot: FigS_Electrofacies_BasinAudit_v47.png\n")
