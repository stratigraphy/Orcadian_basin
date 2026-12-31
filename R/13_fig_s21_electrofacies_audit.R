# Supplementary Fig. 21: Multi-well quantitative F1-F6 electrofacies audit across the Moray Firth and Orcadian Basin ####
# Run from the repository root: Rscript R/13_fig_s21_electrofacies_audit.R
# Inputs: data/basin_electrofacies_summary.csv (derived from 80 viewport wells via R/provenance/run_basin_electrofacies_v47b.R).
# Output: figures/FigS21_electrofacies_basin_audit (PNG, editable SVG and vector PDF).

source(file.path("R", "00_setup.R"))
source(file.path("R", "figure_helpers.R"))
need_pkg("dplyr")
need_pkg("tidyr")
need_pkg("readr")
need_pkg("ggplot2")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})

if (should_draw("FigS21_electrofacies_basin_audit")) {
  by_grp <- read_csv(file.path(data_dir, "basin_electrofacies_summary.csv"), show_col_types = FALSE)
  md_tab <- by_grp %>%
    filter(strat_grp == "MidDev_Orcadia") %>%
    arrange(desc(pct_F5_6), desc(pct_F4_6))
  und_tab <- by_grp %>%
    filter(strat_grp == "Devonian_Undiff", !well %in% md_tab$well, !grepl("^13/22A-", well)) %>%
    arrange(desc(pct_F5_6), desc(pct_F4_6))

  rock_note <- c(
    "12/23-1"   = " *Orc+cgl",
    "11/30A-10" = " *Orc+cgl",
    "13/24-1"   = " *ark/brec",
    "13/23B-5"  = " *cgl",
    "14/19-10"  = " \u2020Tourn/UORS",
    "12/21-2"   = " \u2021op.Rotl/M19"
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
    pivot_longer(cols = c(F1_evap, F2_ephem, F3_sand, F4_shlk, F5_dplk, F6_anox),
                 names_to = "fac", values_to = "pct") %>%
    mutate(
      fac = factor(fac,
                   levels = c("F6_anox", "F5_dplk", "F4_shlk", "F3_sand", "F2_ephem", "F1_evap"),
                   labels = c("F6: Anoxic deep-lake shale", "F5: Deep-lake siltstone", "F4: Shallow-lake siltstone",
                              "F3: Lake-margin sandstone", "F2: Ephemeral-lake mudstone", "F1: Evaporite / anhydrite")),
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
    scale_fill_manual(values = fac_cols_named,
                      name = "12/13-1 calibrated electrofacies (baseline-invariant Mclust EEE)") +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 101)) +
    labs(
      title = "Multi-well quantitative F1-F6 electrofacies audit (compaction- and baseline-normalised)",
      subtitle = "Anchored to Well 12/13-1 (Mclust G = 6, EEE; 80 viewport wells, 187,353 samples); ', U' denotes spectral uranium log available",
      caption = paste0(
        "Composite-log & BGS overrides: *Orc+cgl = Orcadia Fm (102 m, NTG 0.18 in 11/30A-10, BGS CR/16/035; condensed Orcadia/AFB with attenuated old GR in 12/23-1, BGS CR/16/032\n",
        "& Marshall et al. 2019) over basal radiogenic granitic conglomerate; *cgl / *ark/brec = radiogenic granite/gneiss-clast conglomerate or breccia (not anoxic shale);\n",
        "\u2020Tourn/UORS = Tournaisian to Late Devonian (NSTA Rpt 2180); \u2021op.Rotl/M19 = operator composite log picks Rotliegend over 27 m pre-Permian (Marshall et al. 2019 reassign 614 m to Mid. Devonian)."
      ),
      x = "Electrofacies proportion (% of logged interval)", y = NULL
    ) +
    theme_bw(base_size = 10.0) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 9.0),
      legend.text = element_text(size = 8.8),
      strip.background = element_rect(fill = "#eef2f6"),
      strip.text = element_text(face = "bold", size = 9.5),
      plot.caption = element_text(size = 8.6, hjust = 0, colour = "#222222", lineheight = 1.15),
      panel.grid.major.y = element_blank(),
      axis.text.y = element_text(size = 8.2)
    ) +
    guides(fill = guide_legend(nrow = 2, reverse = TRUE))

  # 15.2 x 9.1 in at 300 dpi = 4560 x 2730 px (>720 effective dpi at A4 print width, within 25 MP Google Docs limit)
  export_ggplot("FigS21_electrofacies_basin_audit", p, w_in = 15.2, h_in = 9.1, dpi = 300)
}
