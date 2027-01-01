# Orcadian Basin: astrochronology of well 12/13-1

R scripts, open GIS layers, input data, precomputed test outputs and editable figures for

> Arts, M., Omar, H., Darimont, L., Huygh, J.J.C., Maurice, M. and Boukhalfa, D. Astronomical pacing of the Middle
> Devonian Orcadian Lake system (well 12/13-1, offshore UK/Scotland). Manuscript (*Scottish Journal of Geology*).

- Code, open GIS and editable figures (this repository): https://doi.org/10.5281/zenodo.XXXXXXX
- Large figure-object cache (separate Zenodo data record): https://doi.org/10.5281/zenodo.YYYYYYY

The DOIs are filled in upon the first GitHub release and upload of the companion Zenodo data record (see "Archiving" below).

## Quick start: generate and edit all 30 figures

Every figure in the main article (`Fig01` to `Fig09`) and Supplementary Information (`FigS01` to `FigS21`) is reproduced from a single entry point as a **600-dpi PNG**, an **editable UTF-8 SVG** (`svglite(..., fix_text_size = FALSE)` or pure-vector SVG so all text, strokes and polygons remain directly editable in Inkscape, Adobe Illustrator or Affinity Designer) and a **vector PDF** (`cairo_pdf` / Inkscape):

```bash
# 1. Install all required R packages (CRAN + WaverideR >= 0.6.0 from GitHub)
Rscript R/install_packages.R

# 2. Regenerate all 30 editable figures (PNG + SVG + PDF) and Supplementary Tables 1-2
Rscript R/run_all_figures.R --editable

# Optional: rebuild only selected figures, or include 600-dpi LZW TIFFs
Rscript R/run_all_figures.R --editable --only=Fig01,Fig08,Fig09,FigS18
Rscript R/run_all_figures.R --formats=png,svg,pdf,tif --dpi=600
```

On Windows PowerShell you can also run `.\generate_all_figures.ps1` (with optional `-Only`, `-Formats` and `-Dpi` parameters). Pure-vector SVG figures (`Fig01_setting`, `Fig08_lake_model`, `FigS20_basin_well_control`) export their companion PDF and PNG via Inkscape (if installed) or the `rsvg` package.

## Contents

| Folder | What it holds |
|---|---|
| `R/` | All analysis and figure scripts, plus the master runner (`run_all_figures.R`), package installer (`install_packages.R`), shared setup (`00_setup.R`), unified multi-format export helpers (`figure_helpers.R`) and GIS/multi-well provenance scripts (`R/provenance/`). |
| `data/` | Tracked period (m) curves of the 405-kyr eccentricity cycle (`12-13-1_tracked_405_manual.csv` and `well_11-25-2/11-25-2_tracked_405_manual.csv`), final age model of well 12/13-1 (`12-13-1_age_model_final_full.csv`), published precession-period and Earth-Moon constraints (`published_k_constraints.csv`), well 11/25-2 ST1 series (`well_11-25-2/`), neighbouring-well correlation extract (`neighbour_wells/`), multi-well electrofacies summary (`basin_electrofacies_summary.csv`), open GIS layers (`data/gis/Orcadian_Basin_Devonian_GIS.gpkg` + `modern_coast_385Ma.json`), and base lake-model vector artwork (`data/artwork/Lake_setting_base.svg`). |
| `data/raw/` | Place for the wireline-log LAS files from the NSTA National Data Repository (not redistributed; see `data/raw/README.md`). |
| `data_large/` | Place for `figure_objects.RData` from the companion Zenodo data record (see `data_large/README.md`). |
| `results/` | Precomputed outputs used by the figures: TimeOpt noise calibrations and family-wise p (`timeopt_noise/`), precession-period window and null tests (`k_window_test/`), age-model tests and alternative age models (`age_model_tests/`), red-noise wavelet simulations (`wavelet_rednoise_sqrtU.rds`) and Supplementary Tables 1-2 (`si_tables/`). |
| `figures/` | All 9 main figures (`Fig01_setting` to `Fig09_events`) and all 21 Supplementary figures (`FigS01_correlation_AFB` to `FigS21_electrofacies_basin_audit`) in PNG, editable SVG and vector PDF formats. |

## Scripts

Run every script from the repository root, e.g. `Rscript R/run_all_figures.R --editable`.

| Script | Purpose | Manuscript target | Output |
|---|---|---|---|
| `install_packages.R` | Install CRAN dependencies and `WaverideR >= 0.6.0` | Setup | R library |
| `run_all_figures.R` | Master runner regenerating all 30 figures (`--editable`, `--only`, `--formats`, `--dpi`) | All 30 figures | `figures/`, `results/si_tables/` |
| `01_age_model.R` | Final age model: interactive tracking of the period (m) of the 405-kyr eccentricity cycle in the depth CWT (`track_period` -> `completed_series` -> `noLow` -> `curve2time`) of square-root uranium | Methods, Fig. 5 | `results/age_model/` |
| `02_timeopt_noise.R` | Same-rate noise calibration of TimeOpt (constant-rate and minimal 40.5-81 m Taner rate histories; AR(1) and power-law noise) | Fig. 5 A, B; SI 3 | `results/timeopt_noise/` |
| `03_family_wise_p.R` | Family-wise p of the constant-rate and minimal-tuning TimeOpt calibrations (minimum-p method) | Results, SI 3 | `results/timeopt_noise/family_wise_p.csv` |
| `04_k_window_test.R` | Axial precession period P_k: window-shift and red-noise null tests | SI 6, Fig. S17 | `results/k_window_test/` |
| `05_age_model_tests.R` | Astronomical evaluation of the nine candidate age models | SI 4, Table S1 | `results/age_model_tests/` |
| `06_well_11-25-2.R` | Tracking the period (m) of the 405-kyr eccentricity cycle in the depth CWT and sensitivity tests in well 11/25-2 ST1 | SI 7, Fig. S19 | `results/well_11-25-2/` |
| `08_figures_main.R` | Main Figs 2-7 and 9; Supplementary Figs 7-10, 17 and 18; rebuilds `figure_objects.RData` when absent | Figs 2-7, 9; Figs S7-S10, S17-S18 | `figures/` |
| `09_figures_si.R` | Supplementary Figs 2-6, 11-16 and 19; exports `TableS1_age_models.csv` and `TableS2_band_power_dynot.csv` | Figs S2-S6, S11-S16, S19; Tables S1-S2 | `figures/`, `results/si_tables/` |
| `10_figure_s1_wells.R` | Supplementary Fig. 1: 12-well Inner Moray Firth correlation hung on the Achanarras fish bed | Fig. S1 | `figures/` |
| `11_fig01_and_si20_maps.R` | Pure-vector GIS builder for Main Fig. 1 (3-panel setting, stratigraphy and facies) and Supplementary Fig. 20 (structural framework and 95-well control) | Fig. 1; Fig. S20 | `figures/` |
| `12_fig08_lake_model.R` | Pure-vector builder for Main Fig. 8 (conceptual astronomical lake model with 385 Ma globes) | Fig. 8 | `figures/` |
| `13_fig_s21_electrofacies_audit.R` | Multi-well quantitative F1-F6 electrofacies audit across the Moray Firth and Orcadian Basin | Fig. S21 | `figures/` |

### Canonical figure mapping

| Main figures | Supplementary figures (1-11) | Supplementary figures (12-21) |
|---|---|---|
| `Fig01_setting` | `FigS01_correlation_AFB` | `FigS12_lag1_dynot` |
| `Fig02_logs` | `FigS02_crossplots` | `FigS13_water_balance_stacks` |
| `Fig03_crossplots` | `FigS03_lithology` | `FigS14_stage_regimes_power` |
| `Fig04_pca_facies` | `FigS04_mrca` | `FigS15_electrofacies_stratigraphy` |
| `Fig05_age_model` | `FigS05_mrca_matrix` | `FigS16_inpefa_hierarchy` |
| `Fig06_cycles_time` | `FigS06_qc_compaction_dlr` | `FigS17_precession_k` |
| `Fig07_phase_synthesis` | `FigS07_age_model` | `FigS18_earthmoon_illustrative` |
| `Fig08_lake_model` | `FigS08_long_cycles` | `FigS19_well_11-25-2` |
| `Fig09_events` | `FigS09_cwt_accessory` | `FigS20_basin_well_control` |
| | `FigS10_cwt_petrophysics` | `FigS21_electrofacies_basin_audit` |
| | `FigS11_proxies_time` | |

### Reproducibility

The precomputed files in `results/` and `data/` are the ones reported in the manuscript (exact session metadata recorded in `SESSION_INFO.txt`). With `data_large/figure_objects.RData` present, `Rscript R/run_all_figures.R --editable` regenerates all 30 figures in PNG, SVG and PDF formats within ~2 minutes. Without `figure_objects.RData`, `08_figures_main.R` rebuilds the cache from the raw NDR LAS files in `data/raw/` (the reported precession-period evaluation `20.80 +/- 0.97 kyr` in `results/age_model_tests/age_model_tests_full_merged.rds`, Table S1 and Figs S17-S18 was computed with `WaverideR 0.7.0`, whereas the 20,000-realisation window-shift and red-noise null archive in `results/k_window_test/` was computed with `WaverideR 0.6.0`).

## Software

- R 4.3+ (tested on R 4.4.1; see `SESSION_INFO.txt`).
- CRAN packages: `astrochron`, `mclust`, `sf`, `dplyr`, `tidyr`, `readr`, `ggplot2`, `jsonlite`, `svglite`, `ragg`, `png`, `tiff`, `remotes`.
- `WaverideR` (>= 0.6.0) from GitHub (`stratigraphy/WaverideR`).
- Optional: Inkscape (for rasterising pure-vector SVGs `Fig01_setting`, `Fig08_lake_model` and `FigS20_basin_well_control` to 600-dpi PNG/PDF; `rsvg` acts as fallback).

## Data sources and licences

- Wireline logs of wells 12/13-1, 11/25-2 ST1 and Moray Firth wells: North Sea Transition Authority National Data Repository (https://ndr.nstauthority.co.uk; not redistributed, see `data/raw/README.md`).
- Open GIS layers (`data/gis/Orcadian_Basin_Devonian_GIS.gpkg`): BGS DiGMapGB-625 & 21CXRM (Open Government Licence v3.0), NSTA Open Data (OGL v3.0), NGU 1:250k Bedrock (CC BY 4.0), Kocsis & Scotese (2021, CC BY 4.0) and Natural Earth 1:50m (Public Domain); see `data/gis/README.md`.
- Formation tops: Marshall et al. (2019, Table 2); well 11/25-2 ST1 subgroup boundaries: Andrews et al. (2016).
- Code, open GIS layers and figures in this repository are released under the Creative Commons Attribution 4.0 International licence (CC BY 4.0; see `LICENSE`).
