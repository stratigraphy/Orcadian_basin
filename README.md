# Orcadian Basin: astrochronology of well 12/13-1

R scripts, input data, precomputed test outputs and figures for

> Arts, M., Omar, H., Boukhalfa, D., Darimont, L., Huygh, J.J.C. and Maurice, M. Astronomical pacing of the Middle
> Devonian Orcadian Lake: an astrochronology for well 12/13-1, Inner Moray Firth. Manuscript.

- Code and data (this repository): https://doi.org/10.5281/zenodo.XXXXXXX
- Large figure-object cache (separate Zenodo data record): https://doi.org/10.5281/zenodo.YYYYYYY

The DOIs are filled in after the first GitHub release and the upload of the data record (see "Archiving" below).

## Contents

| Folder | What it holds |
|---|---|
| `R/` | All scripts, numbered in the order they were run (see below). `00_setup.R` holds the folders, file names, formation tops and the LAS reader used by every script; `figure_helpers.R` the figure devices and drawing helpers. |
| `data/` | Final age model of well 12/13-1 (`12-13-1_age_model_final_full.csv`: depth, floating time, sedimentation rate, tracked 405-kyr period), the AstroGeoFit rate guide used to bound the ridge search, published precession-constant and Earth-Moon constraints (`published_k_constraints.csv`) and the gamma-ray series, age model and sensitivity tests of well 11/25-2 ST1 (`well_11-25-2/`). |
| `data/raw/` | Place for the wireline-log files from the National Data Repository (not redistributed; see `data/raw/README.md`). |
| `data_large/` | Place for `figure_objects.RData` (713 MB) from the separate Zenodo data record (see `data_large/README.md`). |
| `results/` | Precomputed outputs used by the figures: TimeOpt noise calibrations and family-wise p (`timeopt_noise/`), precession-constant window and null tests (`k_window_test/`), age-model tests and alternative age models (`age_model_tests/`), red-noise wavelet simulations (`wavelet_rednoise_sqrtU.rds`) and Supplementary Tables 1-2 (`si_tables/`). |
| `figures/` | Figures 1-9 (PDF and PNG) and Supplementary Figures 1-13 (PNG; Figs 6-8, 11 and 12 also PDF). |

## Scripts

Run every script from the repository root, e.g. `Rscript R/08_figures_main.R`.

| Script | Purpose | Paper | Output |
|---|---|---|---|
| `01_age_model.R` | Final age model: power-following 405-kyr ridge in the depth CWT of square-root uranium | Methods, Fig. 5 | `results/age_model/` |
| `02_timeopt_noise.R` | Same-rate noise calibration of TimeOpt (rate history of a minimal tuning, Taner 40.5-81 m in depth; AR(1) and power-law noise) | Fig. 4 | `results/timeopt_noise/` |
| `03_family_wise_p.R` | Family-wise p of the rate-history calibration (minimum-p method) | Results, Fig. 4 | `results/timeopt_noise/family_wise_p.csv` |
| `04_k_window_test.R` | Precession constant k: window-shift and red-noise null tests | Fig. 7, Suppl. section 5 | `results/k_window_test/` |
| `05_age_model_tests.R` | Astronomical tests of the nine age models | Suppl. Table 2 | `results/age_model_tests/` |
| `06_well_11-25-2.R` | 405-kyr ridge tracking and sensitivity tests in well 11/25-2 ST1 | Suppl. Fig. 13 | `results/well_11-25-2/` |
| `08_figures_main.R` | Figures 2-7 and 9 and Supplementary Figs 6-8, 11 and 12; builds the figure-object cache when it is missing | Figs 2-7, 9 | `figures/` |
| `09_figures_si.R` | Supplementary Figures 2-5, 9, 10 and 13 and Supplementary Tables 1-2 | Supplementary material | `figures/`, `results/si_tables/` |
| `10_figure_s1_wells.R` | Supplementary Fig. 1: gamma-ray and uranium logs of 12 Inner Moray Firth wells hung on the Achanarras fish bed (tops of Marshall et al. 2019); rebuilds `data/neighbour_wells/S1_logs.csv` from the NDR LAS files when their folder is given | Suppl. Fig. 1 | `figures/` |

`08_figures_main.R` loads `data_large/figure_objects.RData` when present (about 30 s). Without it, the script rebuilds all
analysis objects from the logs in `data/raw/` and the files in `data/` and `results/`, and saves the cache; this takes
much longer (the DYNOT and lag-1 null tests run on all available cores). Figures 1 and 8 are artwork (H. Omar) that
the scripts never redraw; the published versions are in `figures/`. Supplementary Fig. 1 is drawn by
`10_figure_s1_wells.R` from the log extract in `data/neighbour_wells/`.

### Reproducibility

The precomputed files in `results/` and `data/` are the ones used in the paper. Rerunning with WaverideR 0.6.0:

- `02_timeopt_noise.R` and `04_k_window_test.R` reproduce the published outputs exactly (seeded noise series; checked
  on the first noise series of every calibration and all observed-record results).
- `03_family_wise_p.R` gives the published family-wise p = 0.29 for rates of 3 cm/kyr and above (rates below
  3 cm/kyr are left out because record and noise fits are close to zero there).
- `05_age_model_tests.R` reproduces durations, k and peak counts of all nine age models; the amplitude-modulation
  surrogate p-values vary between runs (random surrogates).
- `08_figures_main.R` without the cache (rebuild from the logs, about 13 min on two cores) reproduces every object of
  `figure_objects.RData`, including the DYNOT null test, except the windowed lag-1 noise simulations, whose
  correlations with sedimentation rate differ by up to 0.02 (Monte Carlo); AstroGeo22 values differ by less than
  1e-5 (relative).
- `01_age_model.R` gives 4984 kyr instead of 5004 kyr (0.4%) and `06_well_11-25-2.R` 3021 kyr instead of 2996 kyr
  (0.8%) for the Achanarras fish bed to top Mey Subgroup in well 11/25-2 ST1, with sensitivity runs of 2975-3160 kyr
  (published 2934-3382 kyr). The analyses were run with an earlier development version of WaverideR; the reruns
  write to new files and leave the published age models in `data/` unchanged.

## Software

- R (tested with 4.3.3) with [astrochron](https://CRAN.R-project.org/package=astrochron) (1.8 or later).
- [WaverideR](https://github.com/stratigraphy/WaverideR) 0.6.0 or later (GitHub commit 64f26ec, 7 November 2026).
  The CRAN release (0.4.1) lacks `test_tuned`, `dynot`, `earthmoon_state` and `astrogeo22`:

```r
install.packages(c("remotes", "astrochron"))
remotes::install_github("stratigraphy/WaverideR")
```


Parallel code uses PSOCK clusters and runs on Windows, macOS and Linux.

## Data sources

- Wireline logs of wells 12/13-1 and 11/25-2 ST1: North Sea Transition Authority National Data Repository
  (https://ndr.nstauthority.co.uk), see `data/raw/README.md`. The LAS files are not redistributed;
  `data/well_11-25-2/well_11-25-2ST1_GR_NDR_MD.csv` is the gamma-ray series of well 11/25-2 ST1 extracted from them.
- Formation tops of well 12/13-1 and the Achanarras fish bed in well 11/25-2 ST1: Marshall et al. (2019, table 2).
- Subgroup boundaries and cycle thicknesses of well 11/25-2 ST1: Andrews et al. (2016), shifted by +57.4 m to
  measured log depth.
- Published precession-constant, Earth-Moon distance and length-of-day estimates: see the `reference` column of
  `data/published_k_constraints.csv`; AstroGeo22 (Farhat et al. 2022) through WaverideR.

## Archiving

This repository is archived on Zenodo through the GitHub-Zenodo integration: every GitHub release creates a new Zenodo
version with its own DOI under one concept DOI. Metadata are in `.zenodo.json` and `CITATION.cff`. The 713-MB
figure-object cache is too large for GitHub and is archived as a separate Zenodo data record.

## Licence

Code, data and figures in this repository are released under the Creative Commons Attribution 4.0 International
licence (CC BY 4.0; see `LICENSE`). The wireline logs remain subject to the terms of the National Data Repository.
