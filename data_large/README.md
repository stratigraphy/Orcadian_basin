# Figure-object cache (separate Zenodo data record)

`figure_objects.RData` (713 MB) holds every analysis object drawn by `R/08_figures_main.R` and `R/09_figures_si.R`
(tuned series, wavelet transforms, filters, band power, cross-plot data, k tests, alternative age models, lag-1 and
DYNOT null tests, multi-scale rolling-window correlations, well 11/25-2 ST1). It is too large for GitHub.

Download it from the Zenodo data record https://doi.org/10.5281/zenodo.YYYYYYY and place it in this folder as
`figure_objects.RData` (md5 c5bd29999669dfb7a3d6af0a69d9dad8). Without it, `R/08_figures_main.R` rebuilds the cache from
the logs in `data/raw/`.
