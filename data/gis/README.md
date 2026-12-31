# Open GIS Layers (`Orcadian_Basin_Devonian_GIS.gpkg`)

All vector layers required to reproduce **Figure 1** (`Fig01_setting`), **Figure 8** (`Fig08_lake_model`) and **Supplementary Fig. 20** (`FigS20_basin_well_control`) are bundled in the unified OGC GeoPackage `Orcadian_Basin_Devonian_GIS.gpkg` (WGS 84, EPSG:4326) alongside `modern_coast_385Ma.json` and `fault_provenance_summary.csv`.

## Layers and Open Data Licences

| Layer | Description | Primary source & licence |
|---|---|---|
| `bgs_coastline_scotland`, `bgs_ors_outcrops` | Onshore Scotland coastline and Lower/Middle/Upper Old Red Sandstone bedrock outcrops | BGS DiGMapGB-625 (Open Government Licence v3.0) |
| `devonian_faults`, `structural_elements`, `top_orcadia_seismic_extent`, `eday_marl_marine_limit`, `ukcs_wide_devonian_faults` | Devonian fault network, structural highs/sub-basins, Top Orcadia seismic extent and Eday Marl limit | BGS 21CXRM Palaeozoic Project & NSTA Open Data (Open Government Licence v3.0); WOB/Orkney syntheses (Bird et al. 2015; Dichiarante et al. 2020; Wilson et al. 2010) |
| `orcadian_facies_domains`, `palaeoflow_vectors` | Eifelian-Givetian Walther's-Law depositional facies domains and palaeodrainage vectors | Synthesised from audited well/borehole logs, onshore outcrops and published facies atlases (see `R/provenance/build_orcadian_gis_v53.R`) |
| `middle_devonian_wells`, `onshore_outcrop_benchmarks` | 100 audited offshore/onshore wells & boreholes and 16 onshore outcrop control points | NSTA NDR, BGS GeoIndex Onshore/Offshore Boreholes (OGL v3.0), Marshall et al. (2019), Speed (1999), Trewin & Thirlwall (2002) |
| `regional_givetian_facies`, `regional_givetian_tectonics`, `regional_givetian_385Ma`, `panelA2_frame_385Ma`, `panelA2_corners_385Ma` | Multi-atlas NW Europe Givetian palaeogeography (present-day and rotated to 385 Ma) | Synthesised from Ziegler (1990), Marshall & Hewett (2003), Doornenbal & Stevenson (2010), Boulvain et al. (2011), NGU 1:250k Bedrock (CC BY 4.0) |
| `ks2021_385Ma_CM`, `ks2021_385Ma_CS` | Global 385 Ma continental margins and coastlines | Kocsis & Scotese (2021, *Earth-Science Reviews* 215, 103563; CC BY 4.0) |
| `ne_50m_europe_coast` | Modern European coastline reference clipped to NW Europe | Natural Earth 1:50m (Public Domain) |
| `modern_coast_385Ma.json` | Modern coastlines rotated to 385 Ma (Scotese & Wright 2018 rotation model) | GPlates / PALEOMAP (CC BY 4.0) |
