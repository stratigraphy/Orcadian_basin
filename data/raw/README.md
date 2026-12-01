# Wireline logs (not redistributed)

The scripts read two LAS files from the North Sea Transition Authority National Data Repository
(https://ndr.nstauthority.co.uk). Download them (free registration) and place them in this folder under these names:

| Well | File | Used by |
|---|---|---|
| 12/13-1 | `12_13-_1_jwl_JWL_FILE_1679409.las` (spectral gamma ray URAN, THOR, POTA, GR and density, neutron, sonic, resistivity, PEF, SP, caliper) | `01_age_model.R`, `02`-`05`, `08_figures_main.R` (cache rebuild) |
| 11/25-2 ST1 | `11_25-_2_jwl_JWL_FILE_304169562.las` (GR, merged ISF-BHC runs, 0.5-ft sampling) | `06_well_11-25-2.R` |

Depths in the LAS files are in feet and are converted to metres (x 0.3048) by the scripts. The record of well 12/13-1
starts at 2744.4 m (top Eday Marl Formation) and ends at 3389.3 m.
