# Flow-Path Reuse and Dependency-Preserving Tiling for Sediment Connectivity Computation over Large DEMs

Analysis code, benchmark scripts and compact evidence for the revised manuscript

**Flow-Path Reuse and Dependency-Preserving Tiling for Sediment Connectivity Computation over Large DEMs** (Remote Sensing, manuscript remotesensing-4769718).

The repository contains the full-domain and tiled IC implementations used in the manuscript and the revision experiments E1–E7. Original elevation rasters, land-cover rasters and full run logs are not redistributed because of size and license constraints; the data products and official releases are identified below.

## Contents

- `src/gullyconn/` — core package: D8 routing, Priority-Flood conditioning, Horn slope, M0/M1/M2/M3/M4/M4-opt IC implementations, threshold selection, land-cover weights and experiment configuration.
- `experiments/` — available benchmark/configuration scripts and compact evidence from the baseline code.
- `revision/scripts/` — revision scripts E1–E7:
  - E1: second study region (Hailiutu) and real land-cover weights;
  - E2: PyGeoprocessing component comparison and small semantic tests;
  - E3: input-extent chain (B0, 5–30 km) and archived-scenario reproduction;
  - E4: tolerance/component audit;
  - E5: hotspot rules and 500 m spatial-block bootstrap;
  - E6: threshold/network statistics and application IC/hotspots;
  - E7: SedInConnect 3.2.0 tool-level comparison.
- `revision/evidence/` — compact CSV/JSON/Markdown evidence, including the corrected E6 application results and the E7 coverage/P90 diagnostics.
- `revision/figures/` — scripts for the redrawn/revised figures (Figure 1 lower panel, Figure 10, Figures S1–S6), with Times New Roman text and STIX math.

## Data releases

The manuscript uses:

- FABDEM V1-2, DOI: https://doi.org/10.5523/bris.s5hqmjcdj8yo2ibzi9b4ew3sn
- MERIT DEM v1.0.3
- HydroSHEDS v1.1
- HydroBASINS v1c
- 2022 YRCC_LPLC land-cover product
- ASF ALOS PALSAR RTC_HI_RES (RT1) ancillary elevation products (scene list in `revision/evidence/S10_ALOS_RTC_scenes.md` and the manuscript Supplementary Table S10)

ASF data are subject to the provider's data-use terms and are not redistributed here. The 12.5 m compilation is the auxiliary DEM distributed with the ASF RTC products, not a separately generated DEM.

## Environment

The core package requires Python 3.10+ and the packages in `requirements.txt` (NumPy, SciPy, Numba, rasterio, GeoPandas, pandas, Matplotlib, psutil, PyYAML). `ArcPy` is required only for the optional preprocessing script `src/gullyconn/arcpy_preprocess.py`. The revision scripts E1–E7 were run with the ArcGIS Pro Python environment because they use rasterio/GeoPandas/NumPy; the repository does not bundle the third-party `pygeoprocessing` or `sedinconnect` packages.

## Running

1. Install dependencies: `pip install -r requirements.txt`.
2. Put the input DEM/land-cover/boundary data under a local data root. The core scripts use repository-relative paths; the revision scripts retain the original `D:\实验\DEM` path at the top and should be pointed to the local data root before running.
3. For the core package, add `src/` to `PYTHONPATH` and import `gullyconn.ic_core`. The comparison scripts in `experiments/` expose their arguments through `--help`.
4. Revision outputs are in `revision/evidence/`; the scripts are the exact versions used for the final revision.

## Notes on the revision

- E3 uses the land-cover-valid domain and reports the B0-minus-30 km paired difference as negative (`-0.00132`); the archived scenario is reproduced to floating-point precision, not bitwise exactly.
- E6 uses the land-cover-valid domain; the original application run that included 1,385 land-cover-invalid cells is preserved in the author's working records, not in this repository. The corrected 1.0T application IC agrees with the archived `adaptive_base` output (RMSE about 1.3e-7).
- E7 SedInConnect 3.2.0 uses D8 downslope and D-infinity upslope routing and a 1.0 slope cap, whereas this study uses D8 in both directions. E7 is therefore a tool-level comparison, not a same-rule equivalence test. Common finite coverage is 18.99% of M1's finite IC count; own-domain and common-domain P90 hotspot Jaccard values are 0.208 and 0.394, respectively.
- Figure 1 retains the original China/Dali panels and redraws the lower Hailiutu panel; Figure 10 is the six-panel revision.
