# Flow-Path Reuse and Dependency-Preserving Tiling for Sediment Connectivity Computation over Large DEMs

Analysis code, experiment scripts and compact evidence for the revised manuscript
(Remote Sensing, remotesensing-4769718).

The repository contains the full-domain and tiled IC implementations, the
multi-resolution application pipeline, the paired timing and memory benchmarks,
the revision experiments E1–E7, the 12-scene RT1 checks, and the final figure
scripts. Original elevation rasters, land-cover rasters and full run logs are
not redistributed because of size and license constraints; the data products
and official releases are identified below.

## Repository layout

- `src/gullyconn/` — core package: D8 routing, Priority-Flood conditioning, Horn
  slope, M0/M1/M2/M3/M4/M4-opt IC implementations, threshold selection,
  land-cover weights and experiment configuration.
- `experiments/application_multires/` — standalone multi-resolution application
  pipeline (12.5/30/90/500 m), including `run_multires_experiment.py`, `run_ic.py`,
  the 12-scene configs, tests and protocol/validation notes.
- `experiments/fair_timing/` — paired M0–M4 timing and sampled-RSS benchmark,
  including per-repeat threading and memory records.
- `experiments/tiling_errors/` — 12.5 m M3/M4 tile-width error rerun.
- `experiments/controlled_grid_product/` — grid-spacing vs product-effect control.
- `experiments/RT1/` — 12-scene RT1 checks: tolerance audit, hotspot/bootstrap
  checks, paired M4/M4-opt checks and the optimized M4 helper.
- `experiments/E1_第二研究区/` … `experiments/E7_SedInConnect/` — revision
  experiments E1–E7, grouped by experiment:
  - E1: second study region (Hailiutu) and real land-cover weights;
  - E2: PyGeoprocessing component comparison and small semantic tests;
  - E3: input-extent chain (B0, 5–30 km) and archived-scenario reproduction;
  - E4: tolerance/component audit;
  - E5: hotspot rules and 500 m spatial-block bootstrap;
  - E6: threshold/network statistics and application IC/hotspots;
  - E7: SedInConnect 3.2.0 tool-level comparison.
- `experiments/buffer_convergence/` and `experiments/c11_check/` — earlier
  benchmark checks retained for provenance.
- `figures/` — final scripts and compact data for the 17 manuscript/revision
  figures (main 1–10, supplementary S1–S6, response R1-1); generated PDF/PNG
  outputs are written under `figures/figures/` and are not committed.
- `evidence/` — compact CSV/JSON/Markdown evidence:
  - E1–E7 and RT1 folders, with an `evidence/README.md` index;
  - `evidence/baseline/` — baseline benchmark evidence;
  - S10/S14/S15 tables and E1–E6 summaries.

## Data releases

The manuscript uses:

- FABDEM V1-2, DOI: https://doi.org/10.5523/bris.s5hqmjcdj8yo2ibzi9b4ew3sn
- MERIT DEM v1.0.3
- HydroSHEDS v1.1
- HydroBASINS v1c
- 2022 YRCC_LPLC land-cover product
- ASF ALOS PALSAR RTC_HI_RES (RT1) ancillary elevation products (scene list in
  `evidence/S10_ALOS_RTC_scenes.md` and the manuscript Supplementary Table S10)

ASF data are subject to the provider's data-use terms and are not redistributed
here. The 12.5 m compilation is the auxiliary DEM distributed with the 12 ASF
RTC products. All analyses that depend on this input were rerun; independent
30/90/500 m experiments were retained as designed.

## Environment

The core package requires Python 3.10+ and the packages in `requirements.txt`
(NumPy, SciPy, Numba, rasterio, GeoPandas, pandas, Matplotlib, psutil,
PyYAML, pyproj, Pillow, affine). `ArcPy` is required only for the optional
preprocessing script `src/gullyconn/arcpy_preprocess.py`. The revision scripts
E1–E7 and the map figures were run with the ArcGIS Pro Python environment. The
repository does not bundle the third-party `pygeoprocessing` or `sedinconnect`
packages.

No script contains a machine-specific data path. Set the following environment
variables before running:

```powershell
$env:GULLYCONN_DATA_ROOT = "path/to/DEM"          # required
$env:GULLYCONN_OUTPUT_ROOT = "path/to/work"       # optional output root
$env:GULLYCONN_LANDUSE_ROOT = "path/to/landuse"   # optional; default: DATA_ROOT/../landuse
$env:ARCGIS_HOME = "path/to/ArcGISPro"            # optional; E2 DLL lookup
```

`GULLYCONN_DATA_ROOT` must contain the raster/result tree described in
`DATA_LAYOUT.md`. Scripts default their result directories below
`$GULLYCONN_DATA_ROOT/返修/本轮执行` when `GULLYCONN_OUTPUT_ROOT` is unset.
The 12-scene configs use `${GULLYCONN_DATA_ROOT}` and
`${GULLYCONN_OUTPUT_ROOT}` directly.

## Running

1. Install dependencies: `pip install -r requirements.txt`.
2. Set the environment variables above and prepare the local data layout.
3. Application pipeline:

   ```powershell
   cd experiments/application_multires
   python run_multires_experiment.py --config config.12scene.大流域.yml
   ```

4. Timing benchmark:

   ```powershell
   python experiments/fair_timing/fair_timing.py `
       "data/small.tif|12.5m_Small" "data/medium.tif|12.5m_Middle" `
       "data/large.tif|12.5m_Large" --repeats 5 --out-dir results/rt1
   ```

5. Revision experiments E1–E7 are run from their own folders; all use the same
   environment variables. Figure regenerated outputs go to `figures/figures`
   (or `FIGURE_OUT`).

## Verification notes

- E3 uses the land-cover-valid domain and reports the B0-minus-30 km paired
  difference as negative (`-0.00132`); the archived scenario is reproduced to
  floating-point precision, not bitwise exactly.
- E6 uses the land-cover-valid domain; the original application run that
  included 1,385 land-cover-invalid cells is preserved in the author's working
  records, not in this repository. The corrected 1.0T application IC agrees
  with the archived `adaptive_base` output (RMSE about 1.3e-7).
- E7 SedInConnect 3.2.0 uses D8 downslope and D-infinity upslope routing and a
  1.0 slope cap, whereas this study uses D8 in both directions. E7 is therefore
  a tool-level comparison, not a same-rule equivalence test. Common finite
  coverage is 18.99% of M1's finite IC count; own-domain and common-domain P90
  hotspot Jaccard values are 0.208 and 0.394, respectively.
- The 12-scene timing benchmark records five repeats per method and samples
  peak RSS every 10 ms; the paper uses medians, not a single maximum.
- The 17 final figures are supplied as scripts and plotting data. The local
  final working copy also contains the rendered PDF/PNG outputs.
