# Final figure scripts

This directory contains the final scripts and compact plotting data for the
17 figures used in the manuscript and response:

- Main manuscript: Figure 1–10
- Supplementary Materials: Figure S1–S6
- Response letter appendix: Figure R1-1

The Times/legend/map tweaks are consolidated here. Rendered PDF/PNG files are
written to `figures/figures/` when the scripts are run; those outputs are not
committed. The complete local final working copy also contains the rendered
files.

## Directory layout

- `scripts/` — final plotting scripts
- `data/` — current plotting data, including the updated 12.5 m run
- `scripts/figure_common.py` — helper for the Times-tweaked scripts
- `scripts/figure_common_base.py` — helper for the non-Times-tweaked scripts

Some scripts also read large project rasters/results below
`GULLYCONN_DATA_ROOT` (for example `result_*`, `FABDEM`, or
`返修/本轮执行`); those inputs are intentionally not duplicated in the
repository.

## Figure → script mapping

| Figure | Script |
|---|---|
| Figure 1 | `scripts/charts.py` (with `terrain.py` if slope ECDFs are regenerated) |
| Figure 2 | `scripts/Fig01_Framework.py` |
| Figure 3 | `scripts/Fig02_BlockSensitivity.py` |
| Figure 4 | `scripts/Fig03_Timing.py` |
| Figure 5 | `scripts/Fig04_BlockCost.py` |
| Figure 6 | `scripts/Fig05_Thresholds.py` |
| Figure 7 | `scripts/Fig06_Weights.py` |
| Figure 8 | `scripts/Fig07_ThresholdSensitivity.py` |
| Figure 9 | `scripts/Fig08_CrossGrid.py` |
| Figure 10 | `scripts/spatial.py` (imports `charts.py`) |
| Figure S1 | `scripts/make_FigS1.py` |
| Figure S2–S5 | `scripts/make_S_figures.py` |
| Figure S6 | `scripts/make_FigS6.py` |
| Figure R1-1 | `scripts/D2_chart.py` |

## Run notes

From the repository root:

```powershell
$py = "path/to/ArcGISPro/python.exe"
$env:GULLYCONN_DATA_ROOT = "path/to/DEM"
$env:FIGURE_DATA = "$PWD/figures/data"
$env:FIGURE_OUT = "$PWD/figures/figures"
& $py "figures/scripts/Fig01_Framework.py"
```

Use the ArcGIS Pro Python environment; the small `.venv_figures` environment
used during drafting lacks pandas/rasterio and cannot run the map/S-figure
scripts. `Fig03_Timing.py` and `Fig04_BlockCost.py` are the Times-tweaked
versions and write to `figures/figures` by themselves.
