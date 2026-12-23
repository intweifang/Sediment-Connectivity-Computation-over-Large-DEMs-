# Experiment code index

Scripts are grouped by experiment. All scripts use environment variables for
machine-specific inputs; see the repository [README](../README.md) and
[DATA_LAYOUT.md](../DATA_LAYOUT.md).

| Group | Directory | Purpose |
|---|---|---|
| Multi-resolution application | `application_multires/` | Full standalone 12.5/30/90/500 m application pipeline; includes 12-scene configs, tests, protocol and validation notes |
| Fair timing | `fair_timing/` | Paired M0–M4 runtime, sampled-RSS and threading benchmark |
| Tiling errors | `tiling_errors/` | 12.5 m M3/M4 tile-width error rerun |
| Grid vs product control | `controlled_grid_product/` | Same-source resampling control and four-product common-grid comparison |
| RT1 checks | `RT1/` | 12-scene tolerance, hotspot/bootstrap, paired M4/M4-opt and optimized M4 helpers |
| E1 | `E1_第二研究区/` | Second study region (Hailiutu) and real land-cover weights |
| E2 | `E2_成熟工具对照/` | PyGeoprocessing component comparison and small semantic tests |
| E3 | `E3_输入范围/` | Input-extent chain (B0, 5–30 km) and archived-scenario reproduction |
| E4 | `E4_容差核查/` | Tolerance/component audit |
| E5 | `E5_热点敏感性/` | Hotspot rules and 500 m spatial-block bootstrap |
| E6 | `E6_河网阈值/` | Threshold/network statistics and application IC/hotspots |
| E7 | `E7_SedInConnect/` | SedInConnect 3.2.0 tool-level comparison |
| Baseline benchmarks | `buffer_convergence/`, `c11_check/` | Earlier benchmark checks retained for provenance |

The `application_multires/` directory is a self-contained copy of the
multi-resolution pipeline so it can be run without importing `src/gullyconn`.
The revision scripts use the package under `src/gullyconn`.

Third-party packages `pygeoprocessing` and `sedinconnect` are not bundled.

## Shared environment

```powershell
$env:GULLYCONN_DATA_ROOT = "path/to/DEM"
$env:GULLYCONN_OUTPUT_ROOT = "path/to/work"
```

E1–E7 default their outputs to
`$GULLYCONN_DATA_ROOT/返修/本轮执行/<experiment>`. The RT1 scripts that read
their working directory follow the layout in `DATA_LAYOUT.md`.
