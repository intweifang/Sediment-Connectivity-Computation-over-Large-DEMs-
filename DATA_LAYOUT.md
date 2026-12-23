# Local data-root layout

The repository does not redistribute original rasters or licensed products.
Set `GULLYCONN_DATA_ROOT` to a local directory with the layout below. Directory
names follow the author's original working tree so that the final revision
scripts can run without embedded machine paths.

```text
<GULLYCONN_DATA_ROOT>/
├── data2/
│   └── merge.tif                         # 12-scene RT1 12.5 m mosaic (large domain variant)
├── 大中小流域实验数据/
│   ├── 小流域/
│   │   ├── dem_30m.tif
│   │   ├── dem_90m.tif
│   │   ├── dem_500m.tif
│   │   ├── landuse.tif
│   │   └── 边界_albers.shp
│   ├── 中流域/ ...
│   └── 大流域/ ...
├── 30m/30m.tif
├── 90m/90m.tif
├── 12.5m/12.5m_clip.tif
├── landuse/2022landuse.tif               # baseline land-cover raster
├── FABDEM/LP1_DEM_Project.tif
├── result_小流域/
├── result_中流域/
├── result_大流域/
├── 12景RT1_重跑_20261222/
│   ├── inputs/
│   ├── code/
│   └── 大流域|中流域|小流域/
└── 返修/
    └── 本轮执行/
        ├── E1_第二研究区/
        ├── E3_输入范围/
        ├── E4_容差核查/
        ├── E5_热点敏感性/
        ├── E6_河网阈值/
        └── E7_SedInConnect/
```

## Environment variables

- `GULLYCONN_DATA_ROOT` (required): the root shown above.
- `GULLYCONN_OUTPUT_ROOT` (optional): default
  `<GULLYCONN_DATA_ROOT>/返修/本轮执行`.
- `GULLYCONN_LANDUSE_ROOT` (optional): class-5 land-cover raster root; default
  `<GULLYCONN_DATA_ROOT>/../landuse`. It should contain
  `2022_landcover.tif`.
- `ARCGIS_HOME` (optional): ArcGIS Pro installation root used by E2 to add the
  `bin` directory to the DLL search path when running outside the ArcGIS Pro
  Python environment.

The 12-scene configs use `${GULLYCONN_DATA_ROOT}` and
`${GULLYCONN_OUTPUT_ROOT}`. Output directories are created automatically.

## Notes

- The `12景RT1_重跑_20261222` tree is the local rerun workspace. The public
  repository includes the final scripts and compact evidence, not the rasters.
- The `result_*` directories are the baseline/current resolution products used
  by the final figure scripts and revision analyses.
- `E4` uses `inputs/<domain>/dem_12.5m.tif` relative to the working directory of
  the RT1 scripts, as documented in `evidence/RT1/README.md`.
