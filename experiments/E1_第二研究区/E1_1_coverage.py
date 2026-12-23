import os
import pathlib, numpy as np, geopandas as gpd, rasterio, json, math
from osgeo import gdal, osr
from rasterio import features
from rasterio.transform import Affine
from rasterio.warp import reproject, Resampling
import rasterio.windows as rw
gdal.UseExceptions()
root = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
out = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", root/"返修"/"本轮执行")).expanduser().resolve()/"E1_第二研究区"
bnd = gpd.read_file(out/"hailiutu_boundary_albers.shp")
geom = bnd.geometry.iloc[0]
WKT_DALI = gdal.Open(str(root/"大中小流域实验数据/中流域/dem_30m.tif")).GetProjection()
# crop FABDEM to basin bbox
src = gdal.Open(str(root/"FABDEM/LP1_DEM_Project.tif"))
gt = src.GetGeoTransform()
xmin,ymin,xmax,ymax = geom.bounds
pad = 150.0
xmin-=pad; ymin-=pad; xmax+=pad; ymax+=pad
xoff = max(0, math.floor((xmin-gt[0])/gt[1]))
yoff = max(0, math.floor((ymax-gt[3])/gt[5]))
xsize = math.ceil((xmax-(gt[0]+xoff*gt[1]))/gt[1])
ysize = math.ceil((ymin-(gt[3]+yoff*gt[5]))/gt[5])
print("window", xoff,yoff,xsize,ysize, "src", src.RasterXSize, src.RasterYSize)
crop = out/"hailiutu_fabdem_30m.tif"
crop_opts = gdal.TranslateOptions(srcWin=[xoff,yoff,xsize,ysize], outputSRS=WKT_DALI, creationOptions=["COMPRESS=LZW","TILED=YES"])
gdal.Translate(str(crop), src, options=crop_opts).FlushCache()
# read crop via GDAL for validity + rasterio for mask
ds = gdal.Open(str(crop)); band = ds.GetRasterBand(1)
arr = band.ReadAsArray().astype(np.float64); nod = band.GetNoDataValue()
gtc = ds.GetGeoTransform(); trc = Affine.from_gdal(*gtc)
valid_f = np.isfinite(arr) & (np.abs(arr) < 1e20) & (arr != nod if nod is not None else True)
mask = features.rasterize([(geom,1)], out_shape=arr.shape, transform=trc, fill=0, dtype="uint8").astype(bool)
print("FABDEM crop", arr.shape, "mask cells", int(mask.sum()), "valid in mask", int((valid_f&mask).sum()), "nodata in mask", int((mask&~valid_f).sum()), "min/max", float(np.nanmin(arr[valid_f])), float(np.nanmax(arr[valid_f])))
# 30m.tif coverage on same basin (use its own grid over bbox; nearest)
with rasterio.open(root/"30m/30m.tif") as s:
    w = rw.from_bounds(*geom.bounds, transform=s.transform).round_offsets().round_lengths()
    a30 = s.read(1, masked=True, window=w); tr30 = s.window_transform(w)
m30 = features.rasterize([(geom,1)], out_shape=a30.shape, transform=tr30, fill=0, dtype="uint8").astype(bool)
v30 = (~np.ma.getmaskarray(a30)) & m30
print("30m.tif shape", a30.shape, "mask", int(m30.sum()), "valid in mask", int(v30.sum()), "fraction", round(100*v30.sum()/m30.sum(),3))
# landuse coverage: reproject 2022landuse to FABDEM grid (nearest)
lc = np.zeros(arr.shape, dtype=np.int16)
with rasterio.open(root/"landuse/2022landuse.tif") as s:
    # window over basin bbox in WGS84 input; reproject full source window to crop grid
    wb = rw.from_bounds(xmin,ymin,xmax,ymax, transform=s.transform).round_offsets().round_lengths()
    reproject(source=rasterio.band(s,1), destination=lc,
              src_transform=s.transform, src_crs=s.crs, src_nodata=s.nodata,
              dst_transform=trc, dst_crs=ds.GetProjection() and rasterio.crs.CRS.from_string(WKT_DALI) if False else rasterio.crs.CRS.from_wkt(WKT_DALI),
              dst_nodata=0, resampling=Resampling.nearest)
valid_lc = mask & (lc>=1) & (lc<=8)
print("landcover valid in mask", int(valid_lc.sum()), "of", int(mask.sum()), "fraction", round(100*valid_lc.sum()/mask.sum(),2))
vals,counts = np.unique(lc[mask], return_counts=True)
print("class counts in mask", dict(zip(vals.tolist(),counts.tolist())))
# save mask? later
meta = {"domain":"hailiutu","hydrobasins_level":8,"hybas_id":4080517140,"area_albers_km2":round(geom.area/1e6,1),
        "crop_shape":[int(arr.shape[0]),int(arr.shape[1])],"crop_transform":list(gtc),
        "mask_cells":int(mask.sum()),"fabdem_valid_in_mask":int((valid_f&mask).sum()),"fabdem_nodata_in_mask":int((mask&~valid_f).sum()),
        "fabdem_min":float(np.nanmin(arr[valid_f&mask])),"fabdem_max":float(np.nanmax(arr[valid_f&mask])),
        "dali30_valid_frac_pct":round(100*v30.sum()/m30.sum(),3),
        "landcover_valid_frac_pct":round(100*valid_lc.sum()/mask.sum(),2),"landcover_class_counts":{int(k):int(v) for k,v in zip(vals,counts)}}
(out/"E1_1_coverage.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2), encoding="utf-8")
print("saved")
