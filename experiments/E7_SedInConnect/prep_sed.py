# -*- coding: utf-8 -*-
import os
import pathlib, shutil, numpy as np, rasterio
from rasterio.features import shapes
from shapely.geometry import shape
import geopandas as gpd
ROOT=pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
W=ROOT/"返修"/"本轮执行"/"E7_SedInConnect"; (W/"inputs").mkdir(parents=True,exist_ok=True)
sc=ROOT/"result_小流域"/"resolutions"/"30m"/"scenarios"/"fixed_5km2_w1"
# copy DTM
src_dem=ROOT/"result_小流域"/"preprocessed"/"30m"/"dem.tif"
dst_dem=W/"inputs"/"dem_small_30m.tif"
shutil.copyfile(src_dem,dst_dem)
with rasterio.open(dst_dem) as s:
    tr=s.transform; crs=s.crs
# weight
dst_w=W/"inputs"/"weight_small.tif"; shutil.copyfile(sc/"weight_used.tif",dst_w)
# target polygons
with rasterio.open(sc/"target_used.tif") as s:
    tgt=s.read(1); ttr=s.transform; tcrs=s.crs
mask=(tgt>0).astype(np.uint8)
feats=[]
for geom,val in shapes(mask,transform=ttr):
    if val==1: feats.append({"geometry":shape(geom),"target":1})
print("polygons",len(feats))
gdf=gpd.GeoDataFrame(feats,crs=tcrs)
gdf.to_file(W/"inputs"/"target_small.shp")
print("wrote",W/"inputs"/"target_small.shp",gdf.shape)
# check target count
print("target cells",int(mask.sum()),"target raster unique",np.unique(tgt))
