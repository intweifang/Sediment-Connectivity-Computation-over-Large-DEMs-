# -*- coding: utf-8 -*-
import os
import pathlib, numpy as np, rasterio, json
from rasterio.features import rasterize
import geopandas as gpd
from scipy.stats import spearmanr
ROOT=pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve(); W=ROOT/"返修"/"本轮执行"/"E7_SedInConnect"
sc=ROOT/"result_小流域"/"resolutions"/"30m"/"scenarios"/"fixed_5km2_w1"
with rasterio.open(W/"outputs"/"ic_sed_small.tif") as s:
    sed=s.read(1).astype(float); sed[(sed==-9999)|~np.isfinite(sed)]=np.nan; tr=s.transform; shp=s.shape
with rasterio.open(sc/"ic.tif") as s:
    m1=s.read(1).astype(float); m1[(m1==-9999)|~np.isfinite(m1)]=np.nan
with rasterio.open(sc/"target_used.tif") as s: tgt=s.read(1)>0
g=gpd.read_file(W/"inputs"/"target_small.shp")
burn=rasterize([(geom,10) for geom in g.geometry],out_shape=shp,transform=tr,fill=0,dtype="int16")==10
common=np.isfinite(sed)&np.isfinite(m1)&(~tgt)
res={"target_original":int(tgt.sum()),"target_burn":int(burn.sum()),"target_match_cells":int((tgt==burn).sum()),
     "sed_finite":int(np.isfinite(sed).sum()),"m1_finite":int(np.isfinite(m1).sum()),"common_finite":int(common.sum())}
d=sed[common]-m1[common]
res.update({"mean_sed":float(np.mean(sed[common])),"mean_m1":float(np.mean(m1[common])),"bias":float(np.mean(d)),"rmse":float(np.sqrt(np.mean(d*d))),"mae":float(np.mean(np.abs(d))),"spearman":float(spearmanr(sed[common],m1[common]).statistic)})
cut_sed=float(np.percentile(sed[np.isfinite(sed)&~tgt],90)); cut_m1=float(np.percentile(m1[np.isfinite(m1)&~tgt],90))
hs=np.isfinite(sed)&(~tgt)&(sed>=cut_sed); hm=np.isfinite(m1)&(~tgt)&(m1>=cut_m1)
inter=int((hs&hm&common).sum()); union=int(((hs|hm)&common).sum())
res.update({"cut_sed":cut_sed,"cut_m1":cut_m1,"hot_sed":int(hs.sum()),"hot_m1":int(hm.sum()),"hot_inter_common":inter,"hot_union_common":union,
            "hot_jaccard_common":inter/union if union else None})
for f in ["D_up","D_down"]:
    with rasterio.open(W/"inputs"/(f+".tif")) as s: a=s.read(1).astype(float); a[(a==-9999)|~np.isfinite(a)]=np.nan
    with rasterio.open(sc/("d_up.tif" if f=="D_up" else "d_down.tif")) as s: b=s.read(1).astype(float); b[(b==-9999)|~np.isfinite(b)]=np.nan
    c=np.isfinite(a)&np.isfinite(b)&~tgt
    res[f]={"n":int(c.sum()),"sed_mean":float(np.mean(a[c])),"m1_mean":float(np.mean(b[c])),"rmse":float(np.sqrt(np.mean((a[c]-b[c])**2))),"spearman":float(spearmanr(a[c],b[c]).statistic),"sed_median":float(np.median(a[c])),"m1_median":float(np.median(b[c]))}
(W/"E7_sed_small_metrics.json").write_text(json.dumps(res,indent=2),encoding="utf-8")
print(json.dumps(res,indent=2))
