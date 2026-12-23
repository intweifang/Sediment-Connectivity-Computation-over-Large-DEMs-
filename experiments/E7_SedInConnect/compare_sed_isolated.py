# -*- coding: utf-8 -*-
import os
import pathlib, json, numpy as np, rasterio
from scipy.stats import spearmanr
ROOT=pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve(); W=ROOT/"返修"/"本轮执行"/"E7_SedInConnect"; ISO=W/"isolated_target"
sc=ROOT/"result_小流域"/"resolutions"/"30m"/"scenarios"/"fixed_5km2_w1"
def read(p):
    with rasterio.open(p) as s:
        a=s.read(1).astype(float); a[(a==-9999)|~np.isfinite(a)]=np.nan; return a
sed=read(ISO/"ic_sed_target_isolated.tif"); m1=read(sc/"ic.tif")
with rasterio.open(sc/"target_used.tif") as s: tgt=s.read(1)>0
common=np.isfinite(sed)&np.isfinite(m1)&(~tgt)
res={"sed_finite_total":int(np.isfinite(sed).sum()),"m1_finite_total":int(np.isfinite(m1).sum()),
     "common_finite":int(common.sum()),"coverage_pct_of_m1":round(100.0*common.sum()/np.isfinite(m1).sum(),4),
     "sed_finite_non_target":int((np.isfinite(sed)&~tgt).sum()),"m1_finite_non_target":int((np.isfinite(m1)&~tgt).sum())}
d=sed[common]-m1[common]
res.update({"mean_sed":float(np.nanmean(sed[common])),"mean_m1":float(np.nanmean(m1[common])),"bias":float(d.mean()),"rmse":float(np.sqrt(np.mean(d*d))),"mae":float(np.abs(d).mean()),"spearman":float(spearmanr(sed[common],m1[common]).statistic)})
# own-domain P90
cut_s=np.percentile(sed[np.isfinite(sed)&~tgt],90); cut_m=np.percentile(m1[np.isfinite(m1)&~tgt],90)
hs=np.isfinite(sed)&~tgt&(sed>=cut_s); hm=np.isfinite(m1)&~tgt&(m1>=cut_m)
inter=int((hs&hm&common).sum()); union=int(((hs|hm)&common).sum())
res.update({"own_p90_cut_sed":float(cut_s),"own_p90_cut_m1":float(cut_m),"own_hot_sed":int(hs.sum()),"own_hot_m1":int(hm.sum()),"own_inter_common":inter,"own_union_common":union,"own_jaccard_common":inter/union if union else None})
# common-domain P90: thresholds computed on the common finite set
cs=np.percentile(sed[common],90); cm=np.percentile(m1[common],90)
hsc=common&(sed>=cs); hmc=common&(m1>=cm)
inter2=int((hsc&hmc&common).sum()); union2=int(((hsc|hmc)&common).sum())
res.update({"common_p90_cut_sed":float(cs),"common_p90_cut_m1":float(cm),"common_hot_sed":int(hsc.sum()),"common_hot_m1":int(hmc.sum()),"common_inter":inter2,"common_union":union2,"common_jaccard":inter2/union2 if union2 else None,"common_recall":inter2/int(hmc.sum()) if hmc.any() else None,"common_precision":inter2/int(hsc.sum()) if hsc.any() else None})
# components isolated
for f in ["D_up","D_down"]:
    a=read(ISO/"inputs"/(f+".tif")); b=read(sc/("d_up.tif" if f=="D_up" else "d_down.tif")); c=np.isfinite(a)&np.isfinite(b)&~tgt
    res[f]={"n":int(c.sum()),"sed_mean":float(np.nanmean(a[c])),"m1_mean":float(np.nanmean(b[c])),"rmse":float(np.sqrt(np.mean((a[c]-b[c])**2))),"spearman":float(spearmanr(a[c],b[c]).statistic)}
# compare against old target output
old=read(W/"outputs"/"ic_sed_small.tif"); oc=np.isfinite(sed)&np.isfinite(old)
res["isolated_vs_old_sed"]={"common":int(oc.sum()),"max_abs":float(np.max(np.abs(sed[oc]-old[oc]))) if oc.any() else None,"mean_diff":float(np.mean(sed[oc]-old[oc])) if oc.any() else None}
(W/"E7_sed_small_metrics_isolated.json").write_text(json.dumps(res,indent=2),encoding="utf-8")
print(json.dumps(res,indent=2))
