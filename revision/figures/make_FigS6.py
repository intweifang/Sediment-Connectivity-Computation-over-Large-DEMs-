# -*- coding: utf-8 -*-
import pathlib, numpy as np, pandas as pd, rasterio
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.serif":["Times New Roman","Times","DejaVu Serif"],"mathtext.fontset":"stix","font.size":8.5,"axes.titlesize":8.8,"axes.labelsize":8.5,"xtick.labelsize":7.6,"ytick.labelsize":7.6,"legend.fontsize":7.0,"pdf.fonttype":42})
ROOT=pathlib.Path(r"D:\实验\DEM"); OUT=ROOT/"返修"/"新图"
# E5
e5=pd.read_csv(ROOT/"返修"/"本轮执行"/"E5_热点敏感性"/"E5_block_bootstrap.csv")
e5=e5[(e5.percentile==90)&(e5.coarse_fraction==0.5)].copy()
lab={"fixed_5km2_w1":"Fixed","adaptive_base":"Adaptive"}; gridlab={"90m":"90 m","500m":"500 m"}
e5["label"]=e5.apply(lambda r:f"{lab[r.scenario]}, {gridlab[r.candidate_grid]}",axis=1)
# E6
e6=pd.read_csv(ROOT/"返修"/"本轮执行"/"E6_河网阈值"/"E6_application_ic_hotspots.csv")
e6=e6[e6.factor!=1.0]
# E7
W=ROOT/"返修"/"本轮执行"/"E7_SedInConnect"
with rasterio.open(W/"outputs"/"ic_sed_small.tif") as s: sed=s.read(1).astype(float); sed[(sed==-9999)|~np.isfinite(sed)]=np.nan
with rasterio.open(ROOT/"result_小流域"/"resolutions"/"30m"/"scenarios"/"fixed_5km2_w1"/"ic.tif") as s: m1=s.read(1).astype(float); m1[(m1==-9999)|~np.isfinite(m1)]=np.nan
mask=np.isfinite(sed)&np.isfinite(m1)
fig,axes=plt.subplots(1,3,figsize=(7.2,2.7))
# E5 jaccard
ax=axes[0]; y=np.arange(len(e5)); ax.errorbar(e5.observed_jaccard, y, xerr=[e5.observed_jaccard-e5.jaccard_ci_low,e5.jaccard_ci_high-e5.observed_jaccard], fmt="o", color="#0072B2", capsize=2, ms=3)
ax.set_yticks(y); ax.set_yticklabels(e5.label); ax.invert_yaxis(); ax.set_xlabel("Hotspot Jaccard (95% block-bootstrap CI)"); ax.set_title("(a) E5 primary P90/0.50"); ax.grid(axis="x", lw=.3, alpha=.5)
# E6
ax=axes[1]
for dom,color in [("DaliLarge","#D55E00"),("Hailiutu","#009E73")]:
    sub=e6[e6.domain.eq(dom)].sort_values("factor")
    ax.plot(sub.factor, sub.spearman_vs_T, "o-", color=color, label=dom+" IC rank")
    ax.plot(sub.factor, sub.hot_jaccard_vs_T, "s--", color=color, alpha=.75, label=dom+" hotspot")
ax.set_xlabel("Threshold factor (relative to T)"); ax.set_ylabel("Agreement with T"); ax.set_ylim(0.55,1.0); ax.set_title("(b) E6 application IC"); ax.legend(frameon=True,facecolor="white",framealpha=0.90,edgecolor="none",ncol=1,loc="lower right"); ax.grid(lw=.3,alpha=.5)
# E7
ax=axes[2]
ax.hexbin(m1[mask], sed[mask], gridsize=55, bins="log", cmap="viridis", mincnt=1, linewidths=0)
lo=min(np.nanmin(m1[mask]),np.nanmin(sed[mask])); hi=max(np.nanmax(m1[mask]),np.nanmax(sed[mask]))
ax.plot([lo,hi],[lo,hi],color="0.4",lw=.6,ls="--")
ax.set_xlabel("M1 IC"); ax.set_ylabel("SedInConnect IC"); ax.set_title("(c) SedInConnect 3.2.0"); ax.grid(lw=.3,alpha=.5)
fig.tight_layout()
fig.savefig(OUT/"FigS6_new_checks.pdf"); fig.savefig(OUT/"FigS6_new_checks.png",dpi=300)
print("FigS6 saved")
