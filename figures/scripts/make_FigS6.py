# -*- coding: utf-8 -*-
import pathlib, numpy as np, pandas as pd, rasterio
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.serif":["Times New Roman","Times","DejaVu Serif"],"mathtext.fontset":"stix","font.size":8.5,"axes.titlesize":8.8,"axes.labelsize":8.5,"xtick.labelsize":7.6,"ytick.labelsize":7.6,"legend.fontsize":7.0,"pdf.fonttype":42})
ROOT=pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve(); OUT=pathlib.Path(__file__).resolve().parents[1] / 'figures'
# E5
e5=pd.read_csv(OUT.parent/"data"/"E5_block_bootstrap.csv")
e5=e5[(e5.percentile==90)&(e5.coarse_fraction==0.5)].copy()
lab={"fixed_5km2_w1":"Fixed","adaptive_base":"Adaptive"}; gridlab={"90m":"90 m","500m":"500 m"}
e5["label"]=e5.apply(lambda r:f"{lab[r.scenario]}, {gridlab[r.candidate_grid]}",axis=1)
# E6
e6=pd.read_csv(ROOT/"返修"/"本轮执行"/"E6_河网阈值"/"E6_application_ic_hotspots.csv")
e6=e6[(e6.factor!=1.0) & (e6.grid=="30m")]
# E7
W=ROOT/"返修"/"本轮执行"/"E7_SedInConnect"
with rasterio.open(W/"outputs"/"ic_sed_small.tif") as s: sed=s.read(1).astype(float); sed[(sed==-9999)|~np.isfinite(sed)]=np.nan
with rasterio.open(ROOT/"result_小流域"/"resolutions"/"30m"/"scenarios"/"fixed_5km2_w1"/"ic.tif") as s: m1=s.read(1).astype(float); m1[(m1==-9999)|~np.isfinite(m1)]=np.nan
with rasterio.open(W/"isolated_target"/"ic_sed_target_isolated.tif") as src:
    assert np.allclose(sed,src.read(1,masked=True).filled(np.nan),equal_nan=True)
mask=np.isfinite(sed)&np.isfinite(m1)
assert mask.sum()==252867
fig,axes=plt.subplots(1,3,figsize=(7.7,3.15),gridspec_kw={"width_ratios":[1,1.17,1.12]})
# E5 jaccard
ax=axes[0]; y=np.arange(len(e5)); ax.errorbar(e5.observed_jaccard, y, xerr=[e5.observed_jaccard-e5.jaccard_ci_low,e5.jaccard_ci_high-e5.observed_jaccard], fmt="o", color="#0072B2", capsize=2, ms=3)
ax.set_yticks(y); ax.set_yticklabels(e5.label); ax.invert_yaxis(); ax.set_xlabel("Jaccard (95% CI)"); ax.set_title("(a) Hotspots at P90/0.50"); ax.grid(axis="x", lw=.3, alpha=.5)
# E6
ax=axes[1]
for dom,color in [("DaliLarge","#D55E00"),("Hailiutu","#009E73")]:
    sub=e6[e6.domain.eq(dom)].sort_values("factor")
    assert len(sub)==4
    name="Dali large" if dom=="DaliLarge" else "Hailiutu"
    for i,seg in enumerate([sub[sub.factor<1],sub[sub.factor>1]]):
        ax.plot(seg.factor,seg.spearman_vs_T,"o-",ms=3.7,lw=1.25,color=color,label=name+" ρ" if i==0 else "_nolegend_")
        ax.plot(seg.factor,seg.hot_jaccard_vs_T,"s--",ms=3.5,lw=1.15,color=color,alpha=.85,label=name+" Jaccard" if i==0 else "_nolegend_")
ax.set_xlabel("Threshold factor (relative to T)")
ax.set_ylabel("Agreement with T")
ax.set_xticks([.5,.75,1,1.25,1.5],["0.5","0.75","1.0","1.25","1.5"])
ax.axvline(1,color=".42",lw=.65,ls=":")
ax.set_ylim(.55,1.01)
ax.set_title("(b) Threshold sensitivity, 30 m")
ax.grid(lw=.3,alpha=.5)
fig.legend(*ax.get_legend_handles_labels(),loc="lower center",ncol=4,frameon=False,fontsize=7.8,columnspacing=1.5)
# E7
ax=axes[2]
hb=ax.hexbin(m1[mask], sed[mask], gridsize=55, bins="log", cmap="viridis", mincnt=1, linewidths=0)
lo=min(np.nanmin(m1[mask]),np.nanmin(sed[mask])); hi=max(np.nanmax(m1[mask]),np.nanmax(sed[mask]))
ax.plot([lo,hi],[lo,hi],color="0.4",lw=.6,ls="--")
ax.set_xlabel("M1 IC"); ax.set_ylabel("SedInConnect IC"); ax.set_title("(c) SedInConnect 3.2.0"); ax.grid(lw=.3,alpha=.5)
ax.text(.04,.965,f"n = {mask.sum():,}",transform=ax.transAxes,ha="left",va="top",fontsize=7.4)
fig.subplots_adjust(left=.118,right=.918,bottom=.255,top=.883,wspace=.46)
cb=fig.colorbar(hb,cax=fig.add_axes([.934,.255,.012,.628]))
cb.ax.tick_params(labelsize=6.6,pad=1.3)
cb.ax.set_title("Count",fontsize=7.2,pad=4)
ax.set_ylim(lo-.3,hi+1.2)
ax.set_xlim(lo-.3,hi+1.2)
fig.savefig(OUT/"Figure_S6.pdf"); fig.savefig(OUT/"Figure_S6.png",dpi=600)
print("FigS6 saved")
