# -*- coding: utf-8 -*-
"""Redraw Figure 1: retain the China and Dali panels, add the Hailiutu second region."""
import pathlib
import sys
import numpy as np
import rasterio
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

ROOT = pathlib.Path(r"D:\实验\DEM")
REV = ROOT / "返修"
sys.path.insert(0, str(ROOT / "code" / "remote_07079f5" / "src"))
sys.path.insert(0, str(REV / "本轮执行" / "E1_第二研究区"))
from gullyconn.ic_core import priority_flood_epsilon, horn_slope_tangent, read_dem  # noqa: E402
import e1_lib as L  # noqa: E402

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 13,
    "axes.titlesize": 14,
    "axes.labelsize": 13,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "legend.fontsize": 11,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Hailiutu
hg, hv, _ = L.load_hailiutu_30m()
hd = hg.array.astype(float); hd[~hv] = np.nan
hc = priority_flood_epsilon(hd, hv); hc[~hv] = np.nan
hs = horn_slope_tangent(hc, hv, hg.xres, hg.yres, 0.005, 10.0)
hb = gpd.read_file(REV / "本轮执行" / "E1_第二研究区" / "hailiutu_boundary_albers.shp")

# Dali middle, for the slope comparison only
dg = read_dem(ROOT / "result_中流域" / "preprocessed" / "30m" / "dem.tif")
dv = dg.valid
dd = dg.array.astype(float); dd[~dv] = np.nan
dc = priority_flood_epsilon(dd, dv); dc[~dv] = np.nan
ds = horn_slope_tangent(dc, dv, dg.xres, dg.yres, 0.005, 10.0)

# bottom wide panel: map + slope distribution
fig = plt.figure(figsize=(3927 / 300.0, 1700 / 300.0), dpi=300, facecolor="white")
axm = fig.add_axes([0.012, 0.20, 0.30, 0.69])
axh = fig.add_axes([0.365, 0.14, 0.615, 0.75])

tr = hg.profile["transform"]
ext = (tr.c / 1000, (tr.c + tr.a * hg.array.shape[1]) / 1000,
       (tr.f + tr.e * hg.array.shape[0]) / 1000, tr.f / 1000)
im = axm.imshow(np.ma.masked_invalid(hd), cmap="terrain", vmin=1000, vmax=1500,
                origin="upper", extent=ext, interpolation="nearest")
geo = hb.to_crs(hg.profile["crs"]).geometry.union_all()
xs, ys = geo.exterior.xy
axm.plot(np.asarray(xs) / 1000, np.asarray(ys) / 1000, color="black", lw=0.45)
# station (Albers coordinates from E1)
axm.plot(357.483, 4089.2625, marker="*", color="white", markeredgecolor="black", ms=7, zorder=5)
axm.annotate("Hanjiamao", (357.483, 4089.2625), xytext=(-4, -10), textcoords="offset points", ha="right", fontsize=10)
axm.set_aspect("equal")
axm.set_xlim(ext[0], ext[1]); axm.set_ylim(ext[2], ext[3])
axm.set_xlabel("Easting (km)"); axm.set_ylabel("Northing (km)")
axm.set_title("Hailiutu River basin (2,555.7 km$^2$)", fontsize=14, pad=3)
axm.tick_params(length=2, pad=1)
# scale bar 20 km
x0 = ext[0] + 2; y0 = ext[2] + 3
axm.plot([x0, x0 + 20], [y0, y0], color="black", lw=1.6)
axm.text(x0 + 10, y0 + 1.0, "20 km", ha="center", va="bottom", fontsize=11)
# north arrow
xN = ext[1] - 4; yN = ext[3] - 6
axm.annotate("N", xy=(xN, yN + 2), xytext=(xN, yN), ha="center", va="center", fontsize=12,
             arrowprops=dict(arrowstyle="-|>", color="black", lw=0.7))
# map colorbar
cax = fig.add_axes([0.035, 0.065, 0.255, 0.020])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("Elevation (m)", labelpad=2, fontsize=10)
cb.ax.tick_params(labelsize=9.5, length=2)

# slope distribution (log x)
bins = np.linspace(np.log10(0.005), np.log10(10.0), 85)
s_h = hs[hv & np.isfinite(hs)]
s_d = ds[dv & np.isfinite(ds)]
axh.hist(np.log10(s_h), bins=bins, density=True, histtype="stepfilled", alpha=0.35,
         color="#0072B2", edgecolor="#0072B2", lw=0.7,
         label=f"Hailiutu (mean {np.mean(s_h):.3f}; {100*np.mean(s_h <= 0.005):.2f}% at 0.005 floor)")
axh.hist(np.log10(s_d), bins=bins, density=True, histtype="stepfilled", alpha=0.30,
         color="#D55E00", edgecolor="#D55E00", lw=0.7,
         label=f"Dali middle (mean {np.mean(s_d):.3f}; {100*np.mean(s_d <= 0.005):.2f}% at 0.005 floor)")
axh.axvline(np.log10(0.005), color="0.35", lw=0.7, ls="--")
xt = [0.005, 0.01, 0.05, 0.2, 0.5, 1, 5]
axh.set_xticks(np.log10(xt)); axh.set_xticklabels(["0.005", "0.01", "0.05", "0.2", "0.5", "1", "5"])
axh.set_xlabel("Slope (tan, log scale)")
axh.set_ylabel("Density")
axh.set_title("Slope distribution (30 m)", fontsize=14, pad=3)
axh.legend(frameon=False, loc="upper left")
axh.grid(axis="y", lw=0.3, alpha=0.4)
axh.tick_params(length=2, pad=1)
fig.text(0.008, 0.945, "(c)", fontsize=16, fontweight="bold")
fig.savefig(REV / "_过程文本" / "figure1_bottom.png", dpi=300, facecolor="white")
plt.close(fig)

# stitch original top (a,b) and the new bottom panel (c)
top = Image.open(REV / "投稿版_未修改" / "remotesensing-4769718" / "figures" / "StudyArea.jpg").convert("RGB")
bottom = Image.open(REV / "_过程文本" / "figure1_bottom.png").convert("RGB")
if bottom.width != top.width:
    bottom = bottom.resize((top.width, int(round(bottom.height * top.width / bottom.width))), Image.LANCZOS)
new = Image.new("RGB", (top.width, top.height + bottom.height + 8), "white")
new.paste(top, (0, 0))
new.paste(bottom, (0, top.height + 8))
new.save(REV / "新图" / "StudyArea_redrawn.jpg", quality=96, subsampling=0)
new.save(REV / "投稿版" / "remotesensing-4769718" / "figures" / "StudyArea.jpg", quality=96, subsampling=0)
print("Figure 1 redrawn", new.size)
