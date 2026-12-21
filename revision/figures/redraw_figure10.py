# -*- coding: utf-8 -*-
"""Redraw Figure 10 with the complete input-extent chain.

(a) baseline IC, (b) M3-M1 error, (c) 10 vs 30 km, (d) 30 vs 90 m hotspot
overlap, (e) B0 vs 30 km, (f) Jaccard/recall of the B0-20 km chain relative to
30 km.  The original four panel letters (a)-(d) and their source data are kept.
"""
import csv
import pathlib

import numpy as np
import rasterio
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from rasterio import features
from rasterio.windows import Window
from rasterio.windows import transform as window_transform

ROOT = pathlib.Path(r"D:\实验\DEM")
REV = ROOT / "返修"
OUT = REV / "新图"
EV = REV / "新证据"
E3 = REV / "本轮执行" / "E3_输入范围"
DEM = ROOT / "30m" / "30m.tif"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 8.8,
    "axes.titlesize": 9.2,
    "axes.labelsize": 8.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

bnd = gpd.read_file(ROOT / "大中小流域实验数据" / "大流域" / "边界_albers.shp")


def read_raster(p):
    with rasterio.open(p) as s:
        arr = s.read(1, masked=True).filled(np.nan).astype(np.float64)
        return arr, s.transform, s.crs, s.shape


def polygon_mask(transform, shape, crs):
    geo = bnd.to_crs(crs).geometry.union_all()
    return features.rasterize([(geo, 1)], out_shape=shape, transform=transform, fill=0, dtype="uint8").astype(bool)


def bbox_crop(arr, tr, mask):
    rows, cols = np.nonzero(mask)
    r0, r1 = rows.min(), rows.max() + 1
    c0, c1 = cols.min(), cols.max() + 1
    sub = arr[r0:r1, c0:c1]
    subtr = window_transform(Window(c0, r0, c1 - c0, r1 - r0), tr)
    return sub, subtr, (r0, c0)


def add_outline(ax, crs, subtr, shape):
    geo = bnd.to_crs(crs).geometry.union_all()
    xs, ys = geo.exterior.xy
    ax.plot([v / 1000 for v in xs], [v / 1000 for v in ys], color="#222222", lw=0.5)


def base_map(ax, arr, tr, title, boundary_crs):
    ext = (tr.c / 1000, (tr.c + tr.a * arr.shape[1]) / 1000,
           (tr.f + tr.e * arr.shape[0]) / 1000, tr.f / 1000)
    ax.imshow(np.ma.masked_invalid(arr), extent=ext, interpolation="nearest", origin="upper")
    ax.set_aspect("equal")
    ax.set_title(title, loc="left", pad=3)
    add_outline(ax, boundary_crs, tr, arr.shape)
    ax.tick_params(labelsize=7.8, length=2, pad=1)
    ax.set_xlabel("Easting (km)", labelpad=1)
    ax.set_ylabel("Northing (km)", labelpad=1)
    x0 = ext[0] + 3; y0 = ext[2] + 5
    ax.plot([x0, x0 + 10], [y0, y0], color="black", lw=1.4)
    ax.text(x0 + 5, y0 + 1.0, "10 km", ha="center", va="bottom", fontsize=7.2)


def chain_state(tag):
    z = np.load(E3 / f"state_{tag}.npz")
    return z["ic"].astype(np.float64), z["gids"]


def e3_diff_arrays(tag):
    zr = np.load(E3 / "state_30km.npz")
    zc = np.load(E3 / f"state_{tag}.npz")
    assert np.array_equal(zr["gids"], zc["gids"])
    with rasterio.open(DEM) as s:
        shape, tr, crs = s.shape, s.transform, s.crs
    ic_r = np.full(shape, np.nan); ic_c = np.full(shape, np.nan)
    flat_r = ic_r.ravel(); flat_c = ic_c.ravel()
    flat_r[zr["gids"]] = zr["ic"].astype(np.float64)
    flat_c[zc["gids"]] = zc["ic"].astype(np.float64)
    both = np.isfinite(ic_r) & np.isfinite(ic_c)
    diff = np.where(both, ic_c - ic_r, np.nan)
    lost = np.isfinite(ic_r) & (~np.isfinite(ic_c))
    return diff, lost, tr, crs, shape


fig, axes = plt.subplots(3, 2, figsize=(7.6, 8.0), layout="constrained")

# (a) baseline IC
ic_a, tr_a, crs_a, shape_a = read_raster(ROOT / "result_大流域" / "resolutions" / "30m" / "scenarios" / "adaptive_base" / "ic.tif")
poly_a = polygon_mask(tr_a, shape_a, crs_a)
arr = np.where(poly_a & np.isfinite(ic_a), ic_a, np.nan)
sub_a, subtr_a, _ = bbox_crop(arr, tr_a, poly_a)
vals = sub_a[np.isfinite(sub_a)]
vmin, vmax = np.percentile(vals, [2, 98])
ax = axes[0, 0]
base_map(ax, sub_a, subtr_a, "(a) Baseline-weighted IC (30 m, large)", crs_a)
im = ax.images[0]; im.set_cmap("viridis"); im.set_clim(vmin, vmax)
plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02, label="IC (log$_{10}$)")

# (b) M3 - M1
z = np.load(EV / "R1m12_maps" / "large30_unit_fixed5km2_M1_M3.npz")
ic1 = z["ic1"].astype(np.float64).reshape(shape_a)
ic3 = z["ic3"].astype(np.float64).reshape(shape_a)
reach1 = z["reach1"].reshape(shape_a); reach3 = z["reach3"].reshape(shape_a)
both = poly_a & np.isfinite(ic1) & np.isfinite(ic3)
diff_b = np.where(both, ic3 - ic1, np.nan)
lost_b = poly_a & reach1 & (~reach3)
gained_b = poly_a & (~reach1) & reach3
sub_b, subtr_b, off_b = bbox_crop(diff_b, tr_a, poly_a)
lim = float(np.percentile(np.abs(sub_b[np.isfinite(sub_b)]), 99.9))
ax = axes[0, 1]
base_map(ax, sub_b, subtr_b, "(b) Boundary-induced error, M3$-$M1 (unit weights)", crs_a)
im = ax.images[0]; im.set_cmap("RdBu_r"); im.set_clim(-lim, lim)
plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02, label="IC difference")
lr, lc = np.nonzero(lost_b[off_b[0]:off_b[0] + sub_b.shape[0], off_b[1]:off_b[1] + sub_b.shape[1]])
if lr.size:
    xs = (subtr_b.c + (lc + 0.5) * subtr_b.a) / 1000
    ys = (subtr_b.f + (lr + 0.5) * subtr_b.e) / 1000
    ax.scatter(xs, ys, s=0.2, color="#666666", marker="s", linewidths=0)
    ax.legend(handles=[Line2D([0], [0], marker="s", color="w", markerfacecolor="#666666", markersize=4,
                              label="lost reachable cells")], loc="lower right", fontsize=5.2,
              frameon=True, framealpha=0.85)

# (c) 10 vs 30 km
diff_c, lost_c, tr_c, crs_c, shape_c = e3_diff_arrays("10km")
poly_c = polygon_mask(tr_c, shape_c, crs_c)
sub_c, subtr_c, off_c = bbox_crop(diff_c, tr_c, poly_c)
ax = axes[1, 0]
base_map(ax, sub_c, subtr_c, "(c) Buffer effect, IC(10 km) $-$ IC(30 km)", crs_c)
im = ax.images[0]
limc = float(np.percentile(np.abs(sub_c[np.isfinite(sub_c)]), 99))
im.set_cmap("PuOr_r"); im.set_clim(-limc, limc)
plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02, label="IC difference")
mr, mc = np.nonzero(lost_c[off_c[0]:off_c[0] + sub_c.shape[0], off_c[1]:off_c[1] + sub_c.shape[1]])
if mr.size:
    ax.scatter((subtr_c.c + (mc + 0.5) * subtr_c.a) / 1000, (subtr_c.f + (mr + 0.5) * subtr_c.e) / 1000,
               s=0.2, color="#666666", marker="s", linewidths=0)
    ax.legend(handles=[Line2D([0], [0], marker="s", color="w", markerfacecolor="#666666", markersize=4,
                              label="finite at 30 km, lost at 10 km")], loc="lower right", fontsize=5.2,
              frameon=True, framealpha=0.85)

# (d) hotspot overlap 30 vs 90 m
hf30, tr_d, crs_d, shape_d = read_raster(ROOT / "result_大流域" / "common_grid" / "adaptive_base" / "30m_hotspot_fraction_500m.tif")
hf90, _, _, _ = read_raster(ROOT / "result_大流域" / "common_grid" / "adaptive_base" / "90m_hotspot_fraction_500m.tif")
okd = np.isfinite(hf30) & np.isfinite(hf90)
h30 = okd & (hf30 >= 0.5); h90 = okd & (hf90 >= 0.5)
cls = np.full(shape_d, np.nan)
cls[okd & ~h30 & ~h90] = 0
cls[h30 & h90] = 1
cls[h30 & ~h90] = 2
cls[~h30 & h90] = 3
sub_d, subtr_d, _ = bbox_crop(cls, tr_d, okd)
ax = axes[1, 1]
ext = (subtr_d.c / 1000, (subtr_d.c + subtr_d.a * sub_d.shape[1]) / 1000,
       (subtr_d.f + subtr_d.e * sub_d.shape[0]) / 1000, subtr_d.f / 1000)
cmap = ListedColormap(["#e6e6e6", "#0072B2", "#D55E00", "#009E73"])
ax.imshow(np.ma.masked_invalid(sub_d), extent=ext, cmap=cmap, vmin=-0.5, vmax=3.5, interpolation="nearest")
ax.set_aspect("equal")
ax.set_title("(d) Hotspot overlap, 30 m vs 90 m (500 m grid)", loc="left", pad=3)
add_outline(ax, crs_d, subtr_d, sub_d.shape)
ax.tick_params(labelsize=7.8, length=2, pad=1)
ax.set_xlabel("Easting (km)", labelpad=1); ax.set_ylabel("Northing (km)", labelpad=1)
x0 = ext[0] + 3; y0 = ext[2] + 5
ax.plot([x0, x0 + 10], [y0, y0], color="black", lw=1.4)
ax.text(x0 + 5, y0 + 1.0, "10 km", ha="center", va="bottom", fontsize=7.2)
ax.legend(handles=[Patch(color="#0072B2", label="both 30 m and 90 m"),
                   Patch(color="#D55E00", label="30 m only"),
                   Patch(color="#009E73", label="90 m only")],
          loc="lower right", fontsize=5.2, frameon=True, framealpha=0.85)

# (e) B0 vs 30 km
diff_e, lost_e, tr_e, crs_e, shape_e = e3_diff_arrays("B0")
poly_e = polygon_mask(tr_e, shape_e, crs_e)
sub_e, subtr_e, off_e = bbox_crop(diff_e, tr_e, poly_e)
ax = axes[2, 0]
base_map(ax, sub_e, subtr_e, "(e) Domain effect, IC(B0) $-$ IC(30 km)", crs_e)
im = ax.images[0]
lime = float(np.percentile(np.abs(sub_e[np.isfinite(sub_e)]), 99))
im.set_cmap("PuOr_r"); im.set_clim(-lime, lime)
plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02, label="IC difference")
mr, mc = np.nonzero(lost_e[off_e[0]:off_e[0] + sub_e.shape[0], off_e[1]:off_e[1] + sub_e.shape[1]])
if mr.size:
    ax.scatter((subtr_e.c + (mc + 0.5) * subtr_e.a) / 1000, (subtr_e.f + (mr + 0.5) * subtr_e.e) / 1000,
               s=0.2, color="#666666", marker="s", linewidths=0)
    ax.legend(handles=[Line2D([0], [0], marker="s", color="w", markerfacecolor="#666666", markersize=4,
                              label="finite at 30 km, lost at B0")], loc="lower right", fontsize=5.2,
              frameon=True, framealpha=0.85)

# (f) chain summary
rows = list(csv.DictReader((E3 / "E3_comparisons.csv").open(encoding="utf-8-sig")))
rows = [r for r in rows if r["reference"] == "30km" and r["candidate"] in ["B0", "5km", "10km", "15km", "20km"]]
order = ["B0", "5km", "10km", "15km", "20km"]
rows.sort(key=lambda r: order.index(r["candidate"]))
labels = ["B0", "5", "10", "15", "20"]
x = np.arange(len(rows))
ax = axes[2, 1]
ax.plot(x, [float(r["hotspot_jaccard"]) for r in rows], "o-", color="#0072B2", ms=3, lw=1.0, label="Hotspot Jaccard")
ax.plot(x, [float(r["hotspot_recall"]) for r in rows], "s--", color="#D55E00", ms=3, lw=1.0, label="Hotspot recall")
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_xlabel("Buffer (km); B0 = watershed mask")
ax.set_ylabel("Agreement with 30 km")
ax.set_ylim(0.975, 1.001)
ax.set_title("(f) Input-extent chain relative to 30 km", loc="left", pad=3)
ax.legend(frameon=False, loc="lower right")
ax.grid(axis="y", lw=0.3, alpha=0.4)

fig.savefig(OUT / "Figure_10_redrawn.png", dpi=300, bbox_inches="tight")
fig.savefig(OUT / "Figure_10_redrawn.pdf", bbox_inches="tight")
fig.savefig(REV / "投稿版" / "remotesensing-4769718" / "figures" / "Figure_9.pdf", bbox_inches="tight")
plt.close(fig)
print("Figure 10 redrawn")
