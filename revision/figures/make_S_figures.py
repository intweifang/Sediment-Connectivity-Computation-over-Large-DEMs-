# -*- coding: utf-8 -*-
"""Create supplementary figures S2-S5 for the revision experiments."""
import pathlib
import numpy as np
import pandas as pd
import rasterio
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 8.5,
    "axes.titlesize": 9.2,
    "axes.labelsize": 8.6,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
})

ROOT = pathlib.Path(r"D:\实验\DEM")
OUT = ROOT / "返修" / "新图"
OUT.mkdir(parents=True, exist_ok=True)
E1 = ROOT / "返修" / "本轮执行" / "E1_第二研究区"
E3 = ROOT / "返修" / "本轮执行" / "E3_输入范围"
E5 = ROOT / "返修" / "本轮执行" / "E5_热点敏感性"
E6 = ROOT / "返修" / "本轮执行" / "E6_河网阈值"


def read_dem(p):
    with rasterio.open(p) as s:
        a = s.read(1).astype(float)
        if s.nodata is not None and np.isfinite(s.nodata):
            a[a == s.nodata] = np.nan
        a[~np.isfinite(a)] = np.nan
        return a, s.bounds, s.transform


def edge_coords(gdf):
    x = []
    y = []
    for geom in gdf.geometry:
        if geom is None:
            continue
        geoms = [geom] if geom.geom_type == "Polygon" else list(geom.geoms)
        for poly in geoms:
            xs, ys = poly.exterior.xy
            x.append(xs)
            y.append(ys)
    return x, y


# ---------------- Figure S2: two-region terrain ----------------
dali_dem, dali_b, _ = read_dem(ROOT / "result_中流域" / "preprocessed" / "30m" / "dem.tif")
hai_dem, hai_b, hai_tr = read_dem(E1 / "hailiutu_fabdem_30m.tif")
dali_bnd = gpd.read_file(ROOT / "大中小流域实验数据" / "中流域" / "边界_albers.shp")
hai_bnd = gpd.read_file(E1 / "hailiutu_boundary_albers.shp")
fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.0), gridspec_kw={"width_ratios": [1.0, 0.72]})
for ax, dem, bnd, title, bounds, tr, is_hai in [
    (axes[0], dali_dem, dali_bnd, "Dali middle", dali_b, None, False),
    (axes[1], hai_dem, hai_bnd, "Hailiutu", hai_b, hai_tr, True),
]:
    extent = [bounds.left / 1000, bounds.right / 1000, bounds.bottom / 1000, bounds.top / 1000]
    im = ax.imshow(dem, cmap="terrain", vmin=500, vmax=1500, origin="upper", extent=extent, interpolation="nearest")
    xs, ys = edge_coords(bnd)
    for x, y in zip(xs, ys):
        ax.plot(np.asarray(x) / 1000, np.asarray(y) / 1000, color="black", lw=0.8)
    if is_hai:
        sx = 357.483
        sy = 4089.2625
        ax.plot(sx, sy, marker="*", color="white", markeredgecolor="black", markersize=9, zorder=5)
        ax.annotate("Hanjiamao", (sx, sy), xytext=(-4, 6), textcoords="offset points", ha="right", fontsize=8.5)
    ax.set_title(title, fontsize=9.2)
    ax.set_aspect("equal")
    ax.set_xlabel("Easting (km)")
    ax.set_ylabel("Northing (km)")
    ax.tick_params(direction="out", length=2.5, width=0.6)
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
# colorbar
cax = fig.add_axes([0.25, 0.06, 0.5, 0.025])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_label("Elevation (m)")
fig.subplots_adjust(left=0.08, right=0.98, top=0.92, bottom=0.18, wspace=0.28)
fig.savefig(OUT / "FigS2_second_region.pdf")
fig.savefig(OUT / "FigS2_second_region.png", dpi=300)
plt.close(fig)

# ---------------- Figure S3: input-extent chain ----------------
e3 = pd.read_csv(E3 / "E3_comparisons.csv")
sel = e3[e3["reference"].eq("30km")].copy()
order = ["B0", "5km", "10km", "15km", "20km"]
sel["order"] = sel["candidate"].map({k: i for i, k in enumerate(order)})
sel = sel.sort_values("order")
x = np.arange(sel.shape[0])
labels = ["B0", "5", "10", "15", "20"]
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
axes[0].plot(x, sel["mean_diff"], marker="o", color="#0072B2", label="Mean paired $\\Delta$IC")
axes[0].plot(x, sel["mae"], marker="s", color="#D55E00", label="MAE")
axes[0].set_xticks(x); axes[0].set_xticklabels(labels)
axes[0].set_xlabel("Buffer (km); B0 = watershed mask")
axes[0].set_ylabel("IC difference")
axes[0].set_title("(a) Difference from 30 km")
axes[0].legend(frameon=False, loc="best")
axes[0].axhline(0, color="0.5", lw=0.5)
axes[1].bar(x, sel["d_reachable"], color="#009E73")
axes[1].axhline(0, color="0.5", lw=0.5)
axes[1].set_xticks(x); axes[1].set_xticklabels(labels)
axes[1].set_xlabel("Buffer (km)")
axes[1].set_ylabel("Reachable-cell change")
axes[1].set_title("(b) Reachability change")
axes[2].plot(x, sel["hotspot_jaccard"], marker="o", color="#CC79A7", label="Jaccard")
axes[2].plot(x, sel["hotspot_recall"], marker="^", color="#E69F00", label="Recall")
axes[2].set_xticks(x); axes[2].set_xticklabels(labels)
axes[2].set_xlabel("Buffer (km)")
axes[2].set_ylim(0.95, 1.0)
axes[2].set_title("(c) Hotspot overlap")
axes[2].legend(frameon=False, loc="best")
fig.tight_layout()
fig.savefig(OUT / "FigS3_input_extent.pdf")
fig.savefig(OUT / "FigS3_input_extent.png", dpi=300)
plt.close(fig)

# ---------------- Figure S4: nine-rule hotspot matrix ----------------
e5 = pd.read_csv(E5 / "E5_matrix.csv")
rules = [(p, f) for p in [85, 90, 95] for f in [0.25, 0.50, 0.75]]
fig, axes = plt.subplots(2, 2, figsize=(6.4, 5.4), sharex=True, sharey=True)
for ax, scenario in zip(axes.ravel(), ["fixed_5km2_w1", "adaptive_base"]):
    for substrate in ["90m", "500m"]:
        pass
# use one panel per scenario+grid (2x2)
combos = [("fixed_5km2_w1", "90m", "(a) Fixed, 90 m vs 30 m"), ("fixed_5km2_w1", "500m", "(b) Fixed, 500 m vs 30 m"),
          ("adaptive_base", "90m", "(c) Adaptive, 90 m vs 30 m"), ("adaptive_base", "500m", "(d) Adaptive, 500 m vs 30 m")]
for ax, (sc, grid, title) in zip(axes.ravel(), combos):
    sub = e5[(e5["scenario"].eq(sc)) & (e5["candidate_grid"].eq(grid))]
    mat = np.full((3, 3), np.nan)
    for i, p in enumerate([85, 90, 95]):
        for j, f in enumerate([0.25, 0.50, 0.75]):
            v = sub[(sub["percentile"].eq(p)) & (sub["coarse_fraction"].eq(f))]
            if len(v) and str(v.iloc[0]["status"]) == "ok":
                mat[i, j] = float(v.iloc[0]["jaccard"])
    im = ax.imshow(mat, vmin=0, vmax=0.75, cmap="viridis", origin="lower")
    for i in range(3):
        for j in range(3):
            if np.isfinite(mat[i, j]):
                ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", color="white" if mat[i, j] > 0.35 else "black", fontsize=8.5)
            else:
                ax.text(j, i, "empty", ha="center", va="center", fontsize=7.0)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["0.25", "0.50", "0.75"])
    ax.set_yticks([0, 1, 2]); ax.set_yticklabels(["P85", "P90", "P95"])
    ax.set_title(title, fontsize=9.0)
    ax.set_xlabel("Coarse hotspot fraction")
    ax.set_ylabel("Native percentile")
for ax in axes[0]:
    ax.set_xlabel("")
axes[0, 0].set_ylabel("Native percentile")
fig.subplots_adjust(hspace=0.32, wspace=0.26)
fig.colorbar(im, ax=axes.ravel().tolist(), fraction=0.025, pad=0.02, label="Hotspot Jaccard")
fig.savefig(OUT / "FigS4_hotspot_rules.pdf", bbox_inches="tight")
fig.savefig(OUT / "FigS4_hotspot_rules.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- Figure S5: threshold/network ----------------
e6 = pd.read_csv(E6 / "E6_network_stats.csv")
# remove duplicate DaliLarge 90m (rerun vs stored same rows) if duplicated
e6 = e6.drop_duplicates(["domain", "grid", "factor"])
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8))
domains = [("Hailiutu", "Hailiutu"), ("DaliSmall", "Dali small"), ("DaliMiddle", "Dali middle"),
           ("DaliLarge", "Dali large"), ("DaliLarge90", "Dali large 90 m")]
# split DaliLarge 90m by grid for label
e6["label"] = e6["domain"].astype(str) + "_" + e6["grid"].astype(str).str.replace(".0", "", regex=False) + "m"
# simpler mapping
def lab(r):
    if r["domain"] == "Hailiutu": return "Hailiutu"
    if r["domain"] == "DaliSmall": return "Dali small 30 m"
    if r["domain"] == "DaliMiddle": return "Dali middle 30 m"
    if r["domain"] == "DaliLarge" and float(r["grid"]) < 60: return "Dali large 30 m"
    return "Dali large 90 m"
e6["label2"] = e6.apply(lab, axis=1)
colors = {"Hailiutu": "#0072B2", "Dali small 30 m": "#D55E00", "Dali middle 30 m": "#009E73", "Dali large 30 m": "#CC79A7", "Dali large 90 m": "#E69F00"}
markers = {"Hailiutu": "o", "Dali small 30 m": "s", "Dali middle 30 m": "^", "Dali large 30 m": "D", "Dali large 90 m": "v"}
for label, sub in e6.groupby("label2"):
    sub = sub.sort_values("factor")
    axes[0].plot(sub["factor"], sub["drainage_density_km_per_km2"], marker=markers.get(label, "o"), ms=3, lw=1.0, color=colors.get(label), label=label)
    axes[1].plot(sub["factor"], sub["channel_heads"], marker=markers.get(label, "o"), ms=3, lw=1.0, color=colors.get(label), label=label)
    axes[2].plot(sub["factor"], sub["mean_path_to_target_m"] / 1000.0, marker=markers.get(label, "o"), ms=3, lw=1.0, color=colors.get(label), label=label)
axes[0].set_xlabel("Threshold factor"); axes[0].set_ylabel("Drainage density (km/km$^2$)"); axes[0].set_title("(a)")
axes[1].set_xlabel("Threshold factor"); axes[1].set_ylabel("Channel heads"); axes[1].set_title("(b)")
axes[2].set_xlabel("Threshold factor"); axes[2].set_ylabel("Mean path to target (km)"); axes[2].set_title("(c)")
axes[2].legend(frameon=True, facecolor="white", framealpha=0.90, edgecolor="none", fontsize=7.5, loc="upper left")
fig.tight_layout()
fig.savefig(OUT / "FigS5_network_threshold.pdf")
fig.savefig(OUT / "FigS5_network_threshold.png", dpi=300)
plt.close(fig)
print("figures S2-S5 saved")
