# -*- coding: utf-8 -*-
"""Create supplementary figures S2-S5 for the revision experiments."""
import pathlib
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask
from matplotlib.patches import Rectangle
import os
S4_ONLY = os.getenv("S4_ONLY") == "1"
if not S4_ONLY:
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
    "savefig.dpi": 600,
})

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
OUT = pathlib.Path(__file__).resolve().parents[1] / 'figures'
OUT.mkdir(parents=True, exist_ok=True)
E1 = ROOT / "返修" / "本轮执行" / "E1_第二研究区"
E3 = ROOT / "返修" / "本轮执行" / "E3_输入范围"
E5 = OUT.parent / "data"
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


if not S4_ONLY:
    # ---------------- Figure S2: two-region terrain ----------------
    dali_dem, dali_b, dali_tr = read_dem(ROOT / "result_中流域" / "preprocessed" / "30m" / "dem.tif")
    hai_dem, hai_b, hai_tr = read_dem(E1 / "hailiutu_fabdem_30m.tif")
    dali_bnd = gpd.read_file(ROOT / "大中小流域实验数据" / "中流域" / "边界_albers.shp")
    hai_bnd = gpd.read_file(E1 / "hailiutu_boundary_albers.shp")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.0), gridspec_kw={"width_ratios": [1.0, 0.72]})
    for ax, dem, bnd, title, bounds, tr, is_hai in [
        (axes[0], dali_dem, dali_bnd, "(a) Dali middle", dali_b, dali_tr, False),
        (axes[1], hai_dem, hai_bnd, "(b) Hailiutu", hai_b, hai_tr, True),
    ]:
        extent = [bounds.left / 1000, bounds.right / 1000, bounds.bottom / 1000, bounds.top / 1000]
        dem = np.where(geometry_mask(bnd.geometry, dem.shape, tr, invert=True), dem, np.nan)
        im = ax.imshow(dem, cmap="terrain", vmin=500, vmax=1500, origin="upper", extent=extent, interpolation="nearest")
        xs, ys = edge_coords(bnd)
        for x, y in zip(xs, ys):
            ax.plot(np.asarray(x) / 1000, np.asarray(y) / 1000, color="black", lw=0.8)
        if is_hai:
            sx = 357.483
            sy = 4089.2625
            ax.plot(sx, sy, marker="*", color="white", markeredgecolor="black", markersize=9, zorder=5)
            ax.annotate("Hanjiamao", (sx, sy), xytext=(-21, 5), textcoords="offset points", ha="right", fontsize=8.5, arrowprops=dict(arrowstyle="-",lw=.55,shrinkB=4))
        ax.set_title(title, fontsize=9.2)
        ax.set_aspect("equal")
        ax.set_xlabel("Easting (km)")
        ax.set_ylabel("Northing (km)")
        ax.tick_params(direction="out", length=2.5, width=0.6)
        ax.set_xlim(extent[0]-1.8, extent[1]+1.8)
        ax.set_ylim(extent[2]-1.8, extent[3]+1.8)
    # colorbar
    cax = fig.add_axes([0.25, 0.113, 0.5, 0.024])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label("Elevation (m)")
    fig.subplots_adjust(left=0.08, right=0.98, top=0.92, bottom=0.275, wspace=0.23)
    fig.savefig(OUT / "Figure_S2.pdf")
    fig.savefig(OUT / "Figure_S2.png", dpi=600)
    plt.close(fig)

    # ---------------- Figure S3: input-extent chain ----------------
    e3 = pd.read_csv(E3 / "E3_comparisons.csv")
    sel = e3[e3["reference"].eq("30km")].copy()
    order = ["B0", "5km", "10km", "15km", "20km"]
    sel["order"] = sel["candidate"].map({k: i for i, k in enumerate(order)})
    sel = sel.sort_values("order")
    x = np.arange(sel.shape[0])
    labels = ["B0", "5", "10", "15", "20"]
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.7))
    axes[0].plot(x, sel["mean_diff"], marker="o", color="#0072B2", label="Mean paired ΔIC")
    axes[0].plot(x, sel["mae"], marker="s", color="#D55E00", label="MAE")
    axes[0].set_xticks(x); axes[0].set_xticklabels(labels)
    axes[0].set_xlabel("Buffer (km)")
    axes[0].set_ylabel("IC difference")
    axes[0].set_title("(a) Difference from 30 km")
    axes[0].legend(frameon=False, loc="center right", fontsize=7.1)
    axes[0].axhline(0, color="0.5", lw=0.5)
    axes[1].bar(x, sel["d_reachable"], color="#009E73")
    axes[1].axhline(0, color="0.5", lw=0.5)
    axes[1].set_xticks(x); axes[1].set_xticklabels(labels)
    axes[1].set_xlabel("Buffer (km)")
    axes[1].set_ylabel("Reachable-cell change")
    axes[1].set_title("(b) Reachability change")
    axes[1].set_ylim(-116000,3000)
    axes[1].ticklabel_format(axis="y",style="plain")
    for i, n in enumerate(sel["d_reachable"]):
        axes[1].annotate(f"{int(n):,}".replace("-","−"),(i,n),xytext=(0,-4),textcoords="offset points",va="top",ha="center",fontsize=6.65)

    axes[2].plot(x, sel["hotspot_jaccard"], marker="o", color="#135c9a", label="Jaccard")
    axes[2].plot(x, sel["hotspot_recall"], marker="^", color="#b44b14", ls="--", label="Recall")
    axes[2].set_xticks(x); axes[2].set_xticklabels(labels)
    axes[2].set_xlabel("Buffer (km)")
    axes[2].set_ylim(0.979, 1.0004)
    axes[2].set_yticks([.980,.985,.990,.995,1])
    axes[2].set_title("(c) Hotspot overlap")
    axes[2].legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "Figure_S3.pdf")
    fig.savefig(OUT / "Figure_S3.png", dpi=600)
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
    empty_ref=set()
    mat = np.full((3, 3), np.nan)
    for i, p in enumerate([85, 90, 95]):
        for j, f in enumerate([0.25, 0.50, 0.75]):
            v = sub[(sub["percentile"].eq(p)) & (sub["coarse_fraction"].eq(f))]
            if len(v) and int(v.iloc[0]["union"]) > 0:
                if not v.iloc[0]["reference_hotspots"]: empty_ref.add((i,j))
                mat[i, j] = float(v.iloc[0]["jaccard"])
    im = ax.imshow(mat, vmin=0, vmax=0.75, cmap="viridis", origin="lower")
    for i in range(3):
        for j in range(3):
            if np.isfinite(mat[i, j]):
                rgb = np.array(im.cmap(im.norm(mat[i,j]))[:3])
                lum = np.dot(np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4),[.2126,.7152,.0722])
                suffix = "*" if (i,j) in empty_ref else ""
                ax.text(j,i,f"{mat[i,j]:.3f}"+suffix,ha="center",va="center",color="white" if lum<.179 else "black",fontsize=8.5)
                if (i,j)==(1,1):
                    ax.add_patch(Rectangle((.53,.53),.94,.94,fill=False,ec="white",lw=1.0))
                    ax.add_patch(Rectangle((.55,.55),.9,.9,fill=False,ec="#132731",lw=.5))
            else:
                ax.text(j, i, "NA", ha="center", va="center", fontsize=8.5)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["0.25", "0.50", "0.75"])
    ax.set_yticks([0, 1, 2]); ax.set_yticklabels(["P85", "P90", "P95"])
    ax.set_title(title, fontsize=9.0)
    ax.set_xlabel("Coarse hotspot fraction")
    ax.set_ylabel("Native percentile")
for ax in axes[0]:
    ax.set_xlabel("")
axes[0, 0].set_ylabel("Native percentile")
fig.subplots_adjust(hspace=0.25, wspace=0.19, bottom=.155, top=.93)
fig.text(.49,.024,"Box: primary rule (P90 / 0.50).     NA: both sets empty.     * Reference set empty.",fontsize=7.6,ha="center")
fig.colorbar(im, ax=axes.ravel().tolist(), fraction=0.025, pad=0.02, label="Hotspot Jaccard")
fig.savefig(OUT / "Figure_S4.pdf", bbox_inches="tight")
fig.savefig(OUT / "Figure_S4.png", dpi=600, bbox_inches="tight")
plt.close(fig)

if not S4_ONLY:
    # ---------------- Figure S5: threshold/network ----------------
    e6 = pd.read_csv(E6 / "E6_network_stats.csv")
    # remove duplicate DaliLarge 90m (rerun vs stored same rows) if duplicated
    e6 = e6.drop_duplicates(["domain", "grid", "factor"])
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.95))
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
    axes[0].set_xlabel("Threshold factor"); axes[0].set_ylabel("Drainage density (km/km²)"); axes[0].set_title("(a)")
    axes[1].set_xlabel("Threshold factor"); axes[1].set_ylabel("Channel heads"); axes[1].set_title("(b)")
    axes[2].set_xlabel("Threshold factor"); axes[2].set_ylabel("Mean path to target (km)"); axes[2].set_title("(c)")
    for a in axes:
        a.axvline(1,color="#a8acb2",ls=":",lw=.7,zorder=0)
    fig.legend(*axes[2].get_legend_handles_labels(), loc="lower center", ncol=5, frameon=False, fontsize=7.6, columnspacing=1.4,handlelength=1.7)
    fig.tight_layout(rect=[0,0.096,1,1])
    fig.savefig(OUT / "Figure_S5.pdf")
    fig.savefig(OUT / "Figure_S5.png", dpi=600)
    plt.close(fig)
    print("figures S2-S5 saved")
