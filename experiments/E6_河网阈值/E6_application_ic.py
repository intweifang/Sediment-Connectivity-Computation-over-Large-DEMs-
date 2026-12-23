# -*- coding: utf-8 -*-
"""E6 addendum: application IC and hotspots for threshold-selected channel networks.

For each domain and threshold factor (0.5, 0.75, 1, 1.25, 1.5), the target is
the stream network (area >= factor*T) plus water (application mask), the weight
is the baseline 2022 YRCC_LPLC weight, and IC is computed with the full-domain
recurrence (M1).  All comparisons are against T (factor 1).
"""
import csv
import json
import os
import pathlib
import sys
import numpy as np
import rasterio
from scipy.stats import spearmanr

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
REPO = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "experiments" / "E1_第二研究区"))
import E6_run as E6  # noqa: E402
import e1_lib as L  # noqa: E402
from gullyconn.ic_core import (  # noqa: E402
    horn_slope_tangent, run_state, flow_accumulation_area,
)

OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E6_河网阈值"
FACTORS = [1.0, 0.5, 0.75, 1.25, 1.5]
TARGETS = [
    ("DaliSmall", "30m", 6.700187503509587, "小流域"),
    ("DaliMiddle", "30m", 30.07882518043099, "中流域"),
    ("DaliLarge", "30m", 74.05684692262435, "大流域"),
    ("DaliLarge", "90m", 9.047357242349298, "大流域"),
    ("Hailiutu", "30m", 3.674661940736688, None),
]
BASE_W = {1: 0.327, 2: 0.090, 3: 0.085, 4: 0.101, 5: 1.000, 7: 1.000, 8: 0.200}
EPS = 1e-6


def load_domain(dom, res):
    if dom == "Hailiutu":
        grid, valid, _ = L.load_hailiutu_30m()
        with rasterio.open(ROOT.parent / "landuse" / "2022_landcover.tif") as s:
            from rasterio.warp import reproject, Resampling
            lc = np.zeros(grid.array.shape, dtype=np.int16)
            reproject(source=rasterio.band(s, 1), destination=lc, src_transform=s.transform,
                      src_crs=s.crs, src_nodata=s.nodata, dst_transform=grid.profile["transform"],
                      dst_crs=grid.profile["crs"], dst_nodata=0, resampling=Resampling.nearest)
        valid = valid & (lc >= 1) & (lc <= 8) & (lc != 6)
        weights = np.full(grid.array.shape, 1.0)
        with np.errstate(invalid="ignore"):
            weights[~valid] = 1.0
        for c, w in BASE_W.items():
            weights[(lc == c) & valid] = w
        water = (lc == 5) & valid
        dem = grid.array.astype(float); dem[~valid] = np.nan
        cond = E6.priority_flood_epsilon(dem, valid); cond[~valid] = np.nan
        graph = E6.make_graph(cond, valid, grid.xres, grid.yres)
        acc = E6.flow_accumulation_area(graph, grid.cell_area)
        return grid, valid, cond, graph, acc, weights, water
    key = {"DaliSmall": "小流域", "DaliMiddle": "中流域", "DaliLarge": "大流域"}[dom]
    grid = E6.read_dem(ROOT / f"result_{key}" / "preprocessed" / res / "dem.tif")
    valid = grid.valid.copy()
    with rasterio.open(ROOT / f"result_{key}" / "preprocessed" / res / "landcover.tif") as s:
        lc = s.read(1)
    # Use the same land-cover-valid domain as E3/the archived application. E6 originally
    # built the graph on DEM-valid cells and then passed weight_used (-9999 outside the
    # land-cover domain), which produced 30,364 extra unreachable cells in the 1.0T check.
    valid &= (lc >= 1) & (lc <= 8) & (lc != 6)
    with rasterio.open(ROOT / f"result_{key}" / "resolutions" / res / "scenarios" / "adaptive_base" / "weight_used.tif") as s:
        weights = s.read(1).astype(float)
    weights = np.where(np.isfinite(weights) & (weights > 0), weights, 1.0)
    water = (lc == 5) & valid
    cond, graph, acc = E6.build(grid, valid)
    return grid, valid, cond, graph, acc, weights, water


def top_hot(ic, finite, target):
    arr = ic[np.isfinite(ic) & finite & (~target)]
    cutoff = float(np.percentile(arr, 90)) if arr.size else np.nan
    return np.isfinite(ic) & finite & (~target) & (ic >= cutoff), cutoff


def main():
    rows = []
    validation = []
    for dom, res, T, key in TARGETS:
        print("====", dom, res, T, flush=True)
        grid, valid, cond, graph, acc, weights, water = load_domain(dom, res)
        vf = graph.valid_flat
        slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
        n = vf.size
        wf = weights.ravel(); sf = slope.ravel()
        # reference at factor 1
        ref = None
        for f in FACTORS:
            thr = f * T
            stream = vf & np.isfinite(acc) & (acc >= thr * 1e6)
            target = (stream | water.ravel()) & vf
            tl = np.where(target, 1, 0).astype(np.int32)
            st, _ = run_state(graph, wf, sf, grid.cell_area, target, tl, threads=1,
                              epsilon=EPS, parallel=False, mask_target=False)
            ic = st.ic.astype(float)
            finite = vf & np.isfinite(ic) & (~target)
            hot, cutoff = top_hot(ic, vf, target)
            row = {
                "domain": dom, "grid": res, "threshold_km2": T, "factor": f,
                "threshold_used_km2": thr,
                "n_valid": int(vf.sum()), "n_target_app": int(target.sum()),
                "n_water": int(water.sum()), "n_target_nostream": int(((~stream) & water.ravel() & vf).sum()),
                "stream_cells_areaonly": int(stream.sum()),
                "n_finite_ic": int(finite.sum()),
                "ic_mean": float(np.mean(ic[finite])) if finite.any() else None,
                "ic_median": float(np.median(ic[finite])) if finite.any() else None,
                "hotspot_n": int(hot.sum()), "hotspot_cutoff": cutoff,
            }
            if f == 1.0:
                ref = {"ic": ic.copy(), "finite": finite.copy(), "hot": hot.copy(), "target": target.copy()}
                maxorder = None
                # validate against stored application IC where available
                if dom != "Hailiutu":
                    pstore = ROOT / f"result_{key}" / "resolutions" / res / "scenarios" / "adaptive_base" / "ic.tif"
                    with rasterio.open(pstore) as s:
                        stored = s.read(1).astype(float)
                    stored[np.abs(stored + 9999) < 1e-6] = np.nan
                    stored = stored.ravel()
                    common = finite & np.isfinite(stored)
                    if common.any():
                        d = ic[common] - stored[common]
                        validation.append({"domain": dom, "grid": res, "n_common": int(common.sum()),
                                           "mean_diff": float(np.mean(d)), "rmse": float(np.sqrt(np.mean(d*d))),
                                           "max_abs": float(np.max(np.abs(d)))})
                # save T IC
                out = OUT / f"E6_appIC_T_{dom}_{res}.tif"
                with rasterio.open(out, "w", driver="GTiff", height=grid.array.shape[0], width=grid.array.shape[1],
                                   count=1, dtype="float32", crs=grid.profile["crs"], transform=grid.profile["transform"],
                                   nodata=-9999, compress="deflate") as dst:
                    dst.write(np.where(vf, ic, -9999).reshape(grid.array.shape).astype("float32"), 1)
            elif ref is not None:
                common = finite & ref["finite"]
                if common.any():
                    row["spearman_vs_T"] = float(spearmanr(ic[common], ref["ic"][common]).statistic)
                inter = int((hot & ref["hot"] & common).sum())
                union = int(((hot | ref["hot"]) & common).sum())
                row["hot_common_finite"] = int(common.sum())
                row["hot_intersection"] = inter
                row["hot_union"] = union
                row["hot_jaccard_vs_T"] = inter / union if union else None
                row["hot_recall_vs_T"] = inter / int((ref["hot"] & common).sum()) if (ref["hot"] & common).any() else None
            rows.append(row)
            print(f, "target", int(target.sum()), "finite", int(finite.sum()), "hot", int(hot.sum()), flush=True)
        del grid, valid, cond, graph, acc, weights, water, wf, sf, ref
    keys = list(rows[0].keys())
    for row in rows:
        for k in row:
            if k not in keys:
                keys.append(k)
    with (OUT / "E6_application_ic_hotspots.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    with (OUT / "E6_application_validation.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        if validation:
            w = csv.DictWriter(fh, fieldnames=list(validation[0].keys())); w.writeheader(); w.writerows(validation)
        else:
            fh.write("")
    (OUT / "E6_application_meta.json").write_text(json.dumps({
        "title": "E6 application IC/hotspots",
        "target": "stream network at factor*T plus water (application mask)",
        "weights": "baseline 2022 YRCC_LPLC",
        "hotspot_rule": "top 10% of finite non-target IC",
        "reference": "factor 1 (T)",
        "rows": len(rows), "validation": validation,
    }, indent=2), encoding="utf-8")
    print("saved", len(rows), "rows", flush=True)


if __name__ == "__main__":
    main()
