# -*- coding: utf-8 -*-
"""E3: large-domain 30 m baseline-weighted application under the original
domain mask (B0) and 5/10/15/20/30 km buffers.

Uses the same raw inputs and the logic of R1M3_large_buffers.py.  Saves full
reporting-polygon states (A, D_dn, IC, target, reachable, D8 direction, fill
flag) for detailed comparison with the 30 km reference and B0.
"""
import csv
import json
import os
import pathlib
import sys
import time

import numpy as np
import rasterio
from rasterio import features, windows
from rasterio.warp import reproject, Resampling
from scipy.stats import spearmanr

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
REPO = pathlib.Path(__file__).resolve().parents[2]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))
from gullyconn.ic_core import (  # noqa: E402
    flow_accumulation_area, forward_accumulate_serial, horn_slope_tangent,
    make_graph, priority_flood_epsilon, reverse_resistance_serial, run_state,
    synthesize_ic,
)

OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E3_输入范围"
OUT.mkdir(parents=True, exist_ok=True)
DEM = ROOT / "30m" / "30m.tif"
LC = ROOT / "landuse" / "2022landuse.tif"
BND = ROOT / "大中小流域实验数据" / "大流域" / "边界_albers.shp"
TH = 74.05684692262435
BASE_W = {1: 0.327, 2: 0.090, 3: 0.085, 4: 0.101, 5: 1.000, 7: 1.000, 8: 0.200}
EPS = 1e-6
BUFFERS = ["B0", 5, 10, 15, 20, 30]

import geopandas as gpd  # noqa: E402

gdf = gpd.read_file(BND)


def dir_codes(graph, shape):
    nrows, ncols = shape
    vf = graph.valid_flat
    rec = graph.receiver
    dirs = np.full(vf.size, 255, dtype=np.uint8)
    idx = np.flatnonzero(vf)
    r = rec[idx]
    has = (r >= 0) & vf[np.maximum(r, 0)]
    rr, cc = idx[has] // ncols, idx[has] % ncols
    dr = (r[has] // ncols) - rr
    dc = (r[has] % ncols) - cc
    for (ddr, ddc), code in {(-1, 0): 2, (-1, 1): 1, (0, 1): 0, (1, 1): 7,
                             (1, 0): 6, (1, -1): 5, (0, -1): 4, (-1, -1): 3}.items():
        m = (dr == ddr) & (dc == ddc)
        dirs[idx[has][m]] = code
    return dirs.reshape(nrows, ncols)


def run_one(km):
    tag = "B0" if km == "B0" else f"{int(km)}km"
    npz_path = OUT / f"state_{tag}.npz"
    meta_path = OUT / f"meta_{tag}.json"
    if npz_path.exists() and meta_path.exists():
        print("skip existing", tag, flush=True)
        return json.loads(meta_path.read_text(encoding="utf-8"))
    t0 = time.perf_counter()
    if km == "B0":
        region = gdf.to_crs(rasterio.open(DEM).crs).geometry.union_all()
        buffered = region
    else:
        region = gdf.to_crs(rasterio.open(DEM).crs).geometry.union_all()
        buffered = region.buffer(float(km) * 1000.0)
    with rasterio.open(DEM) as s:
        tr, W, H, crs = s.transform, s.width, s.height, s.crs
        win = windows.from_bounds(*buffered.bounds, transform=tr).round_offsets().round_lengths()
        clipped = win.intersection(windows.Window(0, 0, W, H))
        truncated = (int(clipped.width) != int(win.width)) or (int(clipped.height) != int(win.height))
        wtr = s.window_transform(clipped)
        data = s.read(1, masked=True, window=clipped).filled(np.nan).astype(np.float64)
    valid = np.isfinite(data)
    inside = features.rasterize([(buffered, 1)], out_shape=data.shape, transform=wtr, fill=0, dtype="uint8").astype(bool)
    valid &= inside
    data[~valid] = np.nan
    orig_mask = features.rasterize([(region, 1)], out_shape=data.shape, transform=wtr, fill=0, dtype="uint8").astype(bool)
    # land cover on this window (nearest)
    lc = np.zeros(data.shape, dtype=np.float32)
    with rasterio.open(LC) as s:
        reproject(source=rasterio.band(s, 1), destination=lc, src_transform=s.transform, src_crs=s.crs,
                  dst_transform=wtr, dst_crs=crs, resampling=Resampling.nearest, src_nodata=s.nodata, dst_nodata=0)
    codes = np.rint(lc).astype(np.int16)
    valid &= (codes >= 1) & (codes <= 8) & (codes != 6)
    water = valid & (codes == 5)
    weight = np.full(data.shape, np.nan)
    for c, wv in BASE_W.items():
        weight[valid & (codes == c)] = wv
    cond = priority_flood_epsilon(data, valid); cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, abs(wtr.a), abs(wtr.e), 0.005, 10.0)
    graph = make_graph(cond, valid, abs(wtr.a), abs(wtr.e))
    vf = graph.valid_flat
    cell_area = abs(wtr.a) * abs(wtr.e)
    acc = flow_accumulation_area(graph, cell_area)
    target = (vf & (acc >= TH * 1e6)) | water.ravel()
    target &= vf
    tl = np.where(target, 1, 0).astype(np.int32)
    wf = np.where(vf, np.nan_to_num(weight, nan=1.0).ravel(), 1.0)
    sf = slope.ravel()
    st, _ = run_state(graph, wf, sf, cell_area, target, tl, threads=1, epsilon=EPS, parallel=False, mask_target=True)
    shape = data.shape
    filled = (np.abs(cond - data) > 0)
    dirs = dir_codes(graph, shape)
    # reporting polygon cells
    gids = (np.nonzero(orig_mask)[0].astype(np.int64) + int(clipped.row_off)) * W + (np.nonzero(orig_mask)[1].astype(np.int64) + int(clipped.col_off))
    def rep(a):
        return a.reshape(shape)[orig_mask]
    reach = np.isfinite(st.d_down) & vf
    np.savez_compressed(
        npz_path,
        gids=gids.astype(np.int64),
        ic=rep(st.ic).astype(np.float64),
        area=rep(st.area).astype(np.float64),
        d_down=rep(st.d_down).astype(np.float64),
        target=rep(target.reshape(shape)).astype(np.uint8),
        reach=rep(reach.reshape(shape)).astype(np.uint8),
        dirs=rep(dirs).astype(np.uint8),
        filled=rep(filled).astype(np.uint8),
    )
    meta = {
        "tag": tag, "km": km, "truncated": bool(truncated),
        "window_shape": [int(data.shape[0]), int(data.shape[1])],
        "n_valid_window": int(vf.sum()), "n_target_window": int(target.sum()),
        "n_reporting_cells": int(orig_mask.sum()),
        "n_reporting_valid": int((vf.reshape(shape) & orig_mask).sum()),
        "n_reporting_finite_ic": int((np.isfinite(st.ic.reshape(shape)) & orig_mask & (~target.reshape(shape))).sum()),
        "n_reporting_target": int((target.reshape(shape) & orig_mask).sum()),
        "ic_mean": float(np.nanmean(st.ic.reshape(shape)[orig_mask & (~target.reshape(shape))])),
        "ic_median": float(np.nanmedian(st.ic.reshape(shape)[orig_mask & (~target.reshape(shape))])),
        "ic_std": float(np.nanstd(st.ic.reshape(shape)[orig_mask & (~target.reshape(shape))])),
        "filled_reporting": int((filled & orig_mask).sum()),
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print("done", tag, meta, flush=True)
    return meta


def load_state(tag):
    z = np.load(OUT / f"state_{tag}.npz")
    return {k: z[k] for k in z.files}


def compare(cand_tag, ref_tag, out_rows, out_errors):
    c = load_state(cand_tag); r = load_state(ref_tag)
    assert np.array_equal(c["gids"], r["gids"])
    n_rep = c["gids"].size
    c_ic = c["ic"]; r_ic = r["ic"]
    c_fin = np.isfinite(c_ic) & (c["target"] == 0); r_fin = np.isfinite(r_ic) & (r["target"] == 0)
    common = c_fin & r_fin
    ic_diff = c_ic[common] - r_ic[common]
    absd = np.abs(ic_diff)
    row = {
        "candidate": cand_tag, "reference": ref_tag, "n_reporting": int(n_rep),
        "n_common_finite": int(common.sum()),
        "d_finite_ic": int(c_fin.sum()) - int(r_fin.sum()),
        "d_reachable": int(c["reach"].sum()) - int(r["reach"].sum()),
        "d_target": int(c["target"].sum()) - int(r["target"].sum()),
        "target_changed": int((c["target"] != r["target"]).sum()),
        "lost_reachable": int((((r["reach"] == 1) & (c["reach"] == 0))).sum()),
        "gained_reachable": int((((r["reach"] == 0) & (c["reach"] == 1))).sum()),
        "ic_cand_mean": float(np.mean(c_ic[c_fin])), "ic_ref_mean": float(np.mean(r_ic[r_fin])),
        "mean_diff": float(np.mean(ic_diff)), "median_diff": float(np.median(ic_diff)),
        "mae": float(np.mean(np.abs(ic_diff))), "rmse": float(np.sqrt(np.mean(ic_diff ** 2))),
        "p95_abs": float(np.percentile(np.abs(ic_diff), 95)), "p99_abs": float(np.percentile(np.abs(ic_diff), 99)),
        "max_abs": float(np.max(np.abs(ic_diff))),
        "spearman": float(spearmanr(c_ic[common], r_ic[common]).correlation),
        "a_mean_abs_diff": float(np.mean(np.abs(c["area"] - r["area"]))),
        "a_max_abs_diff": float(np.max(np.abs(c["area"] - r["area"]))),
        "dir_changed_cells": int((c["dirs"] != r["dirs"]).sum()),
        "dir_changed_frac": float(np.mean(c["dirs"] != r["dirs"])),
        "hotspot_cand_cells": None, "hotspot_ref_cells": None,
    }
    # quantiles of candidate and reference
    for q in (10, 25, 50, 75, 90, 95):
        row[f"cand_p{q:02d}"] = float(np.percentile(c_ic[c_fin], q))
        row[f"ref_p{q:02d}"] = float(np.percentile(r_ic[r_fin], q))
    # hotspots: top 10% of finite non-target IC within the reporting polygon
    def hotspot(a, fin):
        vals = a[fin]
        cut = np.percentile(vals, 90)
        return fin & (a >= cut), cut
    ch, ccut = hotspot(c_ic, c_fin); rh, rcut = hotspot(r_ic, r_fin)
    inter = int((ch & rh).sum()); union = int((ch | rh).sum())
    row.update({
        "hotspot_cand_cells": int(ch.sum()), "hotspot_ref_cells": int(rh.sum()),
        "hotspot_cand_km2": int(ch.sum()) * 900 / 1e6, "hotspot_ref_km2": int(rh.sum()) * 900 / 1e6,
        "hotspot_intersection": inter, "hotspot_union": union,
        "hotspot_jaccard": inter / union if union else None,
        "hotspot_recall": inter / int(rh.sum()) if rh.sum() else None,
        "hotspot_precision": inter / int(ch.sum()) if ch.sum() else None,
        "hotspot_cut_cand": ccut, "hotspot_cut_ref": rcut,
    })
    # high-error diagnostics
    thr = np.percentile(absd, 99)
    high_idx = np.flatnonzero(common)[absd >= thr]
    row["high_error_threshold_abs"] = float(thr)
    row["high_error_cells"] = int(high_idx.size)
    row["high_error_fill_any_frac"] = float((((c["filled"][high_idx] == 1) | (r["filled"][high_idx] == 1))).mean()) if high_idx.size else None
    row["high_error_target_changed_frac"] = float((c["target"][high_idx] != r["target"][high_idx]).mean()) if high_idx.size else None
    row["high_error_dir_changed_frac"] = float((c["dirs"][high_idx] != r["dirs"][high_idx]).mean()) if high_idx.size else None
    out_rows.append(row)
    # save top 100 error locations (only the largest |diff|)
    order = np.argsort(-np.abs(c_ic[high_idx] - r_ic[high_idx]))[:100] if high_idx.size else []
    for o in order:
        i = high_idx[o]
        out_errors.append({"candidate": cand_tag, "reference": ref_tag, "gid": int(c["gids"][i]),
                           "ic_candidate": float(c_ic[i]), "ic_reference": float(r_ic[i]),
                           "abs_diff": float(abs(c_ic[i] - r_ic[i])),
                           "target_candidate": int(c["target"][i]), "target_reference": int(r["target"][i]),
                           "dir_candidate": int(c["dirs"][i]), "dir_reference": int(r["dirs"][i]),
                           "filled_candidate": int(c["filled"][i]), "filled_reference": int(r["filled"][i])})
    return row


def main():
    metas = []
    for km in BUFFERS:
        metas.append(run_one(km))
    rows = []; errors = []
    # candidate versus 30 km
    for km in BUFFERS:
        if km == 30:
            continue
        tag = "B0" if km == "B0" else f"{int(km)}km"
        compare(tag, "30km", rows, errors)
    # candidate versus B0 (impact of extension beyond the true domain)
    for km in BUFFERS:
        if km == "B0":
            continue
        tag = f"{int(km)}km"
        compare(tag, "B0", rows, errors)
    with (OUT / "E3_comparisons.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        keys = []
        for r in rows:
            for k in r:
                if k not in keys: keys.append(k)
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    with (OUT / "E3_top_error_locations.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        keys = list(errors[0].keys()) if errors else []
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(errors)
    (OUT / "E3_metas.json").write_text(json.dumps(metas, indent=2), encoding="utf-8")
    (OUT / "E3_comparisons.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print("done E3", len(rows), "comparisons", len(errors), "top errors")


if __name__ == "__main__":
    main()
