# -*- coding: utf-8 -*-
"""E5: hotspot rule sensitivity on the large-domain 30/90/500 m outputs.

Rules: percentile in {85, 90, 95} of finite non-target native IC, aggregated
to 500 m by average, coarse hotspot if fraction >= {0.25, 0.50, 0.75}.
P90/0.50 is checked against the stored native-top10 metrics.
"""
import csv
import json
import os
import pathlib
import sys

import numpy as np
import rasterio
from rasterio.warp import reproject, Resampling

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E5_热点敏感性"
OUT.mkdir(parents=True, exist_ok=True)
SCENARIOS = ["fixed_5km2_w1", "adaptive_base"]
GRIDS = ["30m", "90m", "500m"]
PCTS = [85, 90, 95]
FRACS = [0.25, 0.50, 0.75]
NODATA = -9999.0


def read(path, masked=True):
    with rasterio.open(path) as s:
        a = s.read(1, masked=masked)
        arr = np.ma.filled(a.astype(np.float64), np.nan) if masked else a.astype(np.float64)
        return arr, s.transform, s.shape, s.crs


def native_hotspots(scenario, grid, pct):
    sc = ROOT / "result_大流域" / "resolutions" / grid / "scenarios" / scenario
    ic, transform, shape, crs = read(sc / "ic.tif")
    tgt, _, _, _ = read(sc / "target_used.tif")
    target = np.isfinite(tgt) & (tgt >= 0.5)
    fin = np.isfinite(ic) & (~target)
    cutoff = float(np.percentile(ic[fin], pct))
    hot = fin & (ic >= cutoff)
    rep_arr, _, _, _ = read(sc / "flow_accumulation_area_m2.tif")
    reporting = np.isfinite(rep_arr)
    return hot, cutoff, transform, shape, crs, reporting


class Ref:
    pass


def get_ref_grid(scenario):
    # common 500 m grid geometry from the stored common_grid files
    p = ROOT / "result_大流域" / "common_grid" / scenario / "30m_ic_500m.tif"
    with rasterio.open(p) as s:
        r = Ref(); r.transform = s.transform; r.crs = s.crs; r.shape = (s.height, s.width)
    return r


def load_common(scenario):
    arrays = {}
    for grid in ["12.5m", "30m", "90m", "500m"]:
        p = ROOT / "result_大流域" / "common_grid" / scenario / f"{grid}_ic_500m.tif"
        with rasterio.open(p) as s:
            arrays[grid] = s.read(1, masked=True).filled(np.nan).astype(np.float64)
    common = np.ones_like(arrays["30m"], dtype=bool)
    for a in arrays.values():
        common &= np.isfinite(a)
    return arrays, common


def main():
    rows = []
    reproduction = []
    diagnostics = []
    cached = {}
    for scenario in SCENARIOS:
        arrays, common = load_common(scenario)
        rg = get_ref_grid(scenario)
        print("====", scenario, "common cells", int(common.sum()), flush=True)
        for grid in GRIDS:
            for pct in PCTS:
                hot, cutoff, transform, shape, crs, reporting = native_hotspots(scenario, grid, pct)
                cached[(scenario, grid, pct)] = (hot, cutoff, transform, shape, crs, reporting)
                stored_match = None
                if pct == 90:
                    p_stored = ROOT / "result_大流域" / "resolutions" / grid / "scenarios" / scenario / "hotspot_top10.tif"
                    if p_stored.exists():
                        with rasterio.open(p_stored) as s:
                            st = s.read(1, masked=True).filled(np.nan).astype(np.float64)
                        both = np.isfinite(st)
                        stored_match = float(100.0 * np.mean(hot[both] == (st[both] == 1))) if both.any() else None
                for frac in FRACS:
                    # coarse fraction on the 500 m grid
                    with rasterio.open(ROOT / "result_大流域" / "common_grid" / scenario / "30m_ic_500m.tif") as ss:
                        ref_t, ref_crs, ref_shape = ss.transform, ss.crs, (ss.height, ss.width)
                    dest = np.full(ref_shape, np.nan, dtype=np.float32)
                    src = np.where(hot, 1.0, 0.0).astype(np.float32)
                    src[~reporting] = np.nan
                    reproject(source=src, destination=dest, src_transform=transform, src_crs=crs,
                              src_nodata=np.nan, dst_transform=ref_t, dst_crs=ref_crs,
                              dst_nodata=np.nan, resampling=Resampling.average)
                    frac_arr = dest.astype(np.float64)
                    coarse = np.isfinite(frac_arr) & (frac_arr >= frac)
                    # native retention
                    rows_nz, cols_nz = np.nonzero(hot)
                    xs = transform.c + (cols_nz + 0.5) * transform.a
                    ys = transform.f + (rows_nz + 0.5) * transform.e
                    ccol = np.floor((xs - ref_t.c) / ref_t.a).astype(np.int64)
                    crow = np.floor((ys - ref_t.f) / ref_t.e).astype(np.int64)
                    inside = (ccol >= 0) & (ccol < ref_shape[1]) & (crow >= 0) & (crow < ref_shape[0])
                    fvals = np.full(inside.size, np.nan)
                    fvals[inside] = frac_arr[crow[inside], ccol[inside]]
                    retained_inside = inside & (fvals >= frac)
                    native_n = int(hot.sum())
                    ret_all = int(retained_inside.sum())
                    inside_n = int(inside.sum())
                    diag = {"scenario": scenario, "grid": grid, "percentile": pct, "coarse_frac": frac,
                            "stored_p90_match_pct": stored_match,
                            "native_hotspots": native_n, "native_hotspots_inside_common_grid": inside_n,
                            "native_retained": ret_all,
                            "native_retention_pct": round(100.0 * ret_all / native_n, 2) if native_n else None,
                            "native_retention_inside_pct": round(100.0 * int((retained_inside & inside).sum()) / inside_n, 2) if inside_n else None,
                            "coarse_hotspots_unmasked": int(coarse.sum()),
                            "coarse_hotspots_common": int((coarse & common).sum()),
                            "cutoff": cutoff}
                    diagnostics.append(diag)
                    # compare each grid against 30m reference for the same rule
                    if grid == "30m":
                        continue
                    ref_hot_native, ref_cut, ref_tr, ref_sh, ref_crs, ref_rep = cached[(scenario, "30m", pct)]
                    dest_r = np.full(ref_shape, np.nan, dtype=np.float32)
                    src_r = np.where(ref_hot_native, 1.0, 0.0).astype(np.float32)
                    src_r[~ref_rep] = np.nan
                    reproject(source=src_r, destination=dest_r, src_transform=ref_tr, src_crs=ref_crs,
                              src_nodata=np.nan, dst_transform=ref_t, dst_crs=ref_crs,
                              dst_nodata=np.nan, resampling=Resampling.average)
                    ref_coarse = np.isfinite(dest_r) & (dest_r >= frac)
                    cand = coarse & common
                    ref = ref_coarse & common
                    inter = int((cand & ref).sum()); union = int((cand | ref).sum())
                    rows.append({
                        "scenario": scenario, "percentile": pct, "coarse_fraction": frac,
                        "candidate_grid": grid, "reference_grid": "30m",
                        "n_common": int(common.sum()),
                        "candidate_hotspots": int(cand.sum()),
                        "reference_hotspots": int(ref.sum()),
                        "candidate_area_km2": int(cand.sum()) * 0.25,
                        "reference_area_km2": int(ref.sum()) * 0.25,
                        "intersection": inter, "union": union,
                        "jaccard": (inter / union) if union else None,
                        "precision": (inter / int(cand.sum())) if cand.sum() else None,
                        "recall": (inter / int(ref.sum())) if ref.sum() else None,
                        "empty_reference": int(ref.sum()) == 0, "empty_candidate": int(cand.sum()) == 0,
                        "status": "ok" if (cand.sum() and ref.sum()) else "empty_set",
                    })
        # P90/0.50 reproduction check against the stored native top10 comparison
        # (stored common_grid hotspot fractions, same common mask)
        for grid in ["90m", "500m"]:
            sf = ROOT / "result_大流域" / "common_grid" / scenario / f"{grid}_hotspot_fraction_500m.tif"
            rf = ROOT / "result_大流域" / "common_grid" / scenario / "30m_hotspot_fraction_500m.tif"
            with rasterio.open(sf) as s: h = s.read(1, masked=True).filled(np.nan).astype(np.float64)
            with rasterio.open(rf) as s: hr = s.read(1, masked=True).filled(np.nan).astype(np.float64)
            cand = np.isfinite(h) & (h >= 0.5) & common
            ref = np.isfinite(hr) & (hr >= 0.5) & common
            inter = int((cand & ref).sum()); union = int((cand | ref).sum())
            reproduction.append({"scenario": scenario, "candidate_grid": grid, "reference_grid": "30m",
                                 "candidate_hotspots": int(cand.sum()), "reference_hotspots": int(ref.sum()),
                                 "intersection": inter, "union": union,
                                 "jaccard": inter / union if union else None,
                                 "recall": inter / int(ref.sum()) if ref.sum() else None})
    with (OUT / "E5_matrix.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        keys = list(rows[0].keys()); w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    with (OUT / "E5_native_retention.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        keys = list(diagnostics[0].keys()); w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(diagnostics)
    with (OUT / "E5_reproduction.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        keys = list(reproduction[0].keys()); w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(reproduction)
    (OUT / "E5_summary.json").write_text(json.dumps({"matrix_rows": len(rows), "retention_rows": len(diagnostics), "reproduction": reproduction}, indent=2), encoding="utf-8")
    print("saved E5", len(rows), len(diagnostics))


if __name__ == "__main__":
    main()
