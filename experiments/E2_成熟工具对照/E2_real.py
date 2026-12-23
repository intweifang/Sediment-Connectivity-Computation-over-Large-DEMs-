# -*- coding: utf-8 -*-
"""E2 real-terrain comparison with PyGeoprocessing routing components."""
import csv
import json
import os
import pathlib
import sys
import time

import numpy as np
import rasterio

OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve() / "返修" / "本轮执行")).expanduser().resolve() / "E2_成熟工具对照"
DLL = OUT / "dll"
os.add_dll_directory(str(DLL))

os.environ["PATH"] = str(DLL) + os.pathsep + os.environ["PATH"]
_arcgis = os.environ.get("ARCGIS_HOME")
if _arcgis:
    _arcbin = pathlib.Path(_arcgis) / "bin"
    if _arcbin.is_dir():
        os.add_dll_directory(str(_arcbin))
        os.environ["PATH"] = str(_arcbin) + os.pathsep + os.environ["PATH"]
import osgeo.gdal as gdal  # noqa: E402
gdal.__version__ = "3.10.2"
from pygeoprocessing.routing import distance_to_channel_d8, flow_accumulation_d8  # noqa: E402
import pygeoprocessing  # noqa: E402

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
E1 = pathlib.Path(__file__).resolve().parents[1] / "E1_第二研究区"
if str(E1) not in sys.path:
    sys.path.insert(0, str(E1))
REPO = pathlib.Path(__file__).resolve().parents[2]
if str(REPO / "experiments" / "RT1") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments" / "RT1"))
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))
import e1_lib as L  # noqa: E402
from gullyconn.ic_core import (  # noqa: E402
    flow_accumulation_area, horn_slope_tangent, make_graph, priority_flood_epsilon,
    read_dem, run_state, synthesize_ic,
)

E = 1e-6
OUTREAL = OUT / "real"
OUTREAL.mkdir(parents=True, exist_ok=True)

DIRMAP = {(0, 1): 0, (-1, 1): 1, (-1, 0): 2, (-1, -1): 3, (0, -1): 4, (1, -1): 5, (1, 0): 6, (1, 1): 7}
CODE_OFFSETS = {0: (0, 1), 1: (-1, 1), 2: (-1, 0), 3: (-1, -1), 4: (0, -1), 5: (1, -1), 6: (1, 0), 7: (1, 1)}


def write_tif(path, arr, dtype, transform, crs, nodata=None):
    with rasterio.open(path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                       dtype=dtype, crs=crs, transform=transform, nodata=nodata, compress="lzw",
                       tiled=True, blockxsize=256, blockysize=256) as ds:
        ds.write(arr.astype(dtype), 1)
    return path


def encode_direction(receiver, valid_2d):
    nrows, ncols = valid_2d.shape
    vf = valid_2d.ravel()
    dirs = np.full(vf.size, 255, dtype=np.uint8)
    idx = np.flatnonzero(vf)
    r = receiver[idx]
    rr, cc = idx // ncols, idx % ncols
    has = (r >= 0) & vf[np.maximum(r, 0)]
    rr_h, cc_h, r_h = rr[has], cc[has], r[has]
    dr = (r_h // ncols) - rr_h
    dc = (r_h % ncols) - cc_h
    codes = np.full(r_h.size, 255, dtype=np.uint8)
    for (ddr, ddc), code in DIRMAP.items():
        m = (dr == ddr) & (dc == ddc)
        codes[m] = code
    dirs[idx[has]] = codes
    # receiver=-1 cells: point to an invalid/out-of-bounds neighbor when possible
    rest = idx[~has]
    n_interior = 0
    for i in rest:
        r0, c0 = i // ncols, i % ncols
        chosen = None
        # prefer a direction that leaves the raster or leaves the valid mask
        for code in (0, 7, 6, 5, 4, 3, 2, 1):
            dr_, dc_ = CODE_OFFSETS[code]
            rn, cn = r0 + dr_, c0 + dc_
            if rn < 0 or rn >= nrows or cn < 0 or cn >= ncols or not vf[rn * ncols + cn]:
                chosen = code; break
        if chosen is None:
            n_interior += 1
            # cannot represent an interior sink as a direction; set nodata
            continue
        dirs[i] = chosen
    return dirs.reshape(valid_2d.shape), n_interior


def load_case(case):
    if case == "dali_small_30m_w1":
        grid = read_dem(ROOT / "result_小流域" / "preprocessed" / "30m" / "dem.tif")
        valid = grid.valid
        sc = ROOT / "result_小流域" / "resolutions" / "30m" / "scenarios" / "fixed_5km2_w1"
        with rasterio.open(sc / "weight_used.tif") as s:
            w = s.read(1, masked=True).filled(1.0).astype(np.float64)
        with rasterio.open(sc / "target_used.tif") as s:
            target = s.read(1, masked=True).filled(0)
        target = (target == 1) | (target == True)  # noqa: E712
        wf = w.ravel(); target = target.ravel() & grid.valid.ravel()
    elif case == "dali_small_30m_base":
        grid = read_dem(ROOT / "result_小流域" / "preprocessed" / "30m" / "dem.tif")
        valid = grid.valid
        sc = ROOT / "result_小流域" / "resolutions" / "30m" / "scenarios" / "fixed_5km2_base"
        with rasterio.open(sc / "weight_used.tif") as s:
            w = s.read(1, masked=True).filled(1.0).astype(np.float64)
        with rasterio.open(sc / "target_used.tif") as s:
            target = s.read(1, masked=True).filled(0)
        target = ((target == 1) | (target == True)).ravel() & grid.valid.ravel()  # noqa: E712
        wf = w.ravel()
    elif case == "hailiutu_30m_w1":
        grid, valid, _ = L.load_hailiutu_30m()
        # 5 km2 pure area target (no landcover available)
        dem = grid.array.astype(np.float64); dem[~valid] = np.nan
        cond = priority_flood_epsilon(dem, valid); cond[~valid] = np.nan
        graph0 = make_graph(cond, valid, grid.xres, grid.yres)
        acc = flow_accumulation_area(graph0, grid.cell_area)
        target = (graph0.valid_flat & (acc >= 5.0e6))
        wf = np.ones(graph0.valid_flat.size, dtype=np.float64)
        # use precomputed graph later; valid mask is grid.valid
    else:
        raise ValueError(case)
    dem = grid.array.astype(np.float64); dem[~valid] = np.nan
    xres, yres = grid.xres, grid.yres
    cond = priority_flood_epsilon(dem, valid); cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, xres, yres, 0.005, 10.0)
    graph = make_graph(cond, valid, xres, yres)
    vf = graph.valid_flat
    tl = np.where(target, 1, 0).astype(np.int32)
    st, _ = run_state(graph, wf, slope.ravel(), grid.cell_area, target, tl, threads=1, epsilon=E, parallel=False, mask_target=True)
    return grid, valid, graph, target, wf, slope, st


def metrics(name, ref, cand, mask):
    fin = mask & np.isfinite(ref) & np.isfinite(cand)
    d = cand[fin] - ref[fin]
    return {"component": name, "n_common": int(fin.sum()),
            "rmse": float(np.sqrt(np.mean(d ** 2))) if d.size else None,
            "mae": float(np.mean(np.abs(d))) if d.size else None,
            "bias": float(np.mean(d)) if d.size else None,
            "max_abs": float(np.max(np.abs(d))) if d.size else None}


def run_case(case):
    print("====", case, flush=True)
    grid, valid, graph, target, wf, slope, ref = load_case(case)
    vf = graph.valid_flat
    nrows, ncols = graph.nrows, graph.ncols
    transform = grid.profile["transform"]
    crs = grid.profile["crs"]
    # flow direction and channel rasters
    dirs, n_interior = encode_direction(graph.receiver, valid)
    fd_path = write_tif(OUTREAL / f"{case}_dir.tif", dirs, "uint8", transform, crs, nodata=255)
    ch_path = write_tif(OUTREAL / f"{case}_channel.tif", np.where(target.reshape(nrows, ncols), 1, 0).astype(np.uint8), "uint8", transform, crs, nodata=0)
    # weights
    area_w = write_tif(OUTREAL / f"{case}_w_area.tif", np.where(valid, grid.cell_area, 0.0), "float64", transform, crs, nodata=None)
    fw_arr = np.where(valid, grid.cell_area * wf.reshape(nrows, ncols), 0.0)
    fs_arr = np.where(valid, grid.cell_area * slope, 0.0)
    fw_path = write_tif(OUTREAL / f"{case}_w_fw.tif", fw_arr, "float64", transform, crs)
    fs_path = write_tif(OUTREAL / f"{case}_w_fs.tif", fs_arr, "float64", transform, crs)
    denom = np.maximum(wf.reshape(nrows, ncols) * slope, E)
    link = graph.link_distance.reshape(nrows, ncols)
    cost = np.where(valid, link / denom, 0.0)
    cost[~np.isfinite(cost)] = 0.0
    cost_path = write_tif(OUTREAL / f"{case}_w_cost.tif", cost, "float64", transform, crs)
    # run PyGeoProcessing component calls
    rows = []
    timings = {}
    for label, wpath, outname in [("A", area_w, f"{case}_acc_area.tif"),
                                   ("F_W", fw_path, f"{case}_acc_fw.tif"),
                                   ("F_S", fs_path, f"{case}_acc_fs.tif")]:
        t0 = time.perf_counter()
        flow_accumulation_d8((str(fd_path), 1), str(OUTREAL / outname), weight_raster_path_band=(str(wpath), 1))
        sec = time.perf_counter() - t0
        timings[label] = sec
        with rasterio.open(OUTREAL / outname) as s:
            arr = s.read(1, masked=True).filled(np.nan).astype(np.float64)
        rows.append({"case": case, "component": label, "n_common": None, "rmse": None, "mae": None, "bias": None,
                     "max_abs": None, "seconds": round(sec, 3), "note": "external PyGeoprocessing component"})
        if label == "A":
            pgp_a = arr
        elif label == "F_W":
            pgp_fw = arr
        else:
            pgp_fs = arr
    t0 = time.perf_counter()
    distance_to_channel_d8((str(fd_path), 1), (str(ch_path), 1), str(OUTREAL / f"{case}_dist.tif"),
                             weight_raster_path_band=(str(cost_path), 1))
    timings["D_dn"] = time.perf_counter() - t0
    with rasterio.open(OUTREAL / f"{case}_dist.tif") as s:
        pgp_dd = s.read(1, masked=True).filled(np.nan).astype(np.float64)
    # compare components (use m1 arrays)
    m1 = {"A": ref.area, "F_W": ref.q_weight, "F_S": ref.q_slope, "D_dn": ref.d_down, "IC": ref.ic}
    pgp = {"A": pgp_a.ravel().astype(np.float64), "F_W": pgp_fw.ravel().astype(np.float64),
           "F_S": pgp_fs.ravel().astype(np.float64), "D_dn": pgp_dd.ravel().astype(np.float64)}
    # approximate IC from PGP components using our synthesis formula
    ddn = np.where(np.isfinite(pgp["D_dn"]), pgp["D_dn"], np.inf)
    pgp_ic_arr = np.full(vf.size, np.nan)
    a = pgp["A"]; qw = pgp["F_W"]; qs = pgp["F_S"]
    ok = vf & np.isfinite(a) & (a > 0) & np.isfinite(qw) & np.isfinite(qs)
    wbar = np.zeros_like(a); sbar = np.zeros_like(a)
    np.divide(qw, a, out=wbar, where=ok); np.divide(qs, a, out=sbar, where=ok)
    dup = wbar * sbar * np.sqrt(np.where(ok, a, 0.0))
    reach = ok & np.isfinite(ddn) & (~target)
    pos = reach & (dup > 0) & (ddn > 0)
    pgp_ic_arr[pos] = np.log10(dup[pos] / np.maximum(ddn[pos], E))
    pgp_ic = pgp_ic_arr
    for comp in ["A", "F_W", "F_S", "D_dn", "IC"]:
        cand = pgp_ic if comp == "IC" else pgp[comp]
        mm = metrics(comp, m1[comp], cand, vf)
        mm.update({"case": case, "seconds": timings.get(comp), "note": "IC synthesized from PGP components" if comp == "IC" else "external PyGeoprocessing component"})
        rows.append(mm)
    # reachability
    pgp_reach = vf & np.isfinite(pgp["D_dn"])
    m1_reach = vf & np.isfinite(m1["D_dn"])
    reach_info = {"case": case, "m1_reachable": int(m1_reach.sum()), "pgp_reachable": int(pgp_reach.sum()),
                  "lost_reachable": int((m1_reach & ~pgp_reach).sum()), "gained_reachable": int((pgp_reach & ~m1_reach).sum()),
                  "interior_sinks": int(n_interior), "n_valid": int(vf.sum()), "n_target": int(target.sum()),
                  "target_identical": True}
    print("  done", case, "interior_sinks", n_interior, "A max", [r for r in rows if r.get("component") == "A"][0].get("max_abs"), flush=True)
    return rows, reach_info, timings


def main():
    all_rows = []
    reach = []
    timings = {}
    for case in ["dali_small_30m_w1", "dali_small_30m_base", "hailiutu_30m_w1"]:
        try:
            r, ri, tim = run_case(case)
            all_rows += r; reach.append(ri); timings[case] = tim
        except Exception as e:
            import traceback; traceback.print_exc()
            reach.append({"case": case, "error": str(e)})
    keys = []
    for r in all_rows:
        for k in r:
            if k not in keys: keys.append(k)
    with (OUT / "E2_real_metrics.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(all_rows)
    (OUT / "E2_real_reachability.json").write_text(json.dumps({"reachability": reach, "timings": timings}, indent=2), encoding="utf-8")
    print("saved E2 real", len(all_rows), "rows")


if __name__ == "__main__":
    main()
