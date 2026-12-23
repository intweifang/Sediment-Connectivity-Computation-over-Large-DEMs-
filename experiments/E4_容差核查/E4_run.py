# -*- coding: utf-8 -*-
"""E4: tolerance audit for the 36 M4-M1 configurations (and M3) plus M0.

Counts of cells exceeding the original and revised absolute tolerances are
computed from the actual arrays.  M4-opt is used for M4 because it is bitwise
identical to M4 on all tested configurations.
"""
import csv
import json
import os
import pathlib
import sys
import time

import numpy as np

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
REPO = pathlib.Path(__file__).resolve().parents[2]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))
if str(REPO / "experiments" / "RT1") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments" / "RT1"))
from gullyconn.ic_core import (  # noqa: E402
    block_state_transfer, flow_accumulation_area, horn_slope_tangent, make_graph,
    naive_independent_blocks, prepare_weight, priority_flood_epsilon, read_dem,
    run_state,
)
from m4_fast import block_state_transfer_numba  # noqa: E402

OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E4_容差核查"
OUT.mkdir(parents=True, exist_ok=True)
EPS = 1e-6
TOL_ORIG = {"A": 1e-6, "F_W": 1e-9, "F_S": 1e-9, "D_dn": 1e-12, "IC": 1e-9}
TOL_REV = {"A": 1e-5, "F_W": 1e-5, "F_S": 1e-5, "D_dn": 1e-12, "IC": 1e-9}
COLS = ["A", "F_W", "F_S", "D_dn", "IC"]
BASINS = [("小流域", "Small"), ("中流域", "Middle"), ("大流域", "Large")]
RESOLUTIONS = ["12.5m", "30m", "90m", "500m"]
WIDTHS = [256, 512, 1024]
CSV_PATH = OUT / "E4_component_counts.csv"


def audit_components(ref, cand, vf):
    rows = []
    for comp in COLS:
        r = getattr(ref, {"A": "area", "F_W": "q_weight", "F_S": "q_slope", "D_dn": "d_down", "IC": "ic"}[comp])
        c = getattr(cand, {"A": "area", "F_W": "q_weight", "F_S": "q_slope", "D_dn": "d_down", "IC": "ic"}[comp])
        fin = vf & np.isfinite(r) & np.isfinite(c)
        d = np.abs(c[fin] - r[fin])
        rel = np.full(d.shape, np.nan)
        nz = np.abs(r[fin]) > 0
        rel[nz] = d[nz] / np.abs(r[fin][nz])
        rows.append({
            "component": comp, "n_common": int(fin.sum()),
            "max_abs": float(d.max()) if d.size else 0.0,
            "max_rel": float(np.nanmax(rel)) if np.isfinite(rel).any() else None,
            "n_zero_reference": int(np.sum(np.abs(r[fin]) == 0)),
            "n_exceed_original": int((d > TOL_ORIG[comp]).sum()),
            "n_exceed_revised": int((d > TOL_REV[comp]).sum()),
            "tol_original": TOL_ORIG[comp], "tol_revised": TOL_REV[comp],
        })
    rr = ref.reachable & vf; cr = cand.reachable & vf
    reach = {"lost_reachable": int((rr & ~cr).sum()), "gained_reachable": int((cr & ~rr).sum())}
    return rows, reach


def count_main():
    done = set()
    read_header = True
    if CSV_PATH.exists():
        with CSV_PATH.open(encoding="utf-8-sig") as fh:
            rd = csv.reader(fh); next(rd, None)
            for row in rd:
                if row: done.add((row[0], row[1], int(row[2]), row[3], row[4]))
        read_header = False
    fh = CSV_PATH.open("a", newline="", encoding="utf-8-sig")
    fields = ["basin", "resolution", "width", "method", "component", "n_common", "max_abs", "max_rel",
              "n_zero_reference", "n_exceed_original", "n_exceed_revised", "tol_original", "tol_revised",
              "lost_reachable", "gained_reachable", "elapsed_s"]
    w = csv.DictWriter(fh, fieldnames=fields)
    if read_header:
        w.writeheader()
    for dom, basin in BASINS:
        for res in RESOLUTIONS:
            dem = ROOT / "大中小流域实验数据" / dom / f"dem_{res}.tif"
            if not dem.exists():
                print("missing", dem, flush=True); continue
            keys_existing = done
            need = False
            for width in WIDTHS:
                for method in ["M3", "M4"]:
                    for comp in COLS:
                        if (basin, res, width, method, comp) not in keys_existing:
                            need = True
            if not need:
                print("skip", basin, res, flush=True); continue
            print("====", basin, res, flush=True)
            t0 = time.perf_counter()
            grid = read_dem(dem)
            valid = grid.valid
            arr = grid.array.copy(); arr[~valid] = np.nan
            cond = priority_flood_epsilon(arr, valid); cond[~valid] = np.nan
            slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
            graph = make_graph(cond, valid, grid.xres, grid.yres)
            vf = graph.valid_flat
            acc = flow_accumulation_area(graph, grid.cell_area)
            target = vf & (acc >= 5.0e6)
            tl = np.where(target, 1, 0).astype(np.int32)
            wf = prepare_weight(None, valid, EPS, 1.0).ravel(); sf = slope.ravel()
            ref, _ = run_state(graph, wf, sf, grid.cell_area, target, tl, threads=1, epsilon=EPS, parallel=False, mask_target=True)
            print("  build+M1", round(time.perf_counter() - t0, 1), "n_valid", int(vf.sum()), flush=True)
            for width in WIDTHS:
                for method in ["M3", "M4"]:
                    t1 = time.perf_counter()
                    if method == "M3":
                        cand = naive_independent_blocks(graph, wf, sf, grid.cell_area, target, tl, width, EPS, True)
                    else:
                        cand, _ = block_state_transfer_numba(graph, wf, sf, grid.cell_area, target, tl, width, EPS, True)
                    rows, reach = audit_components(ref, cand, vf)
                    for row in rows:
                        w.writerow({"basin": basin, "resolution": res, "width": width, "method": method,
                                    **row, **reach, "elapsed_s": round(time.perf_counter() - t1, 2)})
                    fh.flush()
                    print(f"  w{width} {method} {round(time.perf_counter()-t1,1)}s", flush=True)
                    del cand
            del grid, graph, cond, slope, target, tl, wf, sf, ref, valid, arr, acc
    fh.close()


def count_m0():
    """Recompute weighted M0 vs M1 (S4 small/middle) counts."""
    from gullyconn.ic_core import path_trace_resistance_selected, synthesize_ic
    rows = []
    for dom, name in [("小流域", "Small"), ("中流域", "Middle")]:
        grid = read_dem(ROOT / f"result_{dom}" / "preprocessed" / "30m" / "dem.tif")
        valid = grid.valid
        arr = grid.array.copy(); arr[~valid] = np.nan
        cond = priority_flood_epsilon(arr, valid); cond[~valid] = np.nan
        slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
        graph = make_graph(cond, valid, grid.xres, grid.yres)
        vf = graph.valid_flat
        sc = ROOT / f"result_{dom}" / "resolutions" / "30m" / "scenarios" / "fixed_5km2_base"
        import rasterio
        with rasterio.open(sc / "weight_used.tif") as s:
            w = s.read(1, masked=True).filled(1.0).astype(np.float64)
        with rasterio.open(sc / "target_used.tif") as s:
            t = s.read(1, masked=True).filled(0)
        target = ((t == 1) | (t == True)).ravel() & vf  # noqa: E712
        wf = w.ravel(); sf = slope.ravel(); tl = np.where(target, 1, 0).astype(np.int32)
        ref, _ = run_state(graph, wf, sf, grid.cell_area, target, tl, threads=1, epsilon=EPS, parallel=False, mask_target=True)
        idx = np.flatnonzero(vf).astype(np.int64)
        d0, _ = path_trace_resistance_selected(graph.receiver, vf, target, tl, graph.link_distance, wf, sf, EPS, idx)
        d_full = np.full(vf.size, np.inf); d_full[idx] = d0
        _, ic0 = synthesize_ic(ref.area, ref.q_weight, ref.q_slope, d_full, vf, target, EPS, mask_target=True)
        class S: pass
        cand = S(); cand.area = ref.area; cand.q_weight = ref.q_weight; cand.q_slope = ref.q_slope; cand.d_down = d_full; cand.ic = ic0
        cand.reachable = np.isfinite(d_full) & vf
        rws, reach = audit_components(ref, cand, vf)
        for row in rws:
            rows.append({"basin": name, "resolution": "30m", "width": "-", "method": "M0_vs_M1",
                         **row, **reach})
        del grid, graph, ref, cand
    with (OUT / "E4_m0_counts.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    count_main()
    count_m0()
    print("E4 done")
