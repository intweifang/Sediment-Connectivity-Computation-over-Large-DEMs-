# -*- coding: utf-8 -*-
"""E1: two-domain 30 m IC experiments (Hailiutu vs Dali middle) for revision.

Outputs: E1_terrain_table.csv, E1_main_numeric.csv, E1_timing_runs.csv,
E1_90m.csv, E1_summary.json, E1_results.md
"""
import csv
import json
import pathlib
import sys
import time

import numpy as np
import rasterio
from rasterio.transform import Affine

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import e1_lib as L  # noqa: E402

from gullyconn.ic_core import (  # noqa: E402
    PeakMemorySampler, cross_block_edges, forward_accumulate_serial,
    naive_independent_blocks, path_trace_resistance_selected, reverse_resistance_serial,
    run_state, set_num_threads, synthesize_ic, block_state_transfer,
)
from m4_fast import block_state_transfer_numba  # noqa: E402

OUT = HERE
REPEATS = 5


def metrics(ref, cand, vf):
    out = {}
    for name, r_, c_ in [("A", ref.area, cand.area), ("F_W", ref.q_weight, cand.q_weight),
                          ("F_S", ref.q_slope, cand.q_slope), ("D_dn", ref.d_down, cand.d_down),
                          ("IC", ref.ic, cand.ic)]:
        if r_ is None or c_ is None:
            out[f"{name}_rmse"] = None; out[f"{name}_max_abs"] = None; continue
        fin = vf & np.isfinite(r_) & np.isfinite(c_)
        d = c_[fin] - r_[fin]
        out[f"{name}_rmse"] = float(np.sqrt(np.mean(d ** 2))) if d.size else 0.0
        out[f"{name}_max_abs"] = float(np.max(np.abs(d))) if d.size else 0.0
    rr = ref.reachable & vf; cr = cand.reachable & vf
    out["lost_reachable"] = int((rr & ~cr).sum()); out["gained_reachable"] = int((cr & ~rr).sum())
    return out


class State:
    pass


def make_state(area, qw, qs, d_down, ic, vf, target):
    s = State()
    s.area = area; s.q_weight = qw; s.q_slope = qs
    s.d_down = d_down; s.ic = ic
    s.reachable = np.isfinite(d_down) & vf
    return s


def terrain_table_row(domain, grid, valid, inp):
    vf = inp["vf"]
    z = inp["dem"][valid]
    slope_clip = inp["slope"][valid]
    slope_raw = inp["slope_raw"][valid]
    diff = inp["cond"] - inp["dem"]
    w = np.isfinite(diff) & valid
    dd = diff[w]
    changed = dd > 0
    target = inp["target"]
    n_vf = int(valid.sum())
    area_km2 = n_vf * grid.cell_area / 1e6
    # path length to first target, unit weight/slope -> horizontal D8 path length
    tl = np.where(target, 1, 0).astype(np.int32)
    d_len, _ = reverse_resistance_serial(inp["graph"].receiver, inp["graph"].order, vf, target, tl,
                                          inp["graph"].link_distance, np.ones(vf.size), np.ones(vf.size), L.EPS)
    reach_len = vf & np.isfinite(d_len) & (~target)
    cross = cross_block_edges(inp["graph"], 512)
    flow_edges = int(((inp["graph"].receiver >= 0) & vf).sum())
    row = {
        "domain": domain,
        "n_valid_cells": n_vf,
        "area_km2": round(area_km2, 1),
        "elev_min_m": round(float(z.min()), 1),
        "elev_max_m": round(float(z.max()), 1),
        "elev_mean_m": round(float(z.mean()), 1),
        "relief_max_minus_min_m": round(float(z.max() - z.min()), 1),
        "slope_mean_clipped": round(float(slope_clip.mean()), 4),
        "slope_std_clipped": round(float(slope_clip.std()), 4),
        "slope_low_lt_0.005_pct": round(100.0 * float((slope_raw < 0.005).mean()), 3),
        "slope_mean_raw": round(float(slope_raw.mean()), 4),
        "cond_changed_cells": int(changed.sum()),
        "cond_changed_pct": round(100.0 * changed.mean(), 2),
        "cond_change_gt_1e-3_pct": round(100.0 * float((dd > 1e-3).mean()), 3),
        "cond_change_max_m": round(float(dd.max()), 4),
        "cond_change_median_positive_m": round(float(np.median(dd[changed])), 8) if changed.any() else 0.0,
        "n_target_cells": int(target.sum()),
        "target_area_km2": round(int(target.sum()) * grid.cell_area / 1e6, 2),
        "drainage_density_targetcell_km_per_km2": round((int(target.sum()) * 30.0 / 1000.0) / area_km2, 3),
        "mean_path_to_target_m": round(float(d_len[reach_len].mean()), 1) if reach_len.any() else None,
        "cross_block_edges_512": int(cross.sum()),
        "cross_edge_share_512": round(float(cross.sum() / flow_edges), 4) if flow_edges else None,
        "n_flow_edges": flow_edges,
    }
    return row


def compute_all(domain, loader):
    grid, valid, name = loader()
    print("====", name, "shape", grid.array.shape, "valid", int(valid.sum()), flush=True)
    inp = L.build_inputs(grid, valid)
    graph = inp["graph"]; vf = inp["vf"]; target = inp["target"]; cell_area = inp["cell_area"]
    wf = inp["wf"]; sf = inp["slope"].ravel(); tl = np.where(target, 1, 0).astype(np.int32)
    print("  build_s", round(inp["build_s"], 1), "target", int(target.sum()), flush=True)

    # M1 reference
    t0 = time.perf_counter()
    st1, tim1 = run_state(graph, wf, sf, cell_area, target, tl, threads=1, epsilon=L.EPS, parallel=False, mask_target=True)
    t_m1 = time.perf_counter() - t0
    ref = make_state(st1.area, st1.q_weight, st1.q_slope, st1.d_down, st1.ic, vf, target)
    print("  M1", round(t_m1, 2), flush=True)

    rows = []
    # M0 full path tracing (forward states shared with M1)
    t0 = time.perf_counter()
    idx_all = np.flatnonzero(vf).astype(np.int64)
    d0, _ = path_trace_resistance_selected(graph.receiver, vf, target, tl, graph.link_distance, wf, sf, L.EPS, idx_all)
    t_m0 = time.perf_counter() - t0
    d0_full = np.full(vf.size, np.inf, dtype=np.float64); d0_full[idx_all] = d0
    _, ic0 = synthesize_ic(st1.area, st1.q_weight, st1.q_slope, d0_full, vf, target, L.EPS, mask_target=True)
    m0 = make_state(st1.area, st1.q_weight, st1.q_slope, d0_full, ic0, vf, target)
    mm0 = metrics(ref, m0, vf)
    rows.append({"domain": name, "method": "M0", "width": "-",
                 "A_rmse": None, "A_max_abs": None, "F_W_rmse": None, "F_W_max_abs": None,
                 "F_S_rmse": None, "F_S_max_abs": None,
                 "D_dn_rmse": mm0["D_dn_rmse"], "D_dn_max_abs": mm0["D_dn_max_abs"],
                 "IC_rmse": mm0["IC_rmse"], "IC_max_abs": mm0["IC_max_abs"],
                 "lost_reachable": mm0["lost_reachable"], "gained_reachable": mm0["gained_reachable"],
                 "elapsed_s": round(t_m0, 3), "note": "forward states shared with M1"})
    print("  M0", round(t_m0, 2), mm0["D_dn_max_abs"], mm0["IC_max_abs"], flush=True)
    del d0, d0_full, ic0, m0

    # M2 parallel, 8 threads
    t0 = time.perf_counter()
    st2, tim2 = run_state(graph, wf, sf, cell_area, target, tl, threads=8, epsilon=L.EPS, parallel=True, mask_target=True)
    t_m2 = time.perf_counter() - t0
    m2 = make_state(st2.area, st2.q_weight, st2.q_slope, st2.d_down, st2.ic, vf, target)
    mm2 = metrics(ref, m2, vf)
    rows.append({"domain": name, "method": "M2_8threads", "width": "-",
                 **{f"{k}_rmse": mm2[f"{k}_rmse"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                 **{f"{k}_max_abs": mm2[f"{k}_max_abs"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                 "lost_reachable": mm2["lost_reachable"], "gained_reachable": mm2["gained_reachable"],
                 "elapsed_s": round(t_m2, 3), "note": "M2 parallel 8 threads; forward states may share M1 order"})
    print("  M2", round(t_m2, 2), mm2["IC_max_abs"], flush=True)
    del st2, m2, tim2

    # M3 / M4 / M4-opt at widths
    for width in (256, 512, 1024):
        m3 = naive_independent_blocks(graph, wf, sf, cell_area, target, tl, width, L.EPS, True)
        mm3 = metrics(ref, m3, vf)
        rows.append({"domain": name, "method": "M3", "width": width,
                     **{f"{k}_rmse": mm3[f"{k}_rmse"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                     **{f"{k}_max_abs": mm3[f"{k}_max_abs"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                     "lost_reachable": mm3["lost_reachable"], "gained_reachable": mm3["gained_reachable"],
                     "elapsed_s": "", "note": ""})
        m4, _ = block_state_transfer(graph, wf, sf, cell_area, target, tl, width, L.EPS, True)
        mm4 = metrics(ref, m4, vf)
        rows.append({"domain": name, "method": "M4", "width": width,
                     **{f"{k}_rmse": mm4[f"{k}_rmse"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                     **{f"{k}_max_abs": mm4[f"{k}_max_abs"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                     "lost_reachable": mm4["lost_reachable"], "gained_reachable": mm4["gained_reachable"],
                     "elapsed_s": "", "note": ""})
        m4o, _ = block_state_transfer_numba(graph, wf, sf, cell_area, target, tl, width, L.EPS, True)
        mm4o = metrics(ref, m4o, vf)
        rows.append({"domain": name, "method": "M4opt", "width": width,
                     **{f"{k}_rmse": mm4o[f"{k}_rmse"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                     **{f"{k}_max_abs": mm4o[f"{k}_max_abs"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                     "lost_reachable": mm4o["lost_reachable"], "gained_reachable": mm4o["gained_reachable"],
                     "elapsed_s": "", "note": ""})
        print(f"  w{width} M3 lost {mm3['lost_reachable']} ICmax {mm3['IC_max_abs']:.3g} | M4 lost {mm4['lost_reachable']} ICmax {mm4['IC_max_abs']:.3g} | M4opt lost {mm4o['lost_reachable']} ICmax {mm4o['IC_max_abs']:.3g}", flush=True)
        del m3, m4, m4o

    # Timing runs at width 512: M0/M1/M2/M3/M4/M4opt, 5 repeats
    timing = []
    # warmup
    _ = path_trace_resistance_selected(graph.receiver, vf, target, tl, graph.link_distance, wf, sf, L.EPS, np.flatnonzero(vf).astype(np.int64)[:min(100000, int(vf.sum()))])
    _ = run_state(graph, wf, sf, cell_area, target, tl, threads=8, epsilon=L.EPS, parallel=True, mask_target=True)
    _ = naive_independent_blocks(graph, wf, sf, cell_area, target, tl, 512, L.EPS, True)
    _ = block_state_transfer_numba(graph, wf, sf, cell_area, target, tl, 512, L.EPS, True)
    for rep in range(1, REPEATS + 1):
        for method in ["M0", "M1", "M2", "M3", "M4", "M4opt"]:
            with PeakMemorySampler() as samp:
                t0 = time.perf_counter()
                if method == "M0":
                    _ = path_trace_resistance_selected(graph.receiver, vf, target, tl, graph.link_distance, wf, sf, L.EPS, idx_all)
                elif method == "M1":
                    _ = run_state(graph, wf, sf, cell_area, target, tl, threads=1, epsilon=L.EPS, parallel=False, mask_target=True)
                elif method == "M2":
                    _ = run_state(graph, wf, sf, cell_area, target, tl, threads=8, epsilon=L.EPS, parallel=True, mask_target=True)
                elif method == "M3":
                    _ = naive_independent_blocks(graph, wf, sf, cell_area, target, tl, 512, L.EPS, True)
                elif method == "M4":
                    _ = block_state_transfer(graph, wf, sf, cell_area, target, tl, 512, L.EPS, True)
                else:
                    _ = block_state_transfer_numba(graph, wf, sf, cell_area, target, tl, 512, L.EPS, True)
                sec = time.perf_counter() - t0
            timing.append({"domain": name, "method": method, "width": 512, "repeat": rep, "seconds": round(sec, 4), "peak_rss_mib": round(samp.peak_mb, 1)})
    print("  timing done", flush=True)

    terrain = terrain_table_row(name, grid, valid, inp)
    # free large structures
    del inp, graph, valid, grid
    return rows, timing, terrain, terrain["area_km2"]


def run_90m():
    """Hailiutu 30 m -> 90 m average aggregation (same-source grid check)."""
    from gullyconn.ic_core import (
        build_topological_layers, flow_accumulation_area, horn_slope_tangent,
        make_graph, priority_flood_epsilon,
    )
    grid = L.read_dem(OUT / "hailiutu_fabdem_30m.tif")
    arr = grid.array
    H, W = arr.shape
    h3, w3 = H // 3, W // 3
    a = arr[:h3 * 3, :w3 * 3].reshape(h3, 3, w3, 3).mean(axis=(1, 3))
    tr0 = grid.profile["transform"]
    tr90 = Affine(90.0, 0.0, tr0.c, 0.0, -90.0, tr0.f)
    # 90m basin mask on the aggregated grid
    import geopandas as gpd
    from rasterio import features
    bnd = gpd.read_file(OUT / "hailiutu_boundary_albers.shp")
    mask = features.rasterize([(bnd.geometry.union_all(), 1)], out_shape=a.shape, transform=tr90, fill=0, dtype="uint8").astype(bool)
    valid = mask & np.isfinite(a)
    dem = a.astype(np.float64); dem[~valid] = np.nan
    cond = priority_flood_epsilon(dem, valid); cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, 90.0, 90.0, 0.005, 10.0)
    graph = make_graph(cond, valid, 90.0, 90.0)
    vf = graph.valid_flat
    acc = flow_accumulation_area(graph, 8100.0)
    target = vf & (acc >= 5.0e6)
    wf = np.ones(vf.size); sf = slope.ravel(); tl = np.where(target, 1, 0).astype(np.int32)
    class S: pass
    st1, _ = run_state(graph, wf, sf, 8100.0, target, tl, threads=1, epsilon=L.EPS, parallel=False, mask_target=True)
    ref = S(); ref.area = st1.area; ref.q_weight = st1.q_weight; ref.q_slope = st1.q_slope; ref.d_down = st1.d_down; ref.ic = st1.ic
    ref.reachable = np.isfinite(st1.d_down) & vf
    rows = []
    for width in (512,):
        for method in ["M3", "M4", "M4opt"]:
            if method == "M3":
                cand = naive_independent_blocks(graph, wf, sf, 8100.0, target, tl, width, L.EPS, True)
            elif method == "M4":
                cand, _ = block_state_transfer(graph, wf, sf, 8100.0, target, tl, width, L.EPS, True)
            else:
                cand, _ = block_state_transfer_numba(graph, wf, sf, 8100.0, target, tl, width, L.EPS, True)
            mm = metrics(ref, cand, vf)
            rows.append({"grid": "90m", "method": method, "width": width,
                         **{f"{k}_rmse": mm[f"{k}_rmse"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                         **{f"{k}_max_abs": mm[f"{k}_max_abs"] for k in ["A", "F_W", "F_S", "D_dn", "IC"]},
                         "lost_reachable": mm["lost_reachable"], "gained_reachable": mm["gained_reachable"]})
    terrain = {"grid": "90m", "n_valid_cells": int(vf.sum()), "area_km2": round(float(vf.sum()) * 8100 / 1e6, 1),
               "elev_min_m": round(float(cond.ravel()[vf].min()), 1), "elev_max_m": round(float(cond.ravel()[vf].max()), 1),
               "slope_mean_clipped": round(float(slope.ravel()[vf].mean()), 4), "n_target_cells": int(target.sum())}
    return rows, terrain


def main():
    all_rows = []; all_timing = []; terrains = []
    for name, loader in [("Hailiutu", L.load_hailiutu_30m), ("DaliMiddle", L.load_dali_middle_30m)]:
        rows, timing, terrain, area = compute_all(name, loader)
        all_rows += rows; all_timing += timing; terrains.append(terrain)
    # 90 m
    rows90, terrain90 = run_90m()
    # CSVs
    def write_csv(path, rows):
        if not rows:
            return
        keys = []
        for r in rows:
            for k in r:
                if k not in keys: keys.append(k)
        with path.open("w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    write_csv(OUT / "E1_terrain_table.csv", terrains)
    write_csv(OUT / "E1_main_numeric.csv", all_rows)
    write_csv(OUT / "E1_timing_runs.csv", all_timing)
    write_csv(OUT / "E1_90m.csv", rows90)
    (OUT / "E1_90m_terrain.json").write_text(json.dumps(terrain90, indent=2), encoding="utf-8")
    # summary markdown
    lines = ["# E1 第二研究区（海流兔河）与大理河中域 30 m 对照", "",
             "- 海流兔河：HydroBASINS v1c level 8，HYBAS_ID 4080517140，Albers 面积 2,555.7 km²；FABDEM 30 m 全覆盖（0 NoData）；2022 landuse 在该区全为 0（NoData），真实权重情景无法按原 2022 地类做，已记录缺口。",
             "- 大理河中域：result_中流域/preprocessed/30m/dem.tif，valid 3,201,704 格，面积 2,881.5 km²；单位权重、5 km² 面积阈值。",
             "- 两种子区都使用同一口径：Priority-Flood、D8、Horn 坡度 [0.005,10]、ε=1e-6、W=1、area target 5 km²。",
             "", "## 地形表", "", "| 指标 | 海流兔河 | 大理河中域 |", "|---|---:|---:|"]
    if len(terrains) == 2:
        keys = list(terrains[0].keys())
        for k in keys[1:]:
            lines.append(f"| {k} | {terrains[0].get(k)} | {terrains[1].get(k)} |")
    lines += ["", "## 数值对照（相对 M1）", "", "| 域 | 方法 | 块宽 | A max | F_W max | F_S max | D_dn max | IC max | lost | gained |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in all_rows:
        def fmt(x):
            return "" if x is None else (f"{x:.3g}" if isinstance(x, (int, float)) else x)
        lines.append(f"| {r['domain']} | {r['method']} | {r['width']} | {fmt(r['A_max_abs'])} | {fmt(r['F_W_max_abs'])} | {fmt(r['F_S_max_abs'])} | {fmt(r['D_dn_max_abs'])} | {fmt(r['IC_max_abs'])} | {r['lost_reachable']} | {r['gained_reachable']} |")
    (OUT / "E1_results.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("saved E1 results")


if __name__ == "__main__":
    main()
