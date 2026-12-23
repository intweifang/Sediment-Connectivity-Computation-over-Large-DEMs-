# -*- coding: utf-8 -*-
"""D2: compare M1, original M4 and the Numba/array-enhanced M4 (M4-opt).

Small 12.5 m domain on the RT1 mosaic. Target: fixed 5 km2 stream threshold, unit weights (the same
settings as the fair timing experiment). Five repeats per method and config.
"""
import csv
import pathlib
import statistics as st
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('dem',type=pathlib.Path)
parser.add_argument('--out',type=pathlib.Path,default=pathlib.Path('results/paired'))
args=parser.parse_args()
REPO=HERE.parents[1]
sys.path.insert(0,str(REPO/'src'))
from gullyconn.ic_core import (  # noqa: E402
    block_state_transfer, flow_accumulation_area, forward_accumulate_serial,
    horn_slope_tangent, make_graph, naive_independent_blocks, prepare_weight,
    priority_flood_epsilon, read_dem, reverse_resistance_serial, synthesize_ic,
)
from m4_fast import block_state_transfer_numba  # noqa: E402

EPS = 1e-6
TH = 5.0
OUT = args.out
OUT.mkdir(parents=True,exist_ok=True)
CONFIGS = [("小流域","12.5m")]
REPEATS = 5
rows = []


def component_metrics(ref, cand, mask):
    out = {}
    for name, r_, c_ in [("A", ref.area, cand.area), ("F_W", ref.q_weight, cand.q_weight),
                          ("F_S", ref.q_slope, cand.q_slope), ("D_dn", ref.d_down, cand.d_down),
                          ("IC", ref.ic, cand.ic)]:
        fin = mask & np.isfinite(r_) & np.isfinite(c_)
        d = (c_[fin] - r_[fin])
        out[f"{name}_rmse"] = float(np.sqrt(np.mean(d ** 2))) if d.size else 0.0
        out[f"{name}_max_abs"] = float(np.max(np.abs(d))) if d.size else 0.0
    rr = ref.reachable & mask; cr = cand.reachable & mask
    out["lost_reachable"] = int((rr & ~cr).sum())
    out["gained_reachable"] = int((cr & ~rr).sum())
    return out


for dom, res in CONFIGS:
    dem_p = args.dem
    print("====", dom, res, flush=True)
    t0 = time.perf_counter()
    grid = read_dem(dem_p)
    valid = grid.valid
    dem = grid.array.copy(); dem[~valid] = np.nan
    cond = priority_flood_epsilon(dem, valid); cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
    graph = make_graph(cond, valid, grid.xres, grid.yres)
    vf = graph.valid_flat
    acc = flow_accumulation_area(graph, grid.cell_area)
    target = vf & (acc >= TH * 1e6)
    tl = np.where(target, 1, 0).astype(np.int32)
    wf = prepare_weight(None, valid, EPS, 1.0).ravel()
    sf = slope.ravel()
    print(f"  build {time.perf_counter()-t0:.1f}s n_valid={int(vf.sum())} n_target={int(target.sum())}", flush=True)

    # Warm up all three implementations (JIT compile included).
    _ = forward_accumulate_serial(graph.receiver, graph.order, vf, wf, sf, grid.cell_area)
    _ = reverse_resistance_serial(graph.receiver, graph.order, vf, target, tl, graph.link_distance, wf, sf, EPS)
    _ = block_state_transfer(graph, wf, sf, grid.cell_area, target, tl, 512, EPS, True)
    _ = block_state_transfer_numba(graph, wf, sf, grid.cell_area, target, tl, 512, EPS, True)

    # numerical reference
    a1, w1, s1 = forward_accumulate_serial(graph.receiver, graph.order, vf, wf, sf, grid.cell_area)
    dd1, _ = reverse_resistance_serial(graph.receiver, graph.order, vf, target, tl, graph.link_distance, wf, sf, EPS)
    du1, ic1 = synthesize_ic(a1, w1, s1, dd1, vf, target, EPS, mask_target=True)

    class _S:
        pass
    ref = _S(); ref.area = a1; ref.q_weight = w1; ref.q_slope = s1; ref.d_down = dd1; ref.ic = ic1
    ref.reachable = np.isfinite(dd1) & vf
    del a1, w1, s1, dd1, ic1

    for rep in range(1, REPEATS + 1):
        t0 = time.perf_counter()
        fw = forward_accumulate_serial(graph.receiver, graph.order, vf, wf, sf, grid.cell_area)
        rv = reverse_resistance_serial(graph.receiver, graph.order, vf, target, tl, graph.link_distance, wf, sf, EPS)
        d_up, ic = synthesize_ic(fw[0], fw[1], fw[2], rv[0], vf, target, EPS, mask_target=True)
        t_m1 = time.perf_counter() - t0
        del fw, rv, d_up, ic

        t0 = time.perf_counter()
        m4, rep4 = block_state_transfer(graph, wf, sf, grid.cell_area, target, tl, 512, EPS, True)
        t_m4 = time.perf_counter() - t0
        m4_metrics = component_metrics(ref, m4, vf)

        t0 = time.perf_counter()
        m4o, repo = block_state_transfer_numba(graph, wf, sf, grid.cell_area, target, tl, 512, EPS, True)
        t_m4o = time.perf_counter() - t0
        m4o_metrics = component_metrics(ref, m4o, vf)

        assert np.array_equal(m4o.reachable,m4.reachable)
        assert all(np.array_equal(getattr(m4o,k),getattr(m4,k),equal_nan=True) for k in ("area","q_weight","q_slope","d_down","ic"))
        rows.append({"domain": dom, "grid": res, "repeat": rep,
                     "M1_s": t_m1, "M4_s": t_m4, "M4opt_s": t_m4o,
                     "M4_ratio": t_m4 / t_m1, "M4opt_ratio": t_m4o / t_m1,
                     "speedup_M4_over_M4opt": t_m4 / t_m4o,
                     "M4_IC_max": m4_metrics["IC_max_abs"], "M4opt_IC_max": m4o_metrics["IC_max_abs"],
                     "M4opt_lost": m4o_metrics["lost_reachable"],
                     "M4opt_vs_M4_equal": bool(np.array_equal(m4o.ic, m4.ic, equal_nan=True))})
        print(f"  rep {rep}: M1 {t_m1:.3f}s | M4 {t_m4:.3f}s | M4opt {t_m4o:.3f}s | "
              f"speedup {t_m4/t_m4o:.2f}x | ICmax M4 {m4_metrics['IC_max_abs']:.2e} M4opt {m4o_metrics['IC_max_abs']:.2e} | "
              f"equal {rows[-1]['M4opt_vs_M4_equal']}", flush=True)
        del m4, m4o

    del graph, cond, slope, acc, target, tl, wf, sf, valid, grid, dem

fields = list(rows[0].keys())
with (OUT / "paired_small.csv").open("w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)

