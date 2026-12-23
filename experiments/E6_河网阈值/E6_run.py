# -*- coding: utf-8 -*-
"""E6: stream-threshold rationality, Hailiutu independent selection,
large-90m fallback check and 0.5-1.5 T network statistics.
"""
import csv
import json
import os
import pathlib
import sys

import numpy as np

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
REPO = pathlib.Path(__file__).resolve().parents[2]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))
if str(REPO / "experiments" / "E1_第二研究区") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments" / "E1_第二研究区"))
from gullyconn.ic_core import (  # noqa: E402
    flow_accumulation_area, horn_slope_tangent, make_graph, priority_flood_epsilon,
    read_dem, reverse_resistance_serial,
)
from gullyconn.threshold_selection import (  # noqa: E402
    ThresholdConfig, choose_from_evaluated, select_threshold,
)
import e1_lib as L  # noqa: E402

OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E6_河网阈值"
OUT.mkdir(parents=True, exist_ok=True)
EPS = 1e-6
FACTORS = [0.5, 0.75, 1.0, 1.25, 1.5]
TARGETS = [
    ("DaliSmall", "30m", 6.700187503509587, "stored: piecewise_change_point"),
    ("DaliMiddle", "30m", 30.07882518043099, "stored: constant_stream_drop"),
    ("DaliLarge", "30m", 74.05684692262435, "stored: constant_stream_drop"),
    ("DaliLarge", "90m", 9.047357242349298, "stored: piecewise_change_point"),
]


def load_target(dom, res):
    if dom == "Hailiutu":
        grid, valid, _ = L.load_hailiutu_30m()
        return grid, valid
    if dom == "DaliSmall":
        key = "小流域"
    elif dom == "DaliMiddle":
        key = "中流域"
    else:
        key = "大流域"
    grid = read_dem(ROOT / f"result_{key}" / "preprocessed" / res / "dem.tif")
    return grid, grid.valid


def build(grid, valid):
    dem = grid.array.astype(np.float64); dem[~valid] = np.nan
    cond = priority_flood_epsilon(dem, valid); cond[~valid] = np.nan
    graph = make_graph(cond, valid, grid.xres, grid.yres)
    acc = flow_accumulation_area(graph, grid.cell_area)
    return cond, graph, acc


def strahler(stream, rec, order, n):
    pos = np.full(n, -1, dtype=np.int64)
    pos[order] = np.arange(order.size, dtype=np.int64)
    idx = np.flatnonzero(stream)
    if idx.size == 0:
        return np.zeros(n, dtype=np.int16)
    idx = idx[np.argsort(pos[idx])]
    max1 = {}
    cnt = {}
    orders = np.zeros(n, dtype=np.int16)
    for i0 in idx:
        i = int(i0)
        m = max1.get(i, 0); c = cnt.get(i, 0)
        o = 1 if c == 0 else (m + 1 if c >= 2 else m)
        orders[i] = o
        r = int(rec[i])
        if r >= 0 and stream[r]:
            m2 = max1.get(r, 0); c2 = cnt.get(r, 0)
            if o > m2:
                max1[r] = o; cnt[r] = 1
            elif o == m2:
                cnt[r] = c2 + 1
    return orders


def network_stats(grid, valid, cond, graph, acc, T, source, source_method):
    vf = graph.valid_flat
    n = vf.size
    area_km2 = float(vf.sum()) * grid.cell_area / 1e6
    rec = graph.receiver
    link = graph.link_distance
    rows = []
    for f in FACTORS:
        thr = f * T
        stream = vf & np.isfinite(acc) & (acc >= thr * 1e6)
        edge = stream & (rec >= 0) & stream[np.maximum(rec, 0)]
        length_km = float(np.nansum(link[edge]) / 1000.0)
        donors = np.bincount(rec[edge], minlength=n) if edge.any() else np.zeros(n, dtype=np.int64)
        heads = int((stream & (donors == 0)).sum())
        orders = strahler(stream, rec, graph.order, n)
        order1 = stream & (orders == 1)
        order1_edges = edge & (orders == 1)
        order1_len = float(np.nansum(link[order1_edges]) / 1000.0)
        # horizontal path length to first target (unit W/S)
        tl = np.where(stream, 1, 0).astype(np.int32)
        dlen, _ = reverse_resistance_serial(rec, graph.order, vf, stream, tl, link,
                                             np.ones(n), np.ones(n), EPS)
        reach_len = vf & np.isfinite(dlen) & (~stream)
        rows.append({
            "domain": source, "grid": grid.xres, "threshold_km2": thr, "factor": f,
            "selection_source": source_method,
            "n_valid": int(vf.sum()), "study_area_km2": round(area_km2, 1),
            "stream_cells": int(stream.sum()),
            "target_fraction_pct": round(100.0 * float(stream.sum()) / max(int(vf.sum()), 1), 3),
            "stream_length_km": round(length_km, 1),
            "drainage_density_km_per_km2": round(length_km / area_km2, 3) if area_km2 else None,
            "channel_heads": heads,
            "first_order_cells": int(order1.sum()),
            "first_order_length_km": round(order1_len, 1),
            "mean_path_to_target_m": round(float(dlen[reach_len].mean()), 1) if reach_len.any() else None,
            "max_order": int(orders.max()),
        })
    return rows


def main():
    all_rows = []
    sel_rows = []
    # Hailiutu and large-90m threshold selection rerun
    for dom, res in [("Hailiutu", "30m"), ("DaliLarge", "90m")]:
        grid, valid = load_target(dom, res)
        cond, graph, acc = build(grid, valid)
        t0 = __import__("time").perf_counter()
        selection, candidates = select_threshold(res, graph, cond, acc, grid.cell_area, ThresholdConfig())
        sec = __import__("time").perf_counter() - t0
        sel_rows.append({"domain": dom, "grid": res, "threshold_km2": selection.threshold_km2,
                         "selection_method": selection.selection_method, "status": selection.status,
                         "elapsed_s": round(sec, 1), "n_candidates": len(candidates)})
        print("selection", dom, selection, "candidates", len(candidates), round(sec, 1), flush=True)
        # save candidate table
        with (OUT / f"E6_candidates_{dom}_{res}.csv").open("w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=list(candidates[0].to_dict().keys())); w.writeheader()
            for c in candidates:
                w.writerow(c.to_dict())
        if dom == "Hailiutu":
            T = selection.threshold_km2
            source = "Hailiutu selection: %s" % selection.selection_method
        else:
            T = selection.threshold_km2
            source = "rerun: %s" % selection.selection_method
        all_rows += network_stats(grid, valid, cond, graph, acc, T, dom, source)
        del grid, valid, cond, graph, acc
    # Dali stored-threshold domains
    for dom, res, T, source in TARGETS:
        grid, valid = load_target(dom, res)
        cond, graph, acc = build(grid, valid)
        all_rows += network_stats(grid, valid, cond, graph, acc, T, dom, source)
        print("network", dom, res, T, flush=True)
        del grid, valid, cond, graph, acc
    fieldnames = list(all_rows[0].keys())
    with (OUT / "E6_network_stats.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames); w.writeheader(); w.writerows(all_rows)
    with (OUT / "E6_threshold_selection.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sel_rows[0].keys())); w.writeheader(); w.writerows(sel_rows)
    (OUT / "E6_summary.json").write_text(json.dumps({"network_rows": len(all_rows), "selection": sel_rows}, indent=2), encoding="utf-8")
    print("E6 done")


if __name__ == "__main__":
    main()
