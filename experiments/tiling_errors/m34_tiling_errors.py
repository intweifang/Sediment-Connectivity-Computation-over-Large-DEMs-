# -*- coding: utf-8 -*-
"""Rerun independent-tiling (M3) and M4 tile-width errors on the 12.5 m input."""
from __future__ import annotations

import argparse
import csv
import gc
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
DATA_ROOT = Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
EXP = DATA_ROOT / "12景RT1_重跑_20261222"
OUT_ROOT = (
    Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", EXP)).expanduser().resolve()
    / "tiling"
)
CODE = REPO / "experiments" / "application_multires"
sys.path.insert(0, str(CODE))

from ic_core import (  # noqa: E402
    block_state_transfer,
    flow_accumulation_area,
    horn_slope_tangent,
    make_graph,
    naive_independent_blocks,
    prepare_weight,
    priority_flood_epsilon,
    read_dem,
    run_state,
)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--domain", default="大流域")
    ap.add_argument("--dem", default="new", choices=["new", "old"])
    ap.add_argument("--widths", default="256,512,1024")
    args = ap.parse_args()
    widths = [int(x) for x in args.widths.split(",")]
    exp = OUT_ROOT / args.dem / args.domain
    exp.mkdir(parents=True, exist_ok=True)
    dem_path = (
        EXP / "inputs" / args.domain / "dem_12.5m.tif"
        if args.dem == "new"
        else DATA_ROOT / "大中小流域实验数据" / args.domain / "dem_12.5m.tif"
    )
    grid = read_dem(str(dem_path))
    valid = grid.valid.copy()
    dem = grid.array.astype(np.float64)
    dem[~valid] = np.nan
    cond = priority_flood_epsilon(dem, valid)
    cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
    graph = make_graph(cond, valid, grid.xres, grid.yres)
    vf = graph.valid_flat
    acc = flow_accumulation_area(graph, grid.cell_area)
    target = vf & (acc >= 5.0e6)
    tl = np.where(target, 1, 0).astype(np.int32)
    weight = prepare_weight(None, valid, 1e-6, 1.0).ravel()
    sf = slope.ravel()
    ref, _ = run_state(
        graph, weight, sf, grid.cell_area, target, tl,
        threads=1, epsilon=1e-6, parallel=False, mask_target=True,
    )
    print("domain", args.domain, "dem", args.dem, "n_valid", int(vf.sum()), "built", flush=True)
    rows = []
    for width in widths:
        for method in ("M3", "M4"):
            t0 = time.perf_counter()
            if method == "M3":
                cand = naive_independent_blocks(
                    graph, weight, sf, grid.cell_area, target, tl, width, 1e-6, True
                )
            else:
                cand, _ = block_state_transfer(
                    graph, weight, sf, grid.cell_area, target, tl, width, 1e-6, True
                )
            dt = time.perf_counter() - t0
            common = vf & np.isfinite(ref.ic) & np.isfinite(cand.ic)
            rmse = (
                float(np.sqrt(np.mean((cand.ic[common] - ref.ic[common]) ** 2)))
                if common.any()
                else float("nan")
            )
            lost = int(np.count_nonzero(vf & ref.reachable & ~cand.reachable))
            gained = int(np.count_nonzero(vf & cand.reachable & ~ref.reachable))
            rows.append({
                "domain": args.domain, "dem": args.dem, "width": width,
                "method": method, "valid": int(vf.sum()), "ic_rmse": rmse,
                "lost_reachable": lost, "gained_reachable": gained,
                "elapsed_s": dt,
            })
            print(width, method, rmse, lost, gained, round(dt, 2), flush=True)
            del cand
            gc.collect()
    with (exp / "tiling_errors.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    (exp / "tiling_errors.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
