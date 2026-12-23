# -*- coding: utf-8 -*-
"""P1-3: separate grid-spacing effects from elevation-product effects.

Experiment A resamples the 12.5 m DEM to 30/90/500 m and compares all grids on
a common 500 m grid. Experiment B resamples four products to a common 90 m grid
and compares IC on that grid.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject
from scipy import stats

REPO = Path(__file__).resolve().parents[2]
DATA_ROOT = Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
IC_CORE = REPO / "experiments" / "application_multires"
sys.path.insert(0, str(IC_CORE))

from ic_core import (  # noqa: E402
    flow_accumulation_area,
    forward_accumulate_serial,
    horn_slope_tangent,
    make_graph,
    prepare_weight,
    priority_flood_epsilon,
    read_dem,
    reverse_resistance_serial,
    synthesize_ic,
)

DATA = DATA_ROOT / "12景RT1_重跑_20261222" / "inputs"
EPS = 1e-6
TH_KM2 = 5.0


def resample_dem(src_path, res_m, out_path):
    with rasterio.open(src_path) as src:
        l, b, r, t = src.bounds
        w = max(1, int(round((r - l) / res_m)))
        h = max(1, int(round((t - b) / res_m)))
        transform = from_origin(l, t, res_m, res_m)
        src_res = abs(src.transform.a)
        method = Resampling.average if res_m >= src_res else Resampling.bilinear
        dst = np.full((h, w), np.nan, np.float64)
        reproject(
            source=rasterio.band(src, 1),
            destination=dst,
            src_transform=src.transform,
            src_crs=src.crs,
            dst_transform=transform,
            dst_crs=src.crs,
            resampling=method,
            src_nodata=src.nodata,
            dst_nodata=np.nan,
        )
        prof = src.profile.copy()
        prof.update(
            height=h, width=w, transform=transform,
            dtype="float32", nodata=np.nan, count=1,
        )
        with rasterio.open(out_path, "w", **prof) as d:
            d.write(dst.astype(np.float32), 1)
    return out_path


def compute_ic(dem_path, out_ic):
    grid = read_dem(dem_path)
    valid = grid.valid
    dem = grid.array.copy()
    dem[~valid] = np.nan
    cond = priority_flood_epsilon(dem, valid)
    cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
    graph = make_graph(cond, valid, grid.xres, grid.yres)
    acc = flow_accumulation_area(graph, grid.cell_area)
    target = graph.valid_flat & (acc >= TH_KM2 * 1e6)
    if not np.any(target):
        raise ValueError("target empty: " + str(dem_path))
    tl = np.where(target, 1, 0).astype(np.int32)
    wf = prepare_weight(None, valid, EPS, 1.0).ravel()
    sf = slope.ravel()
    vf = graph.valid_flat
    area, qw, qs = forward_accumulate_serial(
        graph.receiver, graph.order, vf, wf, sf, grid.cell_area
    )
    dd, _ = reverse_resistance_serial(
        graph.receiver, graph.order, vf, target, tl,
        graph.link_distance, wf, sf, EPS,
    )
    _, ic = synthesize_ic(
        area, qw, qs, dd, vf, target, EPS, mask_target=True
    )
    arr = ic.reshape(grid.array.shape).astype(np.float32)
    with rasterio.open(dem_path) as s:
        prof = s.profile.copy()
        prof.update(dtype="float32", nodata=np.nan, count=1)
        with rasterio.open(out_ic, "w", **prof) as d:
            d.write(arr, 1)
    return out_ic


def aggregate(ic_path, ref_path):
    with rasterio.open(ref_path) as r:
        rt, rc = r.transform, r.crs
        shape = (r.height, r.width)
        ca = abs(rt.a) * abs(rt.e)
    with rasterio.open(ic_path) as s:
        v = s.read(1, masked=True).filled(np.nan).astype(np.float64)
        st, sc = s.transform, s.crs
    dst = np.full(shape, np.nan)
    reproject(
        source=v, destination=dst, src_transform=st, src_crs=sc,
        dst_transform=rt, dst_crs=rc, resampling=Resampling.average,
        src_nodata=np.nan, dst_nodata=np.nan,
    )
    return dst, ca


def metrics(ref, other, cell_area):
    v = np.isfinite(ref) & np.isfinite(other)
    n = int(v.sum())
    if n == 0:
        return None
    d = other[v] - ref[v]
    out = dict(
        n_common=n,
        area_km2=round(n * cell_area / 1e6, 2),
        bias=round(float(np.mean(d)), 4),
        rmse=round(float(np.sqrt(np.mean(d**2))), 4),
    )
    out["spearman"] = (
        round(float(stats.spearmanr(ref[v], other[v]).statistic), 4)
        if n >= 3 else None
    )
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--basin", default="大流域")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    tmp = out / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    b = DATA / args.basin
    results = {"basin": args.basin}

    src12 = b / "dem_12.5m.tif"
    A_ic = {}
    for res in [12.5, 30, 90, 500]:
        dem = src12 if res == 12.5 else resample_dem(
            src12, res, tmp / f"from12_{int(res)}m.tif"
        )
        t0 = time.perf_counter()
        p = compute_ic(dem, out / f"A_same_source_{int(res)}m_ic.tif")
        A_ic[res] = p
        print(f"[A] {res} m  IC done  {time.perf_counter()-t0:.1f}s", flush=True)
    ref_path = A_ic[500]
    ref, _ = aggregate(A_ic[12.5], ref_path)
    results["A_grid_spacing"] = {}
    for res, p in A_ic.items():
        a, ca = aggregate(p, ref_path)
        results["A_grid_spacing"][f"{res}m"] = metrics(ref, a, ca)

    prod = {
        "ALOS": b / "dem_12.5m.tif",
        "FABDEM": b / "dem_30m.tif",
        "MERIT": b / "dem_90m.tif",
        "HydroSHEDS": b / "dem_500m.tif",
    }
    B_ic = {}
    for k, src in prod.items():
        dem = resample_dem(src, 90, tmp / f"prod_{k}_90m.tif")
        t0 = time.perf_counter()
        p = compute_ic(dem, out / f"B_product_{k}_90m_ic.tif")
        B_ic[k] = p
        print(f"[B] {k} @90 m  IC done  {time.perf_counter()-t0:.1f}s", flush=True)
    refB, _ = aggregate(B_ic["ALOS"], B_ic["ALOS"])
    results["B_product"] = {}
    for k, p in B_ic.items():
        a, ca = aggregate(p, B_ic["ALOS"])
        results["B_product"][k] = metrics(refB, a, ca)

    (out / "p1_3_summary.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(results, ensure_ascii=False, indent=2))
    print("SAVED", out / "p1_3_summary.json")


if __name__ == "__main__":
    main()
