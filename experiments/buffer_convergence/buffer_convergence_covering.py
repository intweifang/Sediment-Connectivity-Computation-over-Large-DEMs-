# -*- coding: utf-8 -*-
"""Buffer convergence with a covering source DEM (C05 / C06).

Why this script exists
----------------------
The historical ``buffer_convergence.py`` cropped the *analysis* DEM for the
small basin. That DEM is barely larger than the basin itself, so the 5, 10, 15
and 20 km buffers all collapsed onto the same pixel window and produced
identical statistics. Identical numbers there meant "same window", not
"converged". This script fixes that:

* the source DEM is an explicitly supplied, larger raster that must contain
  every requested buffer in full;
* every run records the requested and actual bounds, the affine transform, the
  raster shape, the number of valid cells, the number of reporting cells, the
  number of target cells, whether the window was truncated by the source
  extent, and a sha256 of the valid-domain mask;
* the CRS linear unit is checked to be metres before any distance is applied;
* if any buffer is truncated by the source extent, the run is marked
  ``incomplete`` and the affected rows carry ``usable=false`` instead of
  silently reporting a fake convergence;
* the largest buffer is the reference, and the smaller buffers are compared
  against it on the reporting polygon cell by cell, using global pixel
  coordinates so windows of different sizes can still be aligned.

Acceptance tolerances are declared before the run (``TOLERANCES``) so the
verdict is not chosen after seeing the numbers.

    python experiments/buffer_convergence/buffer_convergence_covering.py \
        --source-dem  /path/to/large_30m.tif \
        --boundary    /path/to/small_basin.shp \
        --label       small_30m \
        --buffers-km  5,10,15,20 \
        --out-dir     .work/buffer_convergence_covering/small_30m
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio import features, windows
from rasterio.windows import Window

COMMON = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(COMMON))
from common import ensure_out_dir, ic_core_source_hash  # noqa: E402

from gullyconn.ic_core import (  # noqa: E402
    flow_accumulation_area,
    horn_slope_tangent,
    make_graph,
    prepare_weight,
    priority_flood_epsilon,
    run_state,
)

EPS = 1e-6
TH = 5.0
SLOPE_MIN = 0.005
SLOPE_MAX = 10.0

# Declared before the run, applied afterwards.
TOLERANCES = {
    "A_max_abs_m2": 1e-6,
    "F_W_max_abs": 1e-9,
    "F_S_max_abs": 1e-9,
    "D_dn_max_abs": 1e-12,
    "IC_max_abs": 1e-9,
    "target_jaccard_min": 1.0,
    "lost_reachable_max": 0,
    "gained_reachable_max": 0,
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file_streaming(path: Path, chunk: int = 1 << 20) -> str:
    """Hash the whole file; the head-only digest is never a substitute."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def mask_hash(mask: np.ndarray) -> str:
    return sha256_bytes(np.packbits(np.ascontiguousarray(mask, dtype=bool)).tobytes())


def run_pipeline(dem, valid, xres, yres, threshold_km2):
    cond = priority_flood_epsilon(dem, valid)
    cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, xres, yres, SLOPE_MIN, SLOPE_MAX)
    graph = make_graph(cond, valid, xres, yres)
    acc = flow_accumulation_area(graph, xres * yres)
    target = graph.valid_flat & (acc >= threshold_km2 * 1e6)
    tl = np.where(target, 1, 0).astype(np.int32)
    weight = prepare_weight(None, valid, EPS, 1.0).ravel()
    state, _ = run_state(
        graph,
        weight,
        slope.ravel(),
        xres * yres,
        target,
        tl,
        threads=1,
        epsilon=EPS,
        parallel=False,
        mask_target=True,
    )
    return state, target


def rasterize(geom, transform, width, height):
    if geom is None or geom.is_empty:
        return np.zeros((height, width), dtype=bool)
    return features.rasterize(
        [(geom, 1)], out_shape=(height, width), transform=transform, fill=0, dtype="uint8"
    ).astype(bool)


def global_ids(row_off, col_off, rows, cols, width):
    """Encode absolute pixel coordinates so differently sized windows align."""
    return (row_off + rows).astype(np.int64) * np.int64(width) + (col_off + cols).astype(np.int64)


def add_unique(groups: dict[int, int], values: dict[str, np.ndarray], gids: np.ndarray) -> None:
    for gid, k in zip(gids.tolist(), range(gids.size)):
        if gid not in groups:
            groups[gid] = len(values["IC"])
            for key in values:
                values[key].append(0.0)


def collect(state, target, orig_mask, row_off, col_off, src_width):
    """Restrict every quantity to the reporting polygon and key it by pixel id."""
    shape = orig_mask.shape
    ic = state.ic.reshape(shape)
    reach = state.reachable.reshape(shape)
    area = state.area.reshape(shape)
    qw = state.q_weight.reshape(shape)
    qs = state.q_slope.reshape(shape)
    ddn = state.d_down.reshape(shape)
    tgt = target.reshape(shape)
    rows, cols = np.nonzero(orig_mask)
    gids = global_ids(row_off, col_off, rows, cols, src_width)
    packed = {
        "A": area[rows, cols].astype(np.float64),
        "F_W": qw[rows, cols].astype(np.float64),
        "F_S": qs[rows, cols].astype(np.float64),
        "D_dn": ddn[rows, cols].astype(np.float64),
        "IC": ic[rows, cols].astype(np.float64),
        "reach": reach[rows, cols].astype(np.float64),
        "target": tgt[rows, cols].astype(np.float64),
    }
    return gids, packed


def compare(ref, cand, tol):
    """Compare candidate against reference on their shared pixel ids."""
    ref_map = {int(g): i for i, g in enumerate(ref[0].tolist())}
    cand_map = {int(g): i for i, g in enumerate(cand[0].tolist())}
    shared = [g for g in ref_map if g in cand_map]
    ri = np.fromiter((ref_map[g] for g in shared), dtype=np.int64, count=len(shared))
    ci = np.fromiter((cand_map[g] for g in shared), dtype=np.int64, count=len(shared))
    out = {"n_shared_cells": int(len(shared))}
    for name in ("A", "F_W", "F_S", "D_dn", "IC"):
        r = ref[1][name][ri]
        c = cand[1][name][ci]
        ok = np.isfinite(r) & np.isfinite(c)
        if ok.sum() == 0:
            out[f"{name}_max_abs"] = None
            out[f"{name}_rmse"] = None
            continue
        diff = c[ok] - r[ok]
        out[f"{name}_max_abs"] = float(np.max(np.abs(diff)))
        out[f"{name}_rmse"] = float(np.sqrt(np.mean(diff ** 2)))
        out[f"{name}_bias"] = float(np.mean(diff))
    ref_reach = ref[1]["reach"][ri] > 0.5
    cand_reach = cand[1]["reach"][ci] > 0.5
    ref_tgt = ref[1]["target"][ri] > 0.5
    cand_tgt = cand[1]["target"][ci] > 0.5
    # Which cells change the contributing area, and are they the target cells
    # that the IC mask excludes? This decides whether "IC converged" and
    # "A did not converge" can both be true for the same pair of runs.
    a_ref = ref[1]["A"][ri]
    a_cand = cand[1]["A"][ci]
    a_changed = np.abs(a_cand - a_ref) > 0
    out["A_changed_cells"] = int(np.sum(a_changed))
    out["A_changed_cells_that_are_target"] = int(np.sum(a_changed & ref_tgt))
    out["A_changed_cells_where_ic_is_finite"] = int(
        np.sum(a_changed & np.isfinite(ref[1]["IC"][ri]) & np.isfinite(cand[1]["IC"][ci]))
    )
    out["lost_reachable"] = int(np.sum(ref_reach & ~cand_reach))
    out["gained_reachable"] = int(np.sum(cand_reach & ~ref_reach))
    union = int(np.sum(ref_tgt | cand_tgt))
    out["target_jaccard"] = float(np.sum(ref_tgt & cand_tgt) / union) if union else 1.0
    out["target_changed"] = int(np.sum(ref_tgt != cand_tgt))
    verdict = {
        "A": out.get("A_max_abs", 0) is not None and abs(out.get("A_max_abs") or 0) <= tol["A_max_abs_m2"],
        "F_W": out.get("F_W_max_abs", 0) is not None and abs(out.get("F_W_max_abs") or 0) <= tol["F_W_max_abs"],
        "F_S": out.get("F_S_max_abs", 0) is not None and abs(out.get("F_S_max_abs") or 0) <= tol["F_S_max_abs"],
        "D_dn": out.get("D_dn_max_abs", 0) is not None and abs(out.get("D_dn_max_abs") or 0) <= tol["D_dn_max_abs"],
        "IC": out.get("IC_max_abs", 0) is not None and abs(out.get("IC_max_abs") or 0) <= tol["IC_max_abs"],
        "target": out["target_jaccard"] >= tol["target_jaccard_min"],
        "reachability": out["lost_reachable"] <= tol["lost_reachable_max"]
        and out["gained_reachable"] <= tol["gained_reachable_max"],
    }
    out["within_tolerance"] = verdict
    out["converged"] = all(verdict.values())
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source-dem", type=Path, required=True)
    ap.add_argument("--boundary", required=True, help="polygon file (any CRS) or WKT .txt")
    ap.add_argument("--label", default="domain")
    ap.add_argument("--threshold-km2", type=float, default=TH,
                    help="target contributing-area threshold; use the adaptive value for that scenario")
    ap.add_argument("--buffers-km", default="5,10,15,20")
    ap.add_argument("--out-dir", type=Path, default=COMMON.parent / ".work" / "buffer_convergence_covering")
    args = ap.parse_args(argv)
    out_dir = ensure_out_dir(args.out_dir)
    buffers = sorted(float(x) for x in args.buffers_km.split(","))

    import geopandas as gpd
    from shapely import wkt
    from shapely.geometry import box as shapely_box

    src_path = args.source_dem.expanduser()
    with rasterio.open(src_path) as src:
        src_crs = src.crs
        src_transform = src.transform
        src_bounds = src.bounds
        src_width, src_height = src.width, src.height
        xres, yres = abs(src_transform.a), abs(src_transform.e)
        dem_nodata = src.nodata
    if src_crs is None:
        raise SystemExit("source DEM has no CRS")
    unit = (src_crs.linear_units or "").lower()
    if unit not in ("metre", "meter", "meters", "metres", "m"):
        raise SystemExit(f"source DEM linear unit is {unit!r}; distance buffers need metres")

    boundary_path = Path(args.boundary).expanduser()
    if boundary_path.suffix.lower() == ".txt":
        geom = wkt.loads(boundary_path.read_text(encoding="utf-8").strip())
        boundary_crs = src_crs
    else:
        gdf = gpd.read_file(boundary_path)
        boundary_crs = gdf.crs
        geom = gdf.geometry.union_all()
    if boundary_crs is not None and boundary_crs != src_crs:
        geom = gpd.GeoSeries([geom], crs=boundary_crs).to_crs(src_crs).iloc[0]

    dem_box = shapely_box(*src_bounds)
    runs = {}
    truncated_any = False
    for d in buffers:
        t0 = time.perf_counter()
        buffered = geom.buffer(d * 1000.0)
        win = windows.from_bounds(*buffered.bounds, transform=src_transform)
        win = win.round_offsets().round_lengths()
        clamped = win.intersection(Window(0, 0, src_width, src_height))
        clipped = int(clamped.width) != int(win.width) or int(clamped.height) != int(win.height)
        truncated = (not dem_box.contains(buffered)) or clipped
        with rasterio.open(src_path) as src:
            transform = src.window_transform(clamped)
            raw = src.read(1, window=clamped, masked=True)
            data = raw.filled(np.nan).astype(np.float64)
        valid = np.isfinite(data)
        inside = rasterize(buffered, transform, data.shape[1], data.shape[0])
        valid &= inside
        data[~valid] = np.nan
        orig_mask = rasterize(geom, transform, data.shape[1], data.shape[0])
        state, target = run_pipeline(data, valid, xres, yres, args.threshold_km2)
        gids, packed = collect(state, target, orig_mask, int(clamped.row_off), int(clamped.col_off), src_width)
        runs[d] = {"gids": gids, "values": packed}
        record = {
            "buffer_km": d,
            "requested_bounds_m": [round(v, 3) for v in buffered.bounds],
            "actual_bounds_m": [round(v, 3) for v in rasterio.windows.bounds(clamped, src_transform)],
            "actual_window": [int(clamped.col_off), int(clamped.row_off), int(clamped.width), int(clamped.height)],
            "transform": list(transform)[:6],
            "shape": [int(data.shape[0]), int(data.shape[1])],
            "source_dem_bounds_m": [round(v, 3) for v in src_bounds],
            "source_dem_shape": [int(src_height), int(src_width)],
            "truncated_by_source_extent": bool(truncated),
            "window_clipped": bool(clipped),
            "n_valid_in_buffer": int(valid.sum()),
            "n_reporting_cells": int(orig_mask.sum()),
            "n_target_in_reporting": int((target.reshape(orig_mask.shape) & orig_mask).sum()),
            "n_reporting_reachable": int((state.reachable.reshape(orig_mask.shape) & orig_mask).sum()),
            "valid_domain_sha256": mask_hash(valid),
            "elapsed_s": round(time.perf_counter() - t0, 2),
            "usable": (not truncated),
        }
        runs[d]["record"] = record
        truncated_any |= bool(truncated)
        print(json.dumps(record, ensure_ascii=False), flush=True)

    ref_d = max(buffers)
    comparisons = []
    for d in buffers:
        if d == ref_d:
            continue
        row = {
            "buffer_km": d,
            "reference_buffer_km": ref_d,
            "candidate_truncated": runs[d]["record"]["truncated_by_source_extent"],
            "reference_truncated": runs[ref_d]["record"]["truncated_by_source_extent"],
        }
        row.update(compare((runs[ref_d]["gids"], runs[ref_d]["values"]), (runs[d]["gids"], runs[d]["values"]), TOLERANCES))
        if row["candidate_truncated"] or row["reference_truncated"]:
            row["converged"] = None
            row["note"] = "truncated by source extent; not a convergence test"
        comparisons.append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)

    payload = {
        "experiment_id": "BUF-COV-20261102",
        "label": args.label,
        "source_dem": src_path.name,
        # Two different digests, each labelled with its algorithm and scope: a
        # first-megabyte digest is a sampling check, not a file identity.
        "source_dem_hash": {
            "algorithm": "sha256",
            "scope": "whole file",
            "value": sha256_file_streaming(src_path),
        },
        "source_dem_hash_head": {
            "algorithm": "sha256",
            "scope": "first 1048576 bytes",
            "value": sha256_bytes(src_path.read_bytes()[: 1 << 20]),
        },
        "boundary": boundary_path.name,
        "crs": src_crs.to_string(),
        "crs_linear_unit": unit,
        "resolution_m": [xres, yres],
        "threshold_domain_km2": args.threshold_km2,
        "tolerances": TOLERANCES,
        "ic_core_sha256": ic_core_source_hash(),
        "buffers_km": buffers,
        "reference_buffer_km": ref_d,
        "truncated_any": bool(truncated_any),
        "status": "incomplete_source_dem_too_small" if truncated_any else "ok",
        "runs": [runs[d]["record"] for d in buffers],
        "comparisons": comparisons,
    }
    (out_dir / "buffer_convergence_covering.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print("STATUS", payload["status"], flush=True)
    print("DONE", out_dir, flush=True)


if __name__ == "__main__":
    main()
