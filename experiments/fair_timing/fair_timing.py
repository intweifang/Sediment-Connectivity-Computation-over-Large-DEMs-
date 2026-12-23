# -*- coding: utf-8 -*-
"""Fair paired timing for M0-M4 (JNa review checklist, round 1).

Stages
------
downstream_kernel:
    M0 = full-domain cell-by-cell path tracing; M1 = inverse-topological
    recurrence. Both operate on the same graph, weights, slopes and target.
complete_ic:
    M0/M1/M2/M3/M4 include forward accumulation, downslope evaluation and IC
    synthesis on the same preprocessed inputs. M0 uses its own path-traced
    downslope state; no M1 output is substituted.

Repeats: five by default. Peak RSS is sampled every 10 ms during each timed
call; baseline, peak and delta are recorded separately. Each record includes
the input SHA-256, target SHA-256, code commit/dirty flag, actual Numba thread
count and threading layer, start/end time and exit status.

Usage (PowerShell):
    python experiments/fair_timing/fair_timing.py `
        "data/dem_12.5m.tif|12.5m_large" `
        --repeats 5 --out-dir .work/fair_timing
"""
from __future__ import annotations

import argparse
import csv
import gc
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import numba
import psutil
from numba import get_num_threads, set_num_threads, threading_layer

COMMON = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(COMMON))
from common import add_common_arguments, ensure_out_dir, ic_core_source_hash, parse_inputs  # noqa: E402

from gullyconn.ic_core import (  # noqa: E402
    PeakMemorySampler,
    block_state_transfer,
    flow_accumulation_area,
    forward_accumulate_parallel_colored,
    forward_accumulate_serial,
    horn_slope_tangent,
    make_graph,
    naive_independent_blocks,
    path_trace_resistance_selected,
    prepare_weight,
    priority_flood_epsilon,
    read_dem,
    reverse_resistance_parallel,
    reverse_resistance_serial,
    synthesize_ic,
)

EPS = 1e-6
THRESHOLD_KM2 = 5.0
BLOCK_SIZE = 512


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_array(array: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def git_state(repo: Path) -> tuple[str, bool, str]:
    try:
        commit = subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True, stderr=subprocess.DEVNULL
        ).strip()
        dirty = bool(
            subprocess.check_output(
                ["git", "-C", str(repo), "status", "--porcelain"], text=True, stderr=subprocess.DEVNULL
            ).strip()
        )
        branch = subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "--abbrev-ref", "HEAD"], text=True, stderr=subprocess.DEVNULL
        ).strip()
        return commit, dirty, branch
    except Exception:
        return "unknown", True, "unknown"


def environment() -> dict:
    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "numba": numba.__version__,
        "rasterio": __import__("rasterio").__version__,
        "gdal": __import__("rasterio").__gdal_version__,
        "psutil": psutil.__version__,
        "os": platform.platform(),
        "cpu_logical": psutil.cpu_count(True),
        "cpu_physical": psutil.cpu_count(False),
        "ram_total_gb": round(psutil.virtual_memory().total / 1024**3, 1),
    }


def build(dem_path: Path, threshold_km2: float):
    grid = read_dem(dem_path)
    valid = grid.valid
    dem = grid.array.copy()
    dem[~valid] = np.nan
    cond = priority_flood_epsilon(dem, valid)
    cond[~valid] = np.nan
    slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
    graph = make_graph(cond, valid, grid.xres, grid.yres)
    acc = flow_accumulation_area(graph, grid.cell_area)
    target = graph.valid_flat & (acc >= threshold_km2 * 1_000_000.0)
    if not np.any(target):
        raise ValueError("target set is empty")
    tl = np.where(target, 1, 0).astype(np.int32)
    weight = prepare_weight(None, valid, EPS, 1.0).ravel()
    return grid, graph, target, tl, weight, slope.ravel(), dem, cond


def ic_from_selected(area, qw, qs, d_down_selected, idx_all, target, eps):
    a = area[idx_all]
    fw = qw[idx_all]
    fs = qs[idx_all]
    tgt = target[idx_all]
    ok = a > 0
    wbar = np.zeros_like(a)
    sbar = np.zeros_like(a)
    np.divide(fw, a, out=wbar, where=ok)
    np.divide(fs, a, out=sbar, where=ok)
    dup = wbar * sbar * np.sqrt(a)
    reach = ok & np.isfinite(d_down_selected) & (~tgt)
    pos = reach & (dup > 0)
    ic = np.full(a.shape, np.nan)
    ic[pos] = np.log10(dup[pos] / np.maximum(d_down_selected[pos], eps))
    return ic, dup


def timed_call(fn, sampler_interval: float = 0.01):
    with PeakMemorySampler(sampler_interval) as sampler:
        baseline = float(sampler.peak_mb)
        t0 = time.perf_counter()
        result = fn()
        elapsed = time.perf_counter() - t0
        peak = float(sampler.peak_mb)
    return result, elapsed, baseline, peak


def safe_threading_layer() -> str | None:
    try:
        return str(threading_layer())
    except Exception:
        return None


def compare(reference: np.ndarray, candidate: np.ndarray) -> dict:
    valid = np.isfinite(reference) & np.isfinite(candidate)
    if not np.any(valid):
        return {"n_common": 0, "rmse": None, "bias": None, "max_abs": None}
    delta = candidate[valid] - reference[valid]
    return {
        "n_common": int(valid.sum()),
        "rmse": float(np.sqrt(np.mean(delta**2))),
        "bias": float(np.mean(delta)),
        "max_abs": float(np.max(np.abs(delta))),
    }


def run_config(dem_path: Path, label: str, repeats: int, out_dir: Path, commit: str, dirty: bool, branch: str, env: dict, methods_filter: set[str], stages_filter: set[str], skip_heavy_warmup: bool = False):
    config_id = f"{label}_{uuid.uuid4().hex[:8]}"
    dem_hash = sha256_file(dem_path)
    print(f"===== {label} ({config_id}) =====", flush=True)
    print(f"  input_sha256={dem_hash[:16]}...", flush=True)
    t_build = time.perf_counter()
    grid, graph, target, tl, weight, slope, dem_raw, cond = build(dem_path, THRESHOLD_KM2)
    build_seconds = time.perf_counter() - t_build
    vf = graph.valid_flat
    idx_all = np.flatnonzero(vf).astype(np.int64)
    n_valid = int(np.count_nonzero(vf))
    n_target = int(target.sum())
    target_hash = sha256_array(target)
    base_record = {
        "config_id": config_id,
        "config": label,
        "dem_name": dem_path.name,
        "input_sha256": dem_hash,
        "input_size_bytes": dem_path.stat().st_size,
        "target_sha256": target_hash,
        "n_cells": int(vf.size),
        "n_valid": n_valid,
        "n_target": n_target,
        "cell_area_m2": float(grid.cell_area),
        "xres_m": float(grid.xres),
        "yres_m": float(grid.yres),
        "threshold_km2": THRESHOLD_KM2,
        "epsilon": EPS,
        "block_size": BLOCK_SIZE,
        "preprocess_seconds": round(build_seconds, 4),
        "code_commit": commit,
        "code_dirty": dirty,
        "branch": branch,
        "ic_core_sha256": ic_core_source_hash(),
        **env,
    }
    del dem_raw, cond
    gc.collect()

    # Warm-up and reference states. M1 is computed once before timing to serve
    # as the comparison reference; its timed runs are recorded separately.
    print("  warm-up / references...", flush=True)
    set_num_threads(1)
    area_w, qw_w, qs_w = forward_accumulate_serial(graph.receiver, graph.order, vf, weight, slope, grid.cell_area)
    d_m1, _ = reverse_resistance_serial(graph.receiver, graph.order, vf, target, tl, graph.link_distance, weight, slope, EPS)
    _, ic_m1_full = synthesize_ic(area_w, qw_w, qs_w, d_m1, vf, target, EPS, mask_target=True)
    ref_m1_ic = ic_m1_full[idx_all].copy()
    ref_m1_down = d_m1[idx_all].copy()
    del area_w, qw_w, qs_w, ic_m1_full

    # Compile only the methods selected for this run. The M1 reference above
    # already warms the serial recurrence; M0/M2 need their own kernels.
    if "M0" in methods_filter:
        print("  warm-up M0...", flush=True)
        path_trace_resistance_selected(
            graph.receiver, vf, target, tl, graph.link_distance, weight, slope, EPS, idx_all[:2000]
        )
    if "M2" in methods_filter:
        print("  warm-up M2...", flush=True)
        set_num_threads(8)
        forward_accumulate_parallel_colored(
            graph.receiver, graph.order, graph.level_offsets, vf, weight, slope, grid.cell_area, graph.ncols
        )
        reverse_resistance_parallel(
            graph.receiver, graph.order, graph.level_offsets, vf, target, tl, graph.link_distance, weight, slope, EPS
        )
        set_num_threads(1)
    if "M3" in methods_filter and not skip_heavy_warmup:
        print("  warm-up M3...", flush=True)
        naive_independent_blocks(graph, weight, slope, grid.cell_area, target, tl, BLOCK_SIZE, EPS, True)
    if "M4" in methods_filter and not skip_heavy_warmup:
        print("  warm-up M4...", flush=True)
        block_state_transfer(graph, weight, slope, grid.cell_area, target, tl, BLOCK_SIZE, EPS, True)
    gc.collect()

    def m0_down():
        return path_trace_resistance_selected(
            graph.receiver, vf, target, tl, graph.link_distance, weight, slope, EPS, idx_all
        )

    def m1_down():
        return reverse_resistance_serial(
            graph.receiver, graph.order, vf, target, tl, graph.link_distance, weight, slope, EPS
        )

    def m0_complete():
        area, qw, qs = forward_accumulate_serial(graph.receiver, graph.order, vf, weight, slope, grid.cell_area)
        d_sel, _ = path_trace_resistance_selected(
            graph.receiver, vf, target, tl, graph.link_distance, weight, slope, EPS, idx_all
        )
        ic_sel, _ = ic_from_selected(area, qw, qs, d_sel, idx_all, target, EPS)
        return area, qw, qs, d_sel, ic_sel

    def m1_complete():
        area, qw, qs = forward_accumulate_serial(graph.receiver, graph.order, vf, weight, slope, grid.cell_area)
        dd, _ = reverse_resistance_serial(
            graph.receiver, graph.order, vf, target, tl, graph.link_distance, weight, slope, EPS
        )
        _, ic = synthesize_ic(area, qw, qs, dd, vf, target, EPS, mask_target=True)
        return area, qw, qs, dd, ic

    def m2_complete():
        set_num_threads(8)
        area, qw, qs = forward_accumulate_parallel_colored(
            graph.receiver, graph.order, graph.level_offsets, vf, weight, slope, grid.cell_area, graph.ncols
        )
        dd, _ = reverse_resistance_parallel(
            graph.receiver, graph.order, graph.level_offsets, vf, target, tl, graph.link_distance, weight, slope, EPS
        )
        _, ic = synthesize_ic(area, qw, qs, dd, vf, target, EPS, mask_target=True)
        return area, qw, qs, dd, ic

    def m3_complete():
        return naive_independent_blocks(graph, weight, slope, grid.cell_area, target, tl, BLOCK_SIZE, EPS, True)

    def m4_complete():
        return block_state_transfer(graph, weight, slope, grid.cell_area, target, tl, BLOCK_SIZE, EPS, True)

    methods = []
    if "downstream_kernel" in stages_filter:
        if "M0" in methods_filter:
            methods.append(("M0", "downstream_kernel", m0_down, 1))
        if "M1" in methods_filter:
            methods.append(("M1", "downstream_kernel", m1_down, 1))
    if "complete_ic" in stages_filter:
        if "M0" in methods_filter:
            methods.append(("M0", "complete_ic", m0_complete, 1))
        if "M1" in methods_filter:
            methods.append(("M1", "complete_ic", m1_complete, 1))
        if "M2" in methods_filter:
            methods.append(("M2", "complete_ic", m2_complete, 8))
        if "M3" in methods_filter:
            methods.append(("M3", "complete_ic", m3_complete, 1))
        if "M4" in methods_filter:
            methods.append(("M4", "complete_ic", m4_complete, 1))
    if not methods:
        raise SystemExit("no methods selected; check --methods/--stages")
    records = []
    for method, stage, fn, threads in methods:
        for repeat in range(1, repeats + 1):
            set_num_threads(threads)
            actual_threads = int(get_num_threads())
            started = utc_now()
            t0 = time.perf_counter()
            try:
                result, elapsed, baseline, peak = timed_call(fn)
                exit_status = "ok"
                error = None
            except Exception as exc:  # keep a record of failed runs
                elapsed = time.perf_counter() - t0
                baseline = peak = float("nan")
                exit_status = "error"
                error = f"{type(exc).__name__}: {exc}"
                result = None
            finished = utc_now()
            record = {
                **base_record,
                "experiment_id": f"FAIR-{config_id}-{method}-{stage}-r{repeat}",
                "method": method,
                "stage": stage,
                "repeat_id": repeat,
                "threads_requested": threads,
                "threads_actual": actual_threads,
                "threading_layer": safe_threading_layer(),
                "started_at": started,
                "finished_at": finished,
                "elapsed_s": round(elapsed, 6),
                "baseline_rss_mb": round(baseline, 1) if np.isfinite(baseline) else None,
                "peak_rss_mb": round(peak, 1) if np.isfinite(peak) else None,
                "delta_rss_mb": round(peak - baseline, 1) if np.isfinite(peak) and np.isfinite(baseline) else None,
                "exit_status": exit_status,
                "error": error,
            }
            # Numerical agreement against the independently constructed M1 reference.
            if result is not None:
                if method == "M0" and stage == "downstream_kernel":
                    record["comparison"] = compare(ref_m1_down, result[0])
                elif method == "M1" and stage == "downstream_kernel":
                    record["comparison"] = compare(ref_m1_down, result[0][idx_all])
                elif method == "M0" and stage == "complete_ic":
                    record["comparison"] = compare(ref_m1_ic, result[4])
                elif method == "M1" and stage == "complete_ic":
                    record["comparison"] = compare(ref_m1_ic, result[4][idx_all])
                elif method == "M2":
                    record["comparison"] = compare(ref_m1_ic, result[4][idx_all])
                elif method == "M3":
                    record["comparison"] = compare(ref_m1_ic, result.ic[idx_all])
                elif method == "M4":
                    record["comparison"] = compare(ref_m1_ic, result[0].ic[idx_all])
            records.append(record)
            with (out_dir / "fair_timing.jsonl").open("a", encoding="utf-8") as handle:
                handle.write(json.dumps(record, ensure_ascii=False) + "\n")
            print(
                f"  {method:2s} {stage:17s} r{repeat} {exit_status:5s} "
                f"{record['elapsed_s']:10.4f}s peak={record['peak_rss_mb']}MB",
                flush=True,
            )
            if result is not None:
                del result
            gc.collect()
            if exit_status != "ok":
                break
    del graph, target, tl, weight, slope, ref_m1_ic, ref_m1_down
    gc.collect()
    return records


def summarize(out_dir: Path):
    records = []
    with (out_dir / "fair_timing.jsonl").open(encoding="utf-8") as handle:
        for line in handle:
            if line.strip():
                records.append(json.loads(line))
    rows = []
    keys = sorted({(r["config"], r["method"], r["stage"]) for r in records})
    for config, method, stage in keys:
        subset = [r for r in records if (r["config"], r["method"], r["stage"]) == (config, method, stage)]
        times = [r["elapsed_s"] for r in subset if r["exit_status"] == "ok"]
        if not times:
            continue
        q1, q3 = np.percentile(times, [25, 75])
        rows.append(
            {
                "config": config,
                "method": method,
                "stage": stage,
                "repeats": len(times),
                "median_s": round(float(np.median(times)), 6),
                "q1_s": round(float(q1), 6),
                "q3_s": round(float(q3), 6),
                "iqr_s": round(float(q3 - q1), 6),
                "min_s": round(float(min(times)), 6),
                "max_s": round(float(max(times)), 6),
                "peak_rss_mb": max((r["peak_rss_mb"] for r in subset if r["peak_rss_mb"] is not None), default=None),
                "threads_actual": sorted({r["threads_actual"] for r in subset}),
                "threading_layer": sorted({str(r["threading_layer"]) for r in subset}),
                "exit_statuses": sorted({r["exit_status"] for r in subset}),
            }
        )
    with (out_dir / "fair_timing_summary.csv").open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    ratio_rows = []
    configs = sorted({r["config"] for r in rows})
    for config in configs:
        by = {(r["method"], r["stage"]): r for r in rows if r["config"] == config}
        def ratio(num, den):
            if num in by and den in by:
                return round(by[num]["median_s"] / by[den]["median_s"], 4)
            return None
        ratio_rows.append(
            {
                "config": config,
                "M0_over_M1_downstream": ratio(("M0", "downstream_kernel"), ("M1", "downstream_kernel")),
                "M0_over_M1_complete_ic": ratio(("M0", "complete_ic"), ("M1", "complete_ic")),
                "M2_over_M1_complete_ic": ratio(("M2", "complete_ic"), ("M1", "complete_ic")),
                "M3_over_M1_complete_ic": ratio(("M3", "complete_ic"), ("M1", "complete_ic")),
                "M4_over_M1_complete_ic": ratio(("M4", "complete_ic"), ("M1", "complete_ic")),
            }
        )
    with (out_dir / "fair_timing_ratios.csv").open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(ratio_rows[0].keys()))
        writer.writeheader()
        writer.writerows(ratio_rows)
    print("SUMMARY", json.dumps(rows, ensure_ascii=False, indent=2))
    print("RATIOS", json.dumps(ratio_rows, ensure_ascii=False, indent=2))


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    add_common_arguments(parser)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--skip-heavy-warmup", action="store_true", help="skip M3/M4 untimed warm-ups")
    parser.add_argument("--methods", default="M0,M1,M2", help="comma-separated M0,M1,M2,M3,M4")
    parser.add_argument("--stages", default="downstream_kernel,complete_ic", help="comma-separated downstream_kernel,complete_ic")
    args = parser.parse_args(argv)
    methods_filter = {item.strip().upper() for item in args.methods.split(",") if item.strip()}
    stages_filter = {item.strip() for item in args.stages.split(",") if item.strip()}
    out_dir = ensure_out_dir(args.out_dir)
    repo = Path(__file__).resolve().parents[2]
    commit, dirty, branch = git_state(repo)
    env = environment()
    print(f"commit={commit} dirty={dirty} branch={branch}", flush=True)
    jsonl = out_dir / "fair_timing.jsonl"
    if jsonl.exists():
        archive = out_dir / f"fair_timing_{datetime.now().strftime('%Y%m%d_%H%M%S')}.jsonl"
        jsonl.replace(archive)
        print(f"archived previous records to {archive}", flush=True)
    for dem_path, label in parse_inputs(args.inputs):
        run_config(dem_path, label, args.repeats, out_dir, commit, dirty, branch, env, methods_filter, stages_filter, args.skip_heavy_warmup)
    summarize(out_dir)


if __name__ == "__main__":
    main()