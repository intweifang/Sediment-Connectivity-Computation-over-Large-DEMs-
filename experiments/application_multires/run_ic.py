from __future__ import annotations

import argparse
import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

from ic_core import (
    PeakMemorySampler,
    block_state_transfer,
    boundary_band_mask,
    dem_roughness_weight,
    estimate_memory_gb,
    flow_accumulation_area,
    horn_slope_tangent,
    json_dump,
    make_graph,
    metrics,
    naive_independent_blocks,
    path_trace_resistance,
    path_trace_resistance_selected,
    prepare_target,
    prepare_weight,
    priority_flood_epsilon,
    read_aligned_raster,
    read_dem,
    run_state,
    save_outputs,
    warmup_numba,
    write_raster,
)


def load_config(path: str | Path) -> dict[str, Any]:
    with Path(path).open("r", encoding="utf-8") as f:
        return yaml.safe_load(f) or {}


def resolve_input_path(value: str | None, config_dir: Path) -> str | None:
    if not value:
        return None
    p = Path(os.path.expandvars(value)).expanduser()
    if not p.is_absolute():
        p = (config_dir / p).resolve()
    return str(p)


def forward_pre_target(graph, weight, slope, cell_area):
    from ic_core import forward_accumulate_serial

    return forward_accumulate_serial(
        graph.receiver,
        graph.order,
        graph.valid_flat,
        weight,
        slope,
        cell_area,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="DEM 沉积物连通性指数（IC）拓扑并行与双向边界状态实验"
    )
    parser.add_argument("--config", required=True, help="YAML 配置文件")
    args = parser.parse_args()

    config_path = Path(args.config).expanduser().resolve()
    config_dir = config_path.parent
    cfg = load_config(config_path)
    inp = cfg.get("input", {})
    par = cfg.get("parameters", {})
    exp = cfg.get("experiments", {})

    out_dir = Path(os.path.expandvars(str(cfg.get("output_dir", "output_ic")))).expanduser()
    if not out_dir.is_absolute():
        out_dir = (config_dir / out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    dem_path = resolve_input_path(inp.get("dem"), config_dir)
    if not dem_path:
        raise ValueError("配置文件 input.dem 不能为空。")
    weight_path = resolve_input_path(inp.get("weight"), config_dir)
    target_path = resolve_input_path(inp.get("target"), config_dir)

    warmup_numba()
    timings: list[dict[str, Any]] = []

    t = time.perf_counter()
    grid = read_dem(dem_path)
    timings.append({"stage": "read_dem", "seconds": time.perf_counter() - t})
    n_cells = int(grid.array.size)
    n_valid = int(np.count_nonzero(grid.valid))
    mem_est = estimate_memory_gb(n_cells)

    # Hydrological conditioning.
    fill_setting = par.get("fill_depressions", True)
    if isinstance(fill_setting, str):
        fill_setting = fill_setting.strip().lower() in {"true", "yes", "1", "on"}
    dem_work = grid.array
    if bool(fill_setting):
        t = time.perf_counter()
        dem_work = priority_flood_epsilon(grid.array, grid.valid)
        timings.append({"stage": "priority_flood_fill", "seconds": time.perf_counter() - t})
        write_raster(out_dir / "dem_hydrologically_conditioned.tif", dem_work.ravel(), grid)

    # Local slope.
    slope_min = float(par.get("slope_min", 0.005))
    slope_max = float(par.get("slope_max", 10.0))
    t = time.perf_counter()
    slope = horn_slope_tangent(
        dem_work,
        grid.valid,
        grid.xres,
        grid.yres,
        slope_min=slope_min,
        slope_max=slope_max,
    )
    timings.append({"stage": "slope", "seconds": time.perf_counter() - t})
    write_raster(out_dir / "slope_tangent.tif", slope.ravel(), grid)

    # D8 graph and topology.
    t = time.perf_counter()
    graph = make_graph(dem_work, grid.valid, grid.xres, grid.yres)
    timings.append({"stage": "flow_graph_and_topology", "seconds": time.perf_counter() - t})

    # Weight input. Default is W=1.
    weight_mode = str(inp.get("weight_mode", "auto")).strip().lower()
    if weight_mode == "auto":
        weight_mode = "raster" if weight_path else "constant"
    weight_arr: np.ndarray | None = None
    roughness_arr: np.ndarray | None = None
    if weight_mode == "constant":
        weight_source = "constant_W_1"
    elif weight_mode == "raster":
        if not weight_path:
            raise ValueError("weight_mode=raster 时必须提供 input.weight。")
        t = time.perf_counter()
        weight_arr = read_aligned_raster(weight_path, grid, categorical=False)
        timings.append({"stage": "read_weight", "seconds": time.perf_counter() - t})
        weight_source = f"raster:{weight_path}"
    elif weight_mode == "dem_roughness":
        t = time.perf_counter()
        weight_arr, roughness_arr = dem_roughness_weight(
            grid.array,
            grid.valid,
            window_pixels=int(par.get("roughness_window_pixels", 5)),
            lower_percentile=float(par.get("roughness_lower_percentile", 2.0)),
            upper_percentile=float(par.get("roughness_upper_percentile", 98.0)),
            weight_min=float(par.get("weight_min", 0.001)),
        )
        timings.append({"stage": "dem_roughness_weight", "seconds": time.perf_counter() - t})
        weight_source = "dem_roughness"
    else:
        raise ValueError("input.weight_mode 只能是 auto、constant、raster 或 dem_roughness。")

    weight_2d = prepare_weight(
        weight_arr,
        grid.valid,
        float(par.get("weight_min", 0.001)),
        float(par.get("weight_max", 1.0)),
    )
    weight = weight_2d.ravel()
    slope_flat = slope.ravel()
    write_raster(out_dir / "weight_used.tif", weight, grid)
    if roughness_arr is not None:
        write_raster(out_dir / "roughness_index.tif", roughness_arr.ravel(), grid)

    # Pre-accumulation for automatic stream target extraction.
    t = time.perf_counter()
    pre_area = flow_accumulation_area(graph, grid.cell_area)
    timings.append({"stage": "pre_target_accumulation", "seconds": time.perf_counter() - t})

    target_arr = None
    if target_path:
        t = time.perf_counter()
        target_arr = read_aligned_raster(target_path, grid, categorical=True)
        timings.append({"stage": "read_target", "seconds": time.perf_counter() - t})
        target_source = f"raster:{target_path}"
    else:
        target_source = "auto_stream_from_flow_accumulation"

    target_threshold_km2 = float(par.get("target_area_threshold_km2", 5.0))
    target, target_label = prepare_target(
        target_arr,
        pre_area,
        grid.valid,
        target_threshold_km2,
    )
    write_raster(out_dir / "target_used.tif", target.astype(np.float64), grid, dtype="uint8")

    epsilon = float(par.get("epsilon", 1e-6))
    mask_target = bool(par.get("mask_target_in_ic", True))
    thread_list = sorted({int(v) for v in exp.get("threads", [1, 2, 4, 8]) if int(v) >= 1})
    if 1 not in thread_list:
        thread_list.insert(0, 1)

    # Deterministic serial topology result: numerical reference.
    with PeakMemorySampler() as mem:
        serial_state, serial_t = run_state(
            graph,
            weight,
            slope_flat,
            grid.cell_area,
            target,
            target_label,
            threads=1,
            epsilon=epsilon,
            parallel=False,
            mask_target=mask_target,
        )
    serial_peak_mb = mem.peak_mb
    timings.append(
        {
            "stage": "topology_serial",
            "seconds": serial_t["state_seconds"],
            "threads": 1,
            "peak_rss_mb": serial_peak_mb,
        }
    )

    performance_rows: list[dict[str, Any]] = [
        {
            "method": "topology_serial",
            "comparison_variable": "IC",
            "threads": 1,
            **serial_t,
            "speedup_vs_topology_serial": 1.0,
            "parallel_efficiency": 1.0,
            "peak_rss_mb": serial_peak_mb,
            "n_compared": int(np.count_nonzero(np.isfinite(serial_state.ic))),
            "mae": 0.0,
            "rmse": 0.0,
            "max_abs": 0.0,
            "bias": 0.0,
        }
    ]

    selected_output_state = serial_state
    parallel_t1: float | None = None
    for threads in thread_list:
        with PeakMemorySampler() as mem:
            state, tt = run_state(
                graph,
                weight,
                slope_flat,
                grid.cell_area,
                target,
                target_label,
                threads=threads,
                epsilon=epsilon,
                parallel=True,
                mask_target=mask_target,
            )
        if threads == 1:
            parallel_t1 = tt["state_seconds"]
        if threads == max(thread_list):
            selected_output_state = state
        m = metrics(serial_state.ic, state.ic, graph.valid_flat)
        performance_rows.append(
            {
                "method": "topology_parallel",
                "comparison_variable": "IC",
                "threads": threads,
                **tt,
                "speedup_vs_parallel_1": (
                    parallel_t1 / tt["state_seconds"] if parallel_t1 else 1.0
                ),
                "speedup_vs_topology_serial": serial_t["state_seconds"] / tt["state_seconds"],
                "parallel_efficiency": (
                    (parallel_t1 / tt["state_seconds"]) / threads
                    if parallel_t1
                    else 1.0 / threads
                ),
                "peak_rss_mb": mem.peak_mb,
                **m,
            }
        )

    # Traditional per-pixel complete downstream path tracing.
    if bool(exp.get("run_path_trace_baseline", True)):
        max_full = int(exp.get("path_trace_max_cells", 1_000_000))
        candidates = np.flatnonzero(
            graph.valid_flat & ~target & np.isfinite(serial_state.d_down)
        ).astype(np.int64)
        if candidates.size <= max_full:
            with PeakMemorySampler() as mem:
                t = time.perf_counter()
                dd_trace, _ = path_trace_resistance(
                    graph.receiver,
                    graph.valid_flat,
                    target,
                    target_label,
                    graph.link_distance,
                    weight,
                    slope_flat,
                    epsilon,
                )
                seconds = time.perf_counter() - t
            m = metrics(serial_state.d_down, dd_trace, graph.valid_flat)
            performance_rows.append(
                {
                    "method": "naive_path_trace_full",
                    "comparison_variable": "D_down",
                    "threads": 1,
                    "sample_cells": int(candidates.size),
                    "state_seconds": seconds,
                    "estimated_full_seconds": seconds,
                    "speedup_vs_topology_serial": serial_t["reverse_seconds"] / max(seconds, 1e-12),
                    "peak_rss_mb": mem.peak_mb,
                    **m,
                }
            )
        else:
            sample_n = min(int(exp.get("path_trace_sample_cells", 200_000)), candidates.size)
            seed = int(exp.get("random_seed", 42))
            rng = np.random.default_rng(seed)
            selected = np.sort(rng.choice(candidates, size=sample_n, replace=False)).astype(np.int64)
            with PeakMemorySampler() as mem:
                t = time.perf_counter()
                dd_sample, _ = path_trace_resistance_selected(
                    graph.receiver,
                    graph.valid_flat,
                    target,
                    target_label,
                    graph.link_distance,
                    weight,
                    slope_flat,
                    epsilon,
                    selected,
                )
                seconds = time.perf_counter() - t
            m = metrics(
                serial_state.d_down[selected],
                dd_sample,
                np.ones(selected.size, dtype=bool),
            )
            estimated_full = seconds * candidates.size / max(sample_n, 1)
            performance_rows.append(
                {
                    "method": "naive_path_trace_sample",
                    "comparison_variable": "D_down",
                    "threads": 1,
                    "sample_cells": int(sample_n),
                    "reachable_candidate_cells": int(candidates.size),
                    "state_seconds": seconds,
                    "seconds_per_sample_cell": seconds / max(sample_n, 1),
                    "estimated_full_seconds": estimated_full,
                    "estimated_topology_speedup": estimated_full / max(serial_t["reverse_seconds"], 1e-12),
                    "peak_rss_mb": mem.peak_mb,
                    **m,
                }
            )

    # Ordinary independent blocks versus explicit bidirectional state transfer.
    block_rows: list[dict[str, Any]] = []
    for block_size in [int(v) for v in exp.get("block_sizes", [256, 512, 1024, 2048])]:
        if block_size < 2:
            continue
        boundary_mask = boundary_band_mask(
            graph.nrows,
            graph.ncols,
            block_size,
            int(exp.get("boundary_width_pixels", 5)),
        )

        with PeakMemorySampler() as mem:
            transferred_state, transfer_report = block_state_transfer(
                graph,
                weight,
                slope_flat,
                grid.cell_area,
                target,
                target_label,
                block_size,
                epsilon,
                mask_target,
            )
        transfer_peak_mb = mem.peak_mb

        transfer_global = metrics(serial_state.ic, transferred_state.ic, graph.valid_flat)
        transfer_boundary = metrics(
            serial_state.ic,
            transferred_state.ic,
            graph.valid_flat & boundary_mask,
        )

        naive_seconds = math.nan
        naive_peak_mb = math.nan
        naive_global = {k: math.nan for k in ("n_compared", "mae", "rmse", "max_abs", "bias")}
        naive_boundary = naive_global.copy()
        naive_unreachable = math.nan
        if bool(exp.get("run_naive_independent_blocks", True)):
            t = time.perf_counter()
            with PeakMemorySampler() as mem:
                naive_state = naive_independent_blocks(
                    graph,
                    weight,
                    slope_flat,
                    grid.cell_area,
                    target,
                    target_label,
                    block_size,
                    epsilon,
                    mask_target,
                )
            naive_seconds = time.perf_counter() - t
            naive_peak_mb = mem.peak_mb
            naive_global = metrics(serial_state.ic, naive_state.ic, graph.valid_flat)
            naive_boundary = metrics(
                serial_state.ic,
                naive_state.ic,
                graph.valid_flat & boundary_mask,
            )
            naive_unreachable = int(
                np.count_nonzero(graph.valid_flat & ~naive_state.reachable)
            )

        block_rows.append(
            {
                "block_size": block_size,
                "cross_block_edges": transfer_report["cross_block_edges"],
                "cross_edge_fraction": transfer_report["cross_block_edges"] / max(n_valid, 1),
                "up_boundary_state_records": transfer_report["up_boundary_state_records"],
                "up_boundary_receiving_pixels": transfer_report["up_boundary_receiving_pixels"],
                "down_boundary_state_records": transfer_report["down_boundary_state_records"],
                "down_boundary_receiving_pixels": transfer_report["down_boundary_receiving_pixels"],
                "estimated_up_state_bytes": transfer_report["estimated_up_state_bytes"],
                "estimated_down_state_bytes": transfer_report["estimated_down_state_bytes"],
                "state_transfer_seconds": transfer_report["state_seconds"],
                "state_transfer_peak_rss_mb": transfer_peak_mb,
                **{f"state_transfer_global_{k}": v for k, v in transfer_global.items()},
                **{f"state_transfer_boundary_{k}": v for k, v in transfer_boundary.items()},
                "naive_independent_seconds": naive_seconds,
                "naive_independent_peak_rss_mb": naive_peak_mb,
                **{f"naive_global_{k}": v for k, v in naive_global.items()},
                **{f"naive_boundary_{k}": v for k, v in naive_boundary.items()},
                "naive_unreachable_cells": naive_unreachable,
            }
        )

    save_outputs(out_dir, selected_output_state, grid, target, graph)
    pd.DataFrame(performance_rows).to_csv(
        out_dir / "thread_and_method_performance.csv", index=False, encoding="utf-8-sig"
    )
    pd.DataFrame(block_rows).to_csv(
        out_dir / "block_boundary_experiment.csv", index=False, encoding="utf-8-sig"
    )
    pd.DataFrame(timings).to_csv(
        out_dir / "stage_timing.csv", index=False, encoding="utf-8-sig"
    )

    summary = {
        "dem": dem_path,
        "shape": [graph.nrows, graph.ncols],
        "total_cells": n_cells,
        "valid_cells": n_valid,
        "valid_fraction": n_valid / max(n_cells, 1),
        "cell_size_m": [grid.xres, grid.yres],
        "cell_area_m2": grid.cell_area,
        "hydrological_fill_applied": bool(fill_setting),
        "weight_mode": weight_mode,
        "weight_source": weight_source,
        "weight_min_observed": float(np.nanmin(weight_2d)),
        "weight_max_observed": float(np.nanmax(weight_2d)),
        "target_source": target_source,
        "target_area_threshold_km2": target_threshold_km2 if not target_path else None,
        "target_cells": int(np.count_nonzero(target)),
        "topological_levels": int(graph.level_offsets.size - 1),
        "topologically_processed_cells": int(graph.order.size),
        "cycle_cells": int(np.count_nonzero(graph.cycle_mask)),
        "outlet_or_pit_cells": int(np.count_nonzero(graph.valid_flat & (graph.receiver < 0))),
        "reachable_cells": int(np.count_nonzero(selected_output_state.reachable)),
        "unreachable_cells": int(np.count_nonzero(graph.valid_flat & ~selected_output_state.reachable)),
        "memory_estimate": mem_est,
        "observed_serial_state_peak_rss_mb": serial_peak_mb,
        "parameters": par,
        "experiments": exp,
    }
    json_dump(out_dir / "run_summary.json", summary)

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"\n结果已写入: {out_dir}")


if __name__ == "__main__":
    main()
