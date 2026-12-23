from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np

from experiment_config import PreprocessConfig, RuntimeConfig
from ic_core import (
    GraphData,
    ICState,
    PeakMemorySampler,
    RasterGrid,
    block_state_transfer,
    esri_d8_codes,
    flow_accumulation_area,
    horn_slope_tangent,
    json_dump,
    make_graph,
    metrics,
    prepare_weight,
    priority_flood_epsilon,
    read_dem,
    run_state,
    save_outputs,
    topology_layer_array,
    write_raster,
)
from landcover_weights import WeightBuildResult, merge_water_target


@dataclass
class HydrologyContext:
    grid: RasterGrid
    dem_conditioned: np.ndarray
    slope: np.ndarray
    graph: GraphData
    accumulation_area_m2: np.ndarray
    valid: np.ndarray
    preparation_seconds: dict[str, float]
    backend: str = "rasterio"
    reporting_mask: np.ndarray | None = None


@dataclass(frozen=True)
class ScenarioSpec:
    scenario_id: str
    threshold_km2: float
    weight_scenario: Literal["constant", "low", "base", "high"]
    include_water_target: bool = True
    run_performance_matrix: bool = False
    run_block_validation: bool = False


@dataclass
class ScenarioResult:
    spec: ScenarioSpec
    state: ICState
    target: np.ndarray
    runtime_seconds: float
    peak_rss_mb: float
    summary: dict[str, Any]


def prepare_hydrology(
    dem_path: Path,
    analysis_valid: np.ndarray,
    config: PreprocessConfig,
    shared_output_dir: Path,
    reporting_mask: np.ndarray | None = None,
) -> HydrologyContext:
    total_start = time.perf_counter()
    timings: dict[str, float] = {}
    start = time.perf_counter()
    source_grid = read_dem(dem_path)
    analysis_mask = np.asarray(analysis_valid, dtype=bool)
    if analysis_mask.shape != source_grid.array.shape:
        raise ValueError("analysis_valid 与 DEM 形状不一致。")
    valid = source_grid.valid & analysis_mask
    if not np.any(valid):
        raise ValueError("冰雪和 NoData 掩膜处理后没有有效 DEM 像元。")
    array = source_grid.array.copy()
    array[~valid] = np.nan
    grid = RasterGrid(
        array=array,
        valid=valid,
        profile=source_grid.profile.copy(),
        xres=source_grid.xres,
        yres=source_grid.yres,
        cell_area=source_grid.cell_area,
    )
    timings["read_and_mask"] = time.perf_counter() - start

    start = time.perf_counter()
    conditioned = priority_flood_epsilon(grid.array, valid) if config.fill_depressions else grid.array.copy()
    conditioned[~valid] = np.nan
    timings["hydrological_conditioning"] = time.perf_counter() - start

    start = time.perf_counter()
    slope = horn_slope_tangent(
        conditioned,
        valid,
        grid.xres,
        grid.yres,
        slope_min=config.slope_min,
        slope_max=config.slope_max,
    )
    timings["slope"] = time.perf_counter() - start

    start = time.perf_counter()
    graph = make_graph(conditioned, valid, grid.xres, grid.yres)
    timings["flow_graph_and_topology"] = time.perf_counter() - start
    valid_count = int(np.count_nonzero(graph.valid_flat))
    cycle_count = int(np.count_nonzero(graph.cycle_mask))
    cycle_fraction = cycle_count / max(valid_count, 1)
    if cycle_fraction > config.cycle_tolerance_fraction:
        raise ValueError(
            f"水文图中的 cycle_fraction={cycle_fraction:.12g} 超过 "
            f"tolerance={config.cycle_tolerance_fraction:.12g}。"
        )

    start = time.perf_counter()
    accumulation = flow_accumulation_area(graph, grid.cell_area)
    timings["flow_accumulation"] = time.perf_counter() - start
    timings["total"] = time.perf_counter() - total_start

    shared_output_dir.mkdir(parents=True, exist_ok=True)
    write_raster(shared_output_dir / "dem_hydrologically_conditioned.tif", conditioned.ravel(), grid)
    write_raster(shared_output_dir / "slope_tangent.tif", slope.ravel(), grid)
    write_raster(shared_output_dir / "flow_accumulation_area_m2.tif", accumulation, grid)
    write_raster(
        shared_output_dir / "flow_direction_d8_esri.tif",
        esri_d8_codes(graph).astype(np.float64),
        grid,
        dtype="uint8",
    )
    write_raster(
        shared_output_dir / "topology_layer.tif",
        topology_layer_array(graph).astype(np.float64),
        grid,
        dtype="int32",
    )
    if reporting_mask is None:
        reporting = valid.copy()
    else:
        reporting = np.asarray(reporting_mask, dtype=bool)
        if reporting.shape != valid.shape:
            raise ValueError("reporting_mask 与 DEM 形状不一致。")
        reporting = reporting & valid
        if not np.any(reporting):
            raise ValueError("研究区精确掩膜内没有有效 DEM 像元。")
    return HydrologyContext(
        grid,
        conditioned,
        slope,
        graph,
        accumulation,
        valid,
        timings,
        reporting_mask=reporting,
    )


def validate_bidirectional_state(
    context: HydrologyContext,
    weight_flat: np.ndarray,
    target: np.ndarray,
    target_label: np.ndarray,
    reference_state: ICState,
    block_size: int,
    runtime: RuntimeConfig,
) -> dict[str, Any]:
    with PeakMemorySampler() as memory:
        transferred, report = block_state_transfer(
            context.graph,
            weight_flat,
            context.slope.ravel(),
            context.grid.cell_area,
            target,
            target_label,
            block_size,
            runtime.epsilon,
            runtime.mask_target_in_ic,
        )
    comparison = metrics(reference_state.ic, transferred.ic, context.graph.valid_flat)
    newly_unreachable = int(
        np.count_nonzero(
            context.graph.valid_flat & reference_state.reachable & ~transferred.reachable
        )
    )
    return {
        "block_size": int(block_size),
        **comparison,
        "new_unreachable_cells": newly_unreachable,
        "cross_block_edges": int(report["cross_block_edges"]),
        "up_boundary_state_records": int(report["up_boundary_state_records"]),
        "down_boundary_state_records": int(report["down_boundary_state_records"]),
        "estimated_up_state_bytes": int(report["estimated_up_state_bytes"]),
        "estimated_down_state_bytes": int(report["estimated_down_state_bytes"]),
        "state_seconds": float(report["state_seconds"]),
        "peak_rss_mb": float(memory.peak_mb),
    }


def _distribution(values: np.ndarray) -> dict[str, float]:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return {
            "ic_mean": np.nan,
            "ic_std": np.nan,
            "ic_median": np.nan,
            "ic_iqr": np.nan,
            "ic_p05": np.nan,
            "ic_p10": np.nan,
            "ic_p90": np.nan,
            "ic_p95": np.nan,
        }
    q05, q10, q25, q50, q75, q90, q95 = np.percentile(finite, [5, 10, 25, 50, 75, 90, 95])
    return {
        "ic_mean": float(np.mean(finite)),
        "ic_std": float(np.std(finite)),
        "ic_median": float(q50),
        "ic_iqr": float(q75 - q25),
        "ic_p05": float(q05),
        "ic_p10": float(q10),
        "ic_p90": float(q90),
        "ic_p95": float(q95),
    }


def run_ic_scenario(
    context: HydrologyContext,
    spec: ScenarioSpec,
    inputs: WeightBuildResult,
    output_dir: Path,
    runtime: RuntimeConfig,
    threads: tuple[int, ...],
    block_sizes: tuple[int, ...],
) -> ScenarioResult:
    start_total = time.perf_counter()
    if spec.threshold_km2 <= 0:
        raise ValueError("情景阈值必须大于 0 km²。")
    if spec.weight_scenario == "constant":
        source_weight = None
    else:
        if spec.weight_scenario not in inputs.weights:
            raise ValueError(f"缺少权重情景：{spec.weight_scenario}")
        source_weight = inputs.weights[spec.weight_scenario]
    weight_2d = prepare_weight(source_weight, context.valid, runtime.epsilon, 1.0)
    weight_flat = weight_2d.ravel()

    stream_target = context.valid.ravel() & (
        context.accumulation_area_m2 >= spec.threshold_km2 * 1_000_000.0
    )
    if spec.include_water_target:
        target_2d = merge_water_target(
            stream_target.reshape(context.valid.shape),
            inputs.water_mask,
            context.valid,
        )
        target = target_2d.ravel()
    else:
        target = stream_target
    if not np.any(target):
        raise ValueError(
            f"情景 {spec.scenario_id} 的目标区为空；请降低阈值 {spec.threshold_km2:g} km²。"
        )
    target_label = np.where(target, 1, 0).astype(np.int32)

    with PeakMemorySampler() as memory:
        serial_state, serial_timing = run_state(
            context.graph,
            weight_flat,
            context.slope.ravel(),
            context.grid.cell_area,
            target,
            target_label,
            threads=1,
            epsilon=runtime.epsilon,
            parallel=False,
            mask_target=runtime.mask_target_in_ic,
        )
        selected_state = serial_state
        # 立即释放 serial_state 的中间数组（只保留 ic 和 reachable 用于后续对比），
        # 避免并行计算期间 serial_state 全图数组叠加导致内存溢出
        serial_state.area = None
        serial_state.q_weight = None
        serial_state.q_slope = None
        serial_state.d_up = None
        serial_state.d_down = None
        serial_state.target_id = None
        thread_rows: list[dict[str, Any]] = []
        requested_threads = tuple(sorted({max(1, int(value)) for value in threads})) or (1,)
        run_threads = requested_threads if spec.run_performance_matrix else (max(requested_threads),)
        for thread_count in run_threads:
            parallel_state, timing = run_state(
                context.graph,
                weight_flat,
                context.slope.ravel(),
                context.grid.cell_area,
                target,
                target_label,
                threads=thread_count,
                epsilon=runtime.epsilon,
                parallel=True,
                mask_target=runtime.mask_target_in_ic,
            )
            comparison = metrics(serial_state.ic, parallel_state.ic, context.graph.valid_flat)
            thread_rows.append({"threads": thread_count, **timing, **comparison})
            if thread_count == max(run_threads):
                selected_state = parallel_state
            else:
                # 释放非最终线程的 state，避免下一个线程计算时内存叠加
                parallel_state = None
    peak_rss_mb = float(memory.peak_mb)

    # 释放 selected_state 用不到的中间数组（q_weight/q_slope 后续不再使用），
    # 降低 block 分块验证的峰值内存
    selected_state.q_weight = None
    selected_state.q_slope = None

    parallel_validation = metrics(serial_state.ic, selected_state.ic, context.graph.valid_flat)
    block_rows: list[dict[str, Any]] = []
    if spec.run_block_validation:
        for block_size in block_sizes:
            block_rows.append(
                validate_bidirectional_state(
                    context,
                    weight_flat,
                    target,
                    target_label,
                    serial_state,
                    int(block_size),
                    runtime,
                )
            )

    output_dir.mkdir(parents=True, exist_ok=True)
    reporting_flat = (
        context.graph.valid_flat
        if context.reporting_mask is None
        else context.graph.valid_flat & context.reporting_mask.ravel()
    )
    save_outputs(
        output_dir,
        selected_state,
        context.grid,
        target,
        context.graph,
        output_mask=reporting_flat,
    )
    target_output = target.astype(np.float64)
    target_output[~reporting_flat] = np.nan
    write_raster(
        output_dir / "target_used.tif",
        target_output,
        context.grid,
        dtype="uint8",
    )
    weight_output = weight_flat.copy()
    weight_output[~reporting_flat] = np.nan
    write_raster(output_dir / "weight_used.tif", weight_output, context.grid)
    finite_ic = np.isfinite(selected_state.ic) & ~target & reporting_flat
    hotspot = np.zeros(selected_state.ic.size, dtype=np.float64)
    if np.any(finite_ic):
        cutoff = float(np.percentile(selected_state.ic[finite_ic], 90))
        hotspot[finite_ic & (selected_state.ic >= cutoff)] = 1.0
    else:
        cutoff = np.nan
    hotspot[~reporting_flat] = np.nan
    write_raster(output_dir / "hotspot_top10.tif", hotspot, context.grid)

    valid_count = int(np.count_nonzero(reporting_flat))
    target_count = int(np.count_nonzero(target & reporting_flat))
    reachable_count = int(np.count_nonzero(selected_state.reachable & reporting_flat))
    total_seconds = time.perf_counter() - start_total
    summary: dict[str, Any] = {
        "scenario_id": spec.scenario_id,
        "threshold_km2": float(spec.threshold_km2),
        "threshold_equivalent_cells": float(
            spec.threshold_km2 * 1_000_000.0 / context.grid.cell_area
        ),
        "weight_scenario": spec.weight_scenario,
        "include_water_target": spec.include_water_target,
        "valid_cells": valid_count,
        "target_cells": target_count,
        "target_fraction": target_count / max(valid_count, 1),
        "reachable_cells": reachable_count,
        "reachable_fraction": reachable_count / max(valid_count, 1),
        "topological_levels": int(context.graph.level_offsets.size - 1),
        "core_seconds": float(serial_timing["state_seconds"]),
        "end_to_end_seconds": float(total_seconds),
        "peak_rss_mb": peak_rss_mb,
        "backend": context.backend,
        "hotspot_cutoff_p90": cutoff,
        "parallel_validation": parallel_validation,
        "thread_performance": thread_rows,
        "block_validation": block_rows,
        **_distribution(selected_state.ic[reporting_flat]),
    }
    json_dump(output_dir / "scenario_summary.json", summary)
    return ScenarioResult(spec, selected_state, target, total_seconds, peak_rss_mb, summary)
