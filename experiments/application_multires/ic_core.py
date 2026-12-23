from __future__ import annotations

import json
import math
import os
import time
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import psutil
import rasterio
from numba import njit, prange, set_num_threads
from rasterio.enums import Resampling
from rasterio.warp import reproject
from scipy import ndimage


D8_OFFSETS = np.array([
    (-1, 0), (-1, 1), (0, 1), (1, 1),
    (1, 0), (1, -1), (0, -1), (-1, -1),
], dtype=np.int8)


@dataclass
class RasterGrid:
    array: np.ndarray
    valid: np.ndarray
    profile: dict[str, Any]
    xres: float
    yres: float
    cell_area: float


@dataclass
class GraphData:
    receiver: np.ndarray
    link_distance: np.ndarray
    order: np.ndarray
    level_offsets: np.ndarray
    valid_flat: np.ndarray
    cycle_mask: np.ndarray
    nrows: int
    ncols: int


@dataclass
class ICState:
    area: np.ndarray
    q_weight: np.ndarray
    q_slope: np.ndarray
    d_up: np.ndarray
    d_down: np.ndarray
    ic: np.ndarray
    target_id: np.ndarray
    reachable: np.ndarray


@dataclass
class StageTiming:
    stage: str
    seconds: float
    threads: int | None = None
    block_size: int | None = None
    method: str | None = None
    peak_rss_mb: float | None = None


def _rss_mb() -> float:
    return psutil.Process(os.getpid()).memory_info().rss / (1024.0 * 1024.0)


def _timer() -> tuple[float, float]:
    return time.perf_counter(), _rss_mb()


def _elapsed(start: tuple[float, float]) -> tuple[float, float]:
    t0, rss0 = start
    return time.perf_counter() - t0, max(rss0, _rss_mb())


class PeakMemorySampler:
    """Sample process RSS in a lightweight background thread."""

    def __init__(self, interval_seconds: float = 0.01):
        self.interval_seconds = interval_seconds
        self.peak_mb = _rss_mb()
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None

    def _sample(self) -> None:
        while not self._stop.wait(self.interval_seconds):
            self.peak_mb = max(self.peak_mb, _rss_mb())

    def __enter__(self):
        self._stop.clear()
        self.peak_mb = _rss_mb()
        self._thread = threading.Thread(target=self._sample, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, exc_type, exc, tb):
        self.peak_mb = max(self.peak_mb, _rss_mb())
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=max(0.1, self.interval_seconds * 5))
        return False


def read_dem(path: str | Path) -> RasterGrid:
    path = Path(path)
    with rasterio.open(path) as src:
        arr = src.read(1).astype(np.float64)
        profile = src.profile.copy()
        nodata = src.nodata
        valid = np.isfinite(arr)
        if nodata is not None and np.isfinite(nodata):
            valid &= arr != nodata
        xres = abs(float(src.transform.a))
        yres = abs(float(src.transform.e))
        if xres <= 0 or yres <= 0:
            raise ValueError("DEM 像元分辨率无效。")
        if src.crs is None:
            raise ValueError("DEM 缺少坐标系。请定义适合研究区的米制投影坐标系。")
        if src.crs.is_geographic:
            raise ValueError(
                "DEM 当前为经纬度坐标系。IC 的面积和距离应在投影坐标系中计算，"
                "请先投影到适合研究区的米制坐标系。"
            )
        linear_units = (src.crs.linear_units or "").lower()
        if linear_units not in {"metre", "meter", "metres", "meters", "m"}:
            raise ValueError(
                f"DEM 投影单位为 {src.crs.linear_units!r}，程序按米计算面积和距离。"
                "请先转换为米制投影。"
            )
        if abs(float(src.transform.b)) > 1e-12 or abs(float(src.transform.d)) > 1e-12:
            raise ValueError("暂不支持带旋转项的栅格仿射变换，请先将 DEM 北向上重采样。")
        arr[~valid] = np.nan
    return RasterGrid(arr, valid, profile, xres, yres, xres * yres)


def read_aligned_raster(
    path: str | Path,
    dem_grid: RasterGrid,
    *,
    categorical: bool,
) -> np.ndarray:
    path = Path(path)
    dst = np.full(dem_grid.array.shape, np.nan, dtype=np.float64)
    with rasterio.open(path) as src:
        src_arr = src.read(1).astype(np.float64)
        src_nodata = src.nodata
        if src_nodata is not None and np.isfinite(src_nodata):
            src_arr[src_arr == src_nodata] = np.nan
        reproject(
            source=src_arr,
            destination=dst,
            src_transform=src.transform,
            src_crs=src.crs,
            dst_transform=dem_grid.profile["transform"],
            dst_crs=dem_grid.profile["crs"],
            src_nodata=np.nan,
            dst_nodata=np.nan,
            resampling=Resampling.nearest if categorical else Resampling.bilinear,
        )
    return dst


def fill_nodata_nearest(arr: np.ndarray, valid: np.ndarray) -> np.ndarray:
    if valid.all():
        return arr.copy()
    if not valid.any():
        raise ValueError("DEM 没有有效像元。")
    indices = ndimage.distance_transform_edt(~valid, return_distances=False, return_indices=True)
    out = arr[tuple(indices)].copy()
    return out


def horn_slope_tangent(
    dem: np.ndarray,
    valid: np.ndarray,
    xres: float,
    yres: float,
    slope_min: float = 0.005,
    slope_max: float = 10.0,
) -> np.ndarray:
    z = fill_nodata_nearest(dem, valid)
    kx = np.array([[-1, 0, 1], [-2, 0, 2], [-1, 0, 1]], dtype=np.float64) / (8.0 * xres)
    ky = np.array([[-1, -2, -1], [0, 0, 0], [1, 2, 1]], dtype=np.float64) / (8.0 * yres)
    dzdx = ndimage.convolve(z, kx, mode="nearest")
    dzdy = ndimage.convolve(z, ky, mode="nearest")
    slope = np.sqrt(dzdx * dzdx + dzdy * dzdy)
    slope = np.clip(slope, slope_min, slope_max)
    slope[~valid] = np.nan
    return slope.astype(np.float64)


def priority_flood_epsilon(dem: np.ndarray, valid: np.ndarray) -> np.ndarray:
    """Priority-Flood with epsilon increments. Suitable for moderate rasters.

    For very large DEMs, pre-fill depressions externally and disable this step.
    """
    import heapq

    nrows, ncols = dem.shape
    out = dem.copy()
    visited = np.zeros_like(valid, dtype=np.uint8)
    heap: list[tuple[float, int]] = []

    def push(r: int, c: int) -> None:
        if valid[r, c] and not visited[r, c]:
            visited[r, c] = 1
            heapq.heappush(heap, (float(out[r, c]), r * ncols + c))

    for c in range(ncols):
        push(0, c)
        push(nrows - 1, c)
    for r in range(1, nrows - 1):
        push(r, 0)
        push(r, ncols - 1)

    # Valid cells next to nodata are also drainage boundaries.
    invalid = ~valid
    if invalid.any():
        near_invalid = ndimage.binary_dilation(invalid, structure=np.ones((3, 3), dtype=bool)) & valid
        rr, cc = np.nonzero(near_invalid)
        for r, c in zip(rr.tolist(), cc.tolist()):
            push(r, c)

    while heap:
        elev, idx = heapq.heappop(heap)
        r, c = divmod(idx, ncols)
        for dr, dc in D8_OFFSETS:
            nr = r + int(dr)
            nc = c + int(dc)
            if nr < 0 or nr >= nrows or nc < 0 or nc >= ncols:
                continue
            if not valid[nr, nc] or visited[nr, nc]:
                continue
            visited[nr, nc] = 1
            nelev = float(out[nr, nc])
            if nelev <= elev:
                nelev = float(np.nextafter(elev, np.inf))
                out[nr, nc] = nelev
            heapq.heappush(heap, (nelev, nr * ncols + nc))

    out[~valid] = np.nan
    return out


def d8_receiver(
    dem: np.ndarray,
    valid: np.ndarray,
    xres: float,
    yres: float,
) -> tuple[np.ndarray, np.ndarray]:
    nrows, ncols = dem.shape
    best = np.zeros((nrows, ncols), dtype=np.float64)
    receiver = np.full((nrows, ncols), -1, dtype=np.int64)
    link_distance = np.full((nrows, ncols), np.nan, dtype=np.float64)
    index_grid = np.arange(nrows * ncols, dtype=np.int64).reshape(nrows, ncols)

    for dr, dc in D8_OFFSETS:
        dr_i, dc_i = int(dr), int(dc)
        if dr_i >= 0:
            src_r = slice(0, nrows - dr_i)
            dst_r = slice(dr_i, nrows)
        else:
            src_r = slice(-dr_i, nrows)
            dst_r = slice(0, nrows + dr_i)
        if dc_i >= 0:
            src_c = slice(0, ncols - dc_i)
            dst_c = slice(dc_i, ncols)
        else:
            src_c = slice(-dc_i, ncols)
            dst_c = slice(0, ncols + dc_i)

        src_valid = valid[src_r, src_c]
        dst_valid = valid[dst_r, dst_c]
        dist = math.hypot(dc_i * xres, dr_i * yres)
        drop = (dem[src_r, src_c] - dem[dst_r, dst_c]) / dist
        update = src_valid & dst_valid & (drop > best[src_r, src_c]) & (drop > 0)
        if not np.any(update):
            continue
        best_view = best[src_r, src_c]
        recv_view = receiver[src_r, src_c]
        dist_view = link_distance[src_r, src_c]
        target_idx = index_grid[dst_r, dst_c]
        best_view[update] = drop[update]
        recv_view[update] = target_idx[update]
        dist_view[update] = dist

    receiver[~valid] = -1
    link_distance[~valid] = np.nan
    return receiver.ravel(), link_distance.ravel()


@njit(cache=True)
def build_topological_layers(receiver: np.ndarray, valid: np.ndarray):
    n = receiver.size
    indegree = np.zeros(n, dtype=np.int16)
    valid_count = 0
    for i in range(n):
        if valid[i]:
            valid_count += 1
            r = receiver[i]
            if r >= 0 and valid[r]:
                indegree[r] += 1

    queue = np.empty(valid_count, dtype=np.int64)
    tail = 0
    for i in range(n):
        if valid[i] and indegree[i] == 0:
            queue[tail] = i
            tail += 1

    offsets = np.empty(valid_count + 1, dtype=np.int64)
    level = 0
    start = 0
    end = tail
    while start < end:
        offsets[level] = start
        for q in range(start, end):
            i = queue[q]
            r = receiver[i]
            if r >= 0 and valid[r]:
                indegree[r] -= 1
                if indegree[r] == 0:
                    queue[tail] = r
                    tail += 1
        start = end
        end = tail
        level += 1
    offsets[level] = tail
    cycle = np.zeros(n, dtype=np.uint8)
    if tail < valid_count:
        for i in range(n):
            if valid[i] and indegree[i] > 0:
                cycle[i] = 1
    return queue[:tail], offsets[: level + 1], cycle


@njit(cache=True)
def forward_accumulate_serial(
    receiver: np.ndarray,
    order: np.ndarray,
    valid: np.ndarray,
    weight: np.ndarray,
    slope: np.ndarray,
    cell_area: float,
):
    n = receiver.size
    area = np.zeros(n, dtype=np.float64)
    q_weight = np.zeros(n, dtype=np.float64)
    q_slope = np.zeros(n, dtype=np.float64)
    for i in range(n):
        if valid[i]:
            area[i] = cell_area
            q_weight[i] = weight[i] * cell_area
            q_slope[i] = slope[i] * cell_area
    for k in range(order.size):
        i = order[k]
        r = receiver[i]
        if r >= 0 and valid[r]:
            area[r] += area[i]
            q_weight[r] += q_weight[i]
            q_slope[r] += q_slope[i]
    return area, q_weight, q_slope


@njit(cache=True, parallel=True)
def forward_accumulate_parallel_colored(
    receiver: np.ndarray,
    order: np.ndarray,
    level_offsets: np.ndarray,
    valid: np.ndarray,
    weight: np.ndarray,
    slope: np.ndarray,
    cell_area: float,
    ncols: int,
):
    n = receiver.size
    area = np.zeros(n, dtype=np.float64)
    q_weight = np.zeros(n, dtype=np.float64)
    q_slope = np.zeros(n, dtype=np.float64)
    for i in prange(n):
        if valid[i]:
            area[i] = cell_area
            q_weight[i] = weight[i] * cell_area
            q_slope[i] = slope[i] * cell_area

    # 3x3 coloring ensures cells processed concurrently cannot share a D8 receiver.
    nlevels = level_offsets.size - 1
    for lev in range(nlevels):
        start = level_offsets[lev]
        end = level_offsets[lev + 1]
        for color in range(9):
            for pos in prange(start, end):
                i = order[pos]
                row = i // ncols
                col = i - row * ncols
                if (row % 3) * 3 + (col % 3) != color:
                    continue
                r = receiver[i]
                if r >= 0 and valid[r]:
                    area[r] += area[i]
                    q_weight[r] += q_weight[i]
                    q_slope[r] += q_slope[i]
    return area, q_weight, q_slope


@njit(cache=True)
def reverse_resistance_serial(
    receiver: np.ndarray,
    order: np.ndarray,
    valid: np.ndarray,
    target: np.ndarray,
    target_label: np.ndarray,
    link_distance: np.ndarray,
    weight: np.ndarray,
    slope: np.ndarray,
    epsilon: float,
):
    n = receiver.size
    d_down = np.empty(n, dtype=np.float64)
    target_id = np.zeros(n, dtype=np.int32)
    for i in range(n):
        d_down[i] = np.inf
        if target[i]:
            d_down[i] = 0.0
            target_id[i] = target_label[i]
    for pos in range(order.size - 1, -1, -1):
        i = order[pos]
        if target[i]:
            continue
        r = receiver[i]
        if r >= 0 and valid[r] and np.isfinite(d_down[r]):
            denom = weight[i] * slope[i]
            if denom < epsilon:
                denom = epsilon
            d_down[i] = link_distance[i] / denom + d_down[r]
            target_id[i] = target_id[r]
    return d_down, target_id


@njit(cache=True, parallel=True)
def reverse_resistance_parallel(
    receiver: np.ndarray,
    order: np.ndarray,
    level_offsets: np.ndarray,
    valid: np.ndarray,
    target: np.ndarray,
    target_label: np.ndarray,
    link_distance: np.ndarray,
    weight: np.ndarray,
    slope: np.ndarray,
    epsilon: float,
):
    n = receiver.size
    d_down = np.empty(n, dtype=np.float64)
    target_id = np.zeros(n, dtype=np.int32)
    for i in prange(n):
        d_down[i] = np.inf
        if target[i]:
            d_down[i] = 0.0
            target_id[i] = target_label[i]
    for lev in range(level_offsets.size - 2, -1, -1):
        start = level_offsets[lev]
        end = level_offsets[lev + 1]
        for pos in prange(start, end):
            i = order[pos]
            if target[i]:
                continue
            r = receiver[i]
            if r >= 0 and valid[r] and np.isfinite(d_down[r]):
                denom = weight[i] * slope[i]
                if denom < epsilon:
                    denom = epsilon
                d_down[i] = link_distance[i] / denom + d_down[r]
                target_id[i] = target_id[r]
    return d_down, target_id


@njit(cache=True)
def path_trace_resistance(
    receiver: np.ndarray,
    valid: np.ndarray,
    target: np.ndarray,
    target_label: np.ndarray,
    link_distance: np.ndarray,
    weight: np.ndarray,
    slope: np.ndarray,
    epsilon: float,
):
    n = receiver.size
    d_down = np.empty(n, dtype=np.float64)
    target_id = np.zeros(n, dtype=np.int32)
    for i in range(n):
        d_down[i] = np.inf
        if not valid[i]:
            continue
        if target[i]:
            d_down[i] = 0.0
            target_id[i] = target_label[i]
            continue
        total = 0.0
        cur = i
        steps = 0
        while True:
            if target[cur]:
                d_down[i] = total
                target_id[i] = target_label[cur]
                break
            r = receiver[cur]
            if r < 0 or not valid[r]:
                break
            denom = weight[cur] * slope[cur]
            if denom < epsilon:
                denom = epsilon
            total += link_distance[cur] / denom
            cur = r
            steps += 1
            if steps > n:
                break
    return d_down, target_id


@njit(cache=True)
def path_trace_resistance_selected(
    receiver: np.ndarray,
    valid: np.ndarray,
    target: np.ndarray,
    target_label: np.ndarray,
    link_distance: np.ndarray,
    weight: np.ndarray,
    slope: np.ndarray,
    epsilon: float,
    selected: np.ndarray,
):
    """Trace complete downstream paths only for selected cells.

    This is used when the full traditional path-tracing baseline would be
    prohibitively slow for a city-scale DEM.
    """
    m = selected.size
    d_down = np.full(m, np.inf, dtype=np.float64)
    target_id = np.zeros(m, dtype=np.int32)
    n = receiver.size
    for j in range(m):
        i = selected[j]
        if i < 0 or i >= n or not valid[i]:
            continue
        if target[i]:
            d_down[j] = 0.0
            target_id[j] = target_label[i]
            continue
        total = 0.0
        cur = i
        steps = 0
        while True:
            if target[cur]:
                d_down[j] = total
                target_id[j] = target_label[cur]
                break
            r = receiver[cur]
            if r < 0 or not valid[r]:
                break
            denom = weight[cur] * slope[cur]
            if denom < epsilon:
                denom = epsilon
            total += link_distance[cur] / denom
            cur = r
            steps += 1
            if steps > n:
                break
    return d_down, target_id


def make_graph(
    dem: np.ndarray,
    valid: np.ndarray,
    xres: float,
    yres: float,
) -> GraphData:
    receiver, link_distance = d8_receiver(dem, valid, xres, yres)
    order, level_offsets, cycle_u8 = build_topological_layers(receiver, valid.ravel())
    cycle_mask = cycle_u8.astype(bool)
    return GraphData(
        receiver=receiver,
        link_distance=link_distance,
        order=order,
        level_offsets=level_offsets,
        valid_flat=valid.ravel().copy(),
        cycle_mask=cycle_mask,
        nrows=dem.shape[0],
        ncols=dem.shape[1],
    )


def flow_accumulation_area(graph: GraphData, cell_area: float) -> np.ndarray:
    """Return contributing area in square metres for every graph cell."""
    if cell_area <= 0:
        raise ValueError("cell_area 必须大于 0。")
    unit = np.ones(graph.receiver.size, dtype=np.float64)
    area, _, _ = forward_accumulate_serial(
        graph.receiver,
        graph.order,
        graph.valid_flat,
        unit,
        unit,
        float(cell_area),
    )
    area[~graph.valid_flat] = np.nan
    return area


def prepare_weight(
    weight: np.ndarray | None,
    valid: np.ndarray,
    w_min: float,
    w_max: float,
) -> np.ndarray:
    if weight is None:
        out = np.ones(valid.shape, dtype=np.float64)
    else:
        out = np.asarray(weight, dtype=np.float64).copy()
        out[~np.isfinite(out)] = 1.0
    out = np.clip(out, w_min, w_max)
    out[~valid] = np.nan
    return out


def dem_roughness_weight(
    dem: np.ndarray,
    valid: np.ndarray,
    *,
    window_pixels: int = 5,
    lower_percentile: float = 2.0,
    upper_percentile: float = 98.0,
    weight_min: float = 0.001,
) -> tuple[np.ndarray, np.ndarray]:
    """Derive an exploratory IC weighting factor from DEM roughness.

    The DEM is first detrended with a moving mean. The local standard
    deviation of residual topography is used as a roughness index (RI).
    RI is percentile-normalized and converted to W = 1 - RI_norm, so rougher
    terrain has lower transfer weight. This option is most defensible for
    high-resolution bare-earth DTMs; for coarse DEMs use W=1 for algorithm
    tests or provide an externally justified weight raster.
    """
    if window_pixels < 3:
        raise ValueError("roughness_window_pixels 必须不小于 3。")
    if window_pixels % 2 == 0:
        window_pixels += 1
    z = fill_nodata_nearest(dem, valid)
    mean_z = ndimage.uniform_filter(z, size=window_pixels, mode="nearest")
    residual = z - mean_z
    mean_r = ndimage.uniform_filter(residual, size=window_pixels, mode="nearest")
    mean_r2 = ndimage.uniform_filter(residual * residual, size=window_pixels, mode="nearest")
    variance = np.maximum(mean_r2 - mean_r * mean_r, 0.0)
    ri = np.sqrt(variance)
    values = ri[valid & np.isfinite(ri)]
    if values.size == 0:
        raise ValueError("无法从 DEM 计算有效粗糙度。")
    lo = float(np.percentile(values, lower_percentile))
    hi = float(np.percentile(values, upper_percentile))
    if not np.isfinite(hi) or hi <= lo:
        norm = np.zeros_like(ri)
    else:
        norm = np.clip((ri - lo) / (hi - lo), 0.0, 1.0)
    weight = np.clip(1.0 - norm, weight_min, 1.0)
    ri[~valid] = np.nan
    weight[~valid] = np.nan
    return weight.astype(np.float64), ri.astype(np.float64)


def prepare_target(
    target_arr: np.ndarray | None,
    area: np.ndarray,
    valid: np.ndarray,
    threshold_km2: float,
) -> tuple[np.ndarray, np.ndarray]:
    valid_flat = valid.ravel()
    if target_arr is None:
        threshold_m2 = threshold_km2 * 1_000_000.0
        target = valid_flat & (area >= threshold_m2)
        label = np.where(target, 1, 0).astype(np.int32)
    else:
        raw = np.asarray(target_arr, dtype=np.float64).ravel()
        target = valid_flat & np.isfinite(raw) & (raw > 0)
        rounded = np.rint(np.nan_to_num(raw, nan=0.0)).astype(np.int64)
        label = np.where(target, np.maximum(rounded, 1), 0).astype(np.int32)
    if not np.any(target):
        raise ValueError(
            "目标区为空。请提供目标区栅格，或降低 target_area_threshold_km2。"
        )
    return target, label


def synthesize_ic(
    area: np.ndarray,
    q_weight: np.ndarray,
    q_slope: np.ndarray,
    d_down: np.ndarray,
    valid: np.ndarray,
    target: np.ndarray,
    epsilon: float,
    mask_target: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    d_up = np.full(area.shape, np.nan, dtype=np.float64)
    ic = np.full(area.shape, np.nan, dtype=np.float64)
    ok_area = valid & (area > 0)
    wbar = np.zeros_like(area)
    sbar = np.zeros_like(area)
    # 用 out= 消除布尔索引临时数组，降低峰值内存
    np.divide(q_weight, area, out=wbar, where=ok_area)
    np.divide(q_slope, area, out=sbar, where=ok_area)
    # d_up = wbar * sbar * sqrt(area)，in-place 复用 wbar/sbar
    np.multiply(wbar, sbar, out=wbar)
    np.sqrt(area, out=sbar)
    np.multiply(wbar, sbar, out=wbar)
    d_up[ok_area] = wbar[ok_area]
    reachable = ok_area & np.isfinite(d_down)
    if mask_target:
        reachable &= ~target
    positive = reachable & (d_up > 0)
    # ic = log10(d_up / max(d_down, eps))，in-place 复用
    np.maximum(d_down, epsilon, out=sbar)
    np.divide(d_up, sbar, out=wbar, where=positive)
    np.log10(wbar, out=ic, where=positive)
    return d_up, ic

def run_state(
    graph: GraphData,
    weight_flat: np.ndarray,
    slope_flat: np.ndarray,
    cell_area: float,
    target: np.ndarray,
    target_label: np.ndarray,
    *,
    threads: int,
    epsilon: float,
    parallel: bool,
    mask_target: bool,
) -> tuple[ICState, dict[str, float]]:
    set_num_threads(max(1, threads))
    timings: dict[str, float] = {}
    t = time.perf_counter()
    if parallel:
        area, qw, qs = forward_accumulate_parallel_colored(
            graph.receiver,
            graph.order,
            graph.level_offsets,
            graph.valid_flat,
            weight_flat,
            slope_flat,
            cell_area,
            graph.ncols,
        )
    else:
        area, qw, qs = forward_accumulate_serial(
            graph.receiver,
            graph.order,
            graph.valid_flat,
            weight_flat,
            slope_flat,
            cell_area,
        )
    timings["forward_seconds"] = time.perf_counter() - t

    t = time.perf_counter()
    if parallel:
        dd, tid = reverse_resistance_parallel(
            graph.receiver,
            graph.order,
            graph.level_offsets,
            graph.valid_flat,
            target,
            target_label,
            graph.link_distance,
            weight_flat,
            slope_flat,
            epsilon,
        )
    else:
        dd, tid = reverse_resistance_serial(
            graph.receiver,
            graph.order,
            graph.valid_flat,
            target,
            target_label,
            graph.link_distance,
            weight_flat,
            slope_flat,
            epsilon,
        )
    timings["reverse_seconds"] = time.perf_counter() - t

    t = time.perf_counter()
    dup, ic = synthesize_ic(
        area, qw, qs, dd, graph.valid_flat, target, epsilon, mask_target=mask_target
    )
    timings["synthesis_seconds"] = time.perf_counter() - t
    timings["state_seconds"] = sum(timings.values())
    state = ICState(
        area=area,
        q_weight=qw,
        q_slope=qs,
        d_up=dup,
        d_down=dd,
        ic=ic,
        target_id=tid,
        reachable=np.isfinite(dd) & graph.valid_flat,
    )
    return state, timings


def derive_block_ids(nrows: int, ncols: int, block_size: int) -> np.ndarray:
    rows = np.arange(nrows, dtype=np.int64)[:, None]
    cols = np.arange(ncols, dtype=np.int64)[None, :]
    nbc = math.ceil(ncols / block_size)
    return ((rows // block_size) * nbc + (cols // block_size)).ravel().astype(np.int32)

def cross_block_edges(graph: GraphData, block_size: int) -> np.ndarray:
    bid = derive_block_ids(graph.nrows, graph.ncols, block_size)
    src = np.arange(graph.receiver.size, dtype=np.int64)
    r = graph.receiver
    return graph.valid_flat & (r >= 0) & (bid[src] != bid[np.maximum(r, 0)])


def boundary_band_mask(nrows: int, ncols: int, block_size: int, width: int) -> np.ndarray:
    rr = np.arange(nrows)[:, None]
    cc = np.arange(ncols)[None, :]
    rmod = rr % block_size
    cmod = cc % block_size
    near_r = (rmod < width) | (rmod >= block_size - width)
    near_c = (cmod < width) | (cmod >= block_size - width)
    return (near_r | near_c).ravel()


def metrics(reference: np.ndarray, candidate: np.ndarray, mask: np.ndarray) -> dict[str, float | int]:
    m = mask & np.isfinite(reference) & np.isfinite(candidate)
    both_valid = int(np.count_nonzero(m))
    if both_valid == 0:
        return {
            "n_compared": 0,
            "mae": float("nan"),
            "rmse": float("nan"),
            "max_abs": float("nan"),
            "bias": float("nan"),
        }
    d = candidate[m] - reference[m]
    return {
        "n_compared": both_valid,
        "mae": float(np.mean(np.abs(d))),
        "rmse": float(np.sqrt(np.mean(d * d))),
        "max_abs": float(np.max(np.abs(d))),
        "bias": float(np.mean(d)),
    }


def naive_independent_blocks(
    graph: GraphData,
    weight_flat: np.ndarray,
    slope_flat: np.ndarray,
    cell_area: float,
    target: np.ndarray,
    target_label: np.ndarray,
    block_size: int,
    epsilon: float,
    mask_target: bool,
) -> ICState:
    cut_receiver = graph.receiver.copy()
    cross = cross_block_edges(graph, block_size)
    cut_receiver[cross] = -1
    cut_order, cut_offsets, cut_cycle = build_topological_layers(cut_receiver, graph.valid_flat)
    cut_graph = GraphData(
        receiver=cut_receiver,
        link_distance=graph.link_distance,
        order=cut_order,
        level_offsets=cut_offsets,
        valid_flat=graph.valid_flat,
        cycle_mask=cut_cycle.astype(bool),
        nrows=graph.nrows,
        ncols=graph.ncols,
    )
    state, _ = run_state(
        cut_graph,
        weight_flat,
        slope_flat,
        cell_area,
        target,
        target_label,
        threads=1,
        epsilon=epsilon,
        parallel=False,
        mask_target=mask_target,
    )
    return state


def block_state_transfer(
    graph: GraphData,
    weight_flat: np.ndarray,
    slope_flat: np.ndarray,
    cell_area: float,
    target: np.ndarray,
    target_label: np.ndarray,
    block_size: int,
    epsilon: float,
    mask_target: bool,
) -> tuple[ICState, dict[str, int | float]]:
    """Compute IC while explicitly passing states across rectangular blocks.

    Cross-block forward contributions are accumulated in a sparse inbox keyed by
    the receiving pixel (memory O(#cross-edges) instead of O(N)). Reverse states
    are copied from the downstream block to the upstream boundary pixel in
    reverse topological order.
    """
    n = graph.receiver.size
    bid = derive_block_ids(graph.nrows, graph.ncols, block_size)
    cross = cross_block_edges(graph, block_size)

    area = np.zeros(n, dtype=np.float64)
    q_weight = np.zeros(n, dtype=np.float64)
    q_slope = np.zeros(n, dtype=np.float64)
    area[graph.valid_flat] = cell_area
    q_weight[graph.valid_flat] = weight_flat[graph.valid_flat] * cell_area
    q_slope[graph.valid_flat] = slope_flat[graph.valid_flat] * cell_area

    # 稀疏 inbox：只存跨块边的接收像元
    cross_src = np.flatnonzero(cross)
    recv = graph.receiver[cross_src]
    inbox = {int(r): [0.0, 0.0, 0.0] for r in np.unique(recv)}

    t0 = time.perf_counter()
    for i in graph.order:
        r = graph.receiver[i]
        if i in inbox:
            a, qw, qs = inbox.pop(i)
            area[i] += a
            q_weight[i] += qw
            q_slope[i] += qs
        if r < 0 or not graph.valid_flat[r]:
            continue
        if bid[i] == bid[r]:
            area[r] += area[i]
            q_weight[r] += q_weight[i]
            q_slope[r] += q_slope[i]
        else:
            if r in inbox:
                inbox[r][0] += area[i]
                inbox[r][1] += q_weight[i]
                inbox[r][2] += q_slope[i]
            else:
                inbox[r] = [area[i], q_weight[i], q_slope[i]]
    forward_seconds = time.perf_counter() - t0

    d_down = np.full(n, np.inf, dtype=np.float64)
    target_id = np.zeros(n, dtype=np.int32)
    d_down[target] = 0.0
    target_id[target] = target_label[target]
    reverse_records = 0
    reverse_receivers = set()

    t0 = time.perf_counter()
    for pos in range(graph.order.size - 1, -1, -1):
        i = int(graph.order[pos])
        if target[i]:
            continue
        r = int(graph.receiver[i])
        if r < 0 or not graph.valid_flat[r] or not np.isfinite(d_down[r]):
            continue
        downstream_value = d_down[r]
        downstream_target = target_id[r]
        if bid[i] != bid[r]:
            downstream_value = float(d_down[r])
            downstream_target = int(target_id[r])
            reverse_records += 1
            reverse_receivers.add(i)
        denom = max(float(weight_flat[i] * slope_flat[i]), epsilon)
        d_down[i] = graph.link_distance[i] / denom + downstream_value
        target_id[i] = downstream_target
    reverse_seconds = time.perf_counter() - t0

    d_up, ic = synthesize_ic(
        area, q_weight, q_slope, d_down, graph.valid_flat, target, epsilon,
        mask_target=mask_target,
    )
    state = ICState(
        area=area,
        q_weight=q_weight,
        q_slope=q_slope,
        d_up=d_up,
        d_down=d_down,
        ic=ic,
        target_id=target_id,
        reachable=np.isfinite(d_down) & graph.valid_flat,
    )
    cross_count = int(np.count_nonzero(cross))
    report: dict[str, int | float] = {
        "cross_block_edges": cross_count,
        "up_boundary_state_records": cross_count,
        "up_boundary_receiving_pixels": int(len(np.unique(recv))),
        "down_boundary_state_records": int(reverse_records),
        "down_boundary_receiving_pixels": int(len(reverse_receivers)),
        "estimated_up_state_bytes": cross_count * 40,
        "estimated_down_state_bytes": int(reverse_records) * 24,
        "forward_seconds": forward_seconds,
        "reverse_seconds": reverse_seconds,
        "state_seconds": forward_seconds + reverse_seconds,
    }
    return state, report

def esri_d8_codes(graph: GraphData) -> np.ndarray:
    """Generate ESRI D8 direction codes (1,2,4,8,16,32,64,128).

    用一维索引差查表替代 divmod 行列分解，减少全图 int64 中间数组，
    降低大流域写栅格阶段的峰值内存。
    """
    codes = np.zeros(graph.receiver.size, dtype=np.uint8)
    ncols = int(graph.ncols)
    valid = graph.valid_flat & (graph.receiver >= 0)
    src = np.flatnonzero(valid)
    dst = graph.receiver[src]
    diff = dst - src
    lut = {
        1: 1, ncols + 1: 2, ncols: 4, ncols - 1: 8,
        -1: 16, -ncols - 1: 32, -ncols: 64, -ncols + 1: 128,
    }
    for d, code in lut.items():
        codes[src[diff == d]] = code
    return codes


def topology_layer_array(graph: GraphData) -> np.ndarray:
    layer = np.full(graph.receiver.size, -1, dtype=np.int32)
    for lev in range(graph.level_offsets.size - 1):
        a = int(graph.level_offsets[lev])
        b = int(graph.level_offsets[lev + 1])
        layer[graph.order[a:b]] = lev
    return layer


def write_raster(path: str | Path, arr_flat: np.ndarray, grid: RasterGrid, dtype: str = "float32") -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    arr = arr_flat.reshape(grid.array.shape)
    profile = grid.profile.copy()
    if dtype.startswith("float"):
        nodata = -9999.0
        out = arr.astype(dtype)
        out[~np.isfinite(out)] = nodata
    else:
        nodata = 0
        out = np.nan_to_num(arr, nan=0).astype(dtype)
    profile.pop("blockxsize", None)
    profile.pop("blockysize", None)
    profile.update(
        dtype=dtype,
        count=1,
        nodata=nodata,
        compress="deflate",
        tiled=True,
        blockxsize=256,
        blockysize=256,
        BIGTIFF="IF_SAFER",
    )
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(out, 1)


def save_outputs(
    out_dir: str | Path,
    state: ICState,
    grid: RasterGrid,
    target: np.ndarray,
    graph: GraphData,
    output_mask: np.ndarray | None = None,
) -> None:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    mask = graph.valid_flat if output_mask is None else np.asarray(output_mask, dtype=bool)
    if mask.shape != graph.valid_flat.shape:
        raise ValueError("output_mask 与流向图形状不一致。")

    def masked(values: np.ndarray) -> np.ndarray:
        result = np.asarray(values, dtype=np.float64).copy()
        result[~mask] = np.nan
        return result

    write_raster(out / "flow_accumulation_area_m2.tif", masked(state.area), grid)
    state.area = None
    write_raster(out / "d_up.tif", masked(state.d_up), grid)
    state.d_up = None
    write_raster(out / "d_down.tif", masked(state.d_down), grid)
    state.d_down = None
    write_raster(out / "ic.tif", masked(state.ic), grid)
    # state.ic 保留给场景汇总的分位数统计
    write_raster(out / "target_id.tif", masked(state.target_id), grid, dtype="int32")
    state.target_id = None
    write_raster(out / "flow_direction_d8_esri.tif", masked(esri_d8_codes(graph)), grid, dtype="uint8")
    write_raster(out / "topology_layer.tif", masked(topology_layer_array(graph)), grid, dtype="int32")
    diagnostics = np.zeros(graph.receiver.size, dtype=np.int16)
    diagnostics[graph.valid_flat & (graph.receiver < 0)] = 1  # outlet/pit
    diagnostics[graph.cycle_mask] = 2
    diagnostics[graph.valid_flat & ~state.reachable] = 3
    diagnostics[target] = 4
    write_raster(out / "diagnostic_code.tif", masked(diagnostics), grid, dtype="int16")


def warmup_numba() -> None:
    valid = np.ones(9, dtype=np.bool_)
    receiver = np.array([3, 4, 5, 6, 7, 8, -1, -1, -1], dtype=np.int64)
    dist = np.ones(9, dtype=np.float64)
    order, offsets, _ = build_topological_layers(receiver, valid)
    w = np.ones(9, dtype=np.float64)
    s = np.ones(9, dtype=np.float64)
    t = np.zeros(9, dtype=np.bool_)
    t[6:] = True
    lab = t.astype(np.int32)
    forward_accumulate_serial(receiver, order, valid, w, s, 1.0)
    forward_accumulate_parallel_colored(receiver, order, offsets, valid, w, s, 1.0, 3)
    reverse_resistance_serial(receiver, order, valid, t, lab, dist, w, s, 1e-6)
    reverse_resistance_parallel(receiver, order, offsets, valid, t, lab, dist, w, s, 1e-6)
    path_trace_resistance(receiver, valid, t, lab, dist, w, s, 1e-6)
    path_trace_resistance_selected(receiver, valid, t, lab, dist, w, s, 1e-6, np.array([0, 1], dtype=np.int64))


def estimate_memory_gb(n_cells: int) -> dict[str, float]:
    # Approximate peak for the current in-memory implementation.
    low = n_cells * 72 / (1024**3)
    high = n_cells * 112 / (1024**3)
    return {"estimated_low_gb": low, "estimated_high_gb": high}


def json_dump(path: str | Path, data: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2, allow_nan=True)
