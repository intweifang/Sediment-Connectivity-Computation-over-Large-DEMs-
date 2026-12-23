from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

import numpy as np
from scipy import stats

from experiment_config import ThresholdConfig
from ic_core import GraphData


@dataclass(frozen=True)
class StreamSegment:
    order: int
    start: int
    end: int
    drop: float
    length_m: float
    pixel_count: int


@dataclass(frozen=True)
class ThresholdCandidate:
    resolution: str
    threshold_km2: float
    equivalent_cells: float
    stream_cells: int
    stream_length_km: float
    drainage_density_km_per_km2: float
    order1_samples: int
    order1_mean_drop: float
    high_order_samples: int
    high_order_mean_drop: float
    t_statistic: float
    p_value: float
    passed: bool
    rejection_reason: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class ThresholdSelection:
    threshold_km2: float
    selection_method: str
    status: str
    stability_lower_km2: float | None = None
    stability_upper_km2: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def generate_candidates(
    cell_area_m2: float,
    max_area_m2: float,
    config: ThresholdConfig,
) -> list[float]:
    if cell_area_m2 <= 0 or max_area_m2 <= 0:
        return []
    lower = max(4.0 * cell_area_m2 / 1_000_000.0, 0.1)
    upper = min(0.10 * max_area_m2 / 1_000_000.0, config.max_threshold_km2)
    if upper < lower:
        return []
    values = list(np.geomspace(lower, upper, config.log_candidate_count)) if upper > lower else [lower]
    values.extend(v for v in config.forced_candidates_km2 if lower <= v <= upper)
    values.sort()
    unique: list[float] = []
    for value in values:
        number = float(value)
        if not unique or not math_isclose(number, unique[-1], rtol=1e-10):
            unique.append(number)
    return unique


def math_isclose(a: float, b: float, *, rtol: float) -> bool:
    return abs(a - b) <= rtol * max(abs(a), abs(b), 1.0)


def _stream_donors(receiver: np.ndarray, stream_mask: np.ndarray) -> list[list[int]]:
    donors: list[list[int]] = [[] for _ in range(receiver.size)]
    for index in np.flatnonzero(stream_mask):
        target = int(receiver[index])
        if target >= 0 and stream_mask[target]:
            donors[target].append(int(index))
    return donors


def stream_strahler_order(
    receiver: np.ndarray,
    stream_mask: np.ndarray,
    topological_order: np.ndarray,
) -> np.ndarray:
    receiver = np.asarray(receiver, dtype=np.int64)
    stream = np.asarray(stream_mask, dtype=bool)
    order = np.zeros(receiver.size, dtype=np.int16)
    donors = _stream_donors(receiver, stream)
    for index_raw in np.asarray(topological_order, dtype=np.int64):
        index = int(index_raw)
        if not stream[index]:
            continue
        donor_orders = [int(order[d]) for d in donors[index] if order[d] > 0]
        if not donor_orders:
            order[index] = 1
            continue
        maximum = max(donor_orders)
        order[index] = maximum + 1 if donor_orders.count(maximum) >= 2 else maximum
    return order


def stream_segment_drops(
    receiver: np.ndarray,
    stream_mask: np.ndarray,
    topological_order: np.ndarray,
    elevation: np.ndarray,
    link_distance: np.ndarray | None = None,
) -> list[StreamSegment]:
    receiver = np.asarray(receiver, dtype=np.int64)
    stream = np.asarray(stream_mask, dtype=bool)
    z = np.asarray(elevation, dtype=np.float64).ravel()
    if link_distance is None:
        distances = np.ones(receiver.size, dtype=np.float64)
    else:
        distances = np.asarray(link_distance, dtype=np.float64)
    orders = stream_strahler_order(receiver, stream, topological_order)
    donors = _stream_donors(receiver, stream)
    starts = [int(i) for i in topological_order if stream[i] and len(donors[int(i)]) != 1]
    segments: list[StreamSegment] = []
    for start in starts:
        segment_order = int(orders[start])
        current = start
        length = 0.0
        pixels = 1
        while True:
            target = int(receiver[current])
            if target < 0 or not stream[target]:
                break
            if np.isfinite(distances[current]):
                length += float(distances[current])
            current = target
            pixels += 1
            if int(orders[current]) != segment_order:
                break
            if len(donors[current]) > 1:
                break
        if current == start:
            continue
        drop = float(z[start] - z[current])
        if np.isfinite(drop):
            segments.append(StreamSegment(segment_order, start, current, drop, length, pixels))
    return segments


def evaluate_candidate(
    resolution: str,
    graph: GraphData,
    conditioned_dem: np.ndarray,
    accumulation_area_m2: np.ndarray,
    cell_area_m2: float,
    threshold_km2: float,
    *,
    min_samples: int,
    t_abs_limit: float,
    reporting_mask: np.ndarray | None = None,
) -> ThresholdCandidate:
    area = np.asarray(accumulation_area_m2, dtype=np.float64).ravel()
    analysis_mask = graph.valid_flat.copy()
    if reporting_mask is not None:
        report = np.asarray(reporting_mask, dtype=bool).ravel()
        if report.shape != analysis_mask.shape:
            raise ValueError("reporting_mask 与流向图形状不一致。")
        analysis_mask &= report
    stream = analysis_mask & np.isfinite(area) & (area >= threshold_km2 * 1_000_000.0)
    stream_cells = int(np.count_nonzero(stream))
    edge_mask = stream & (graph.receiver >= 0)
    receiver_safe = np.maximum(graph.receiver, 0)
    edge_mask &= stream[receiver_safe]
    stream_length_km = float(np.nansum(graph.link_distance[edge_mask]) / 1000.0)
    study_area_km2 = float(np.count_nonzero(analysis_mask) * cell_area_m2 / 1_000_000.0)
    density = stream_length_km / study_area_km2 if study_area_km2 > 0 else np.nan

    segments = stream_segment_drops(
        graph.receiver,
        stream,
        graph.order,
        np.asarray(conditioned_dem).ravel(),
        graph.link_distance,
    )
    order1 = np.asarray([s.drop for s in segments if s.order == 1 and np.isfinite(s.drop)], dtype=float)
    high = np.asarray([s.drop for s in segments if s.order >= 2 and np.isfinite(s.drop)], dtype=float)
    t_value = np.nan
    p_value = np.nan
    if order1.size >= 2 and high.size >= 2:
        test = stats.ttest_ind(order1, high, equal_var=False, nan_policy="omit")
        t_value = float(test.statistic)
        p_value = float(test.pvalue)

    passed = bool(
        order1.size >= min_samples
        and high.size >= min_samples
        and np.isfinite(t_value)
        and abs(t_value) < t_abs_limit
    )
    if stream_cells == 0:
        reason = "empty_stream"
    elif order1.size < min_samples or high.size < min_samples:
        reason = "insufficient_segment_samples"
    elif not np.isfinite(t_value):
        reason = "nonfinite_t_statistic"
    elif abs(t_value) >= t_abs_limit:
        reason = "t_statistic_outside_limit"
    else:
        reason = ""
    return ThresholdCandidate(
        resolution=resolution,
        threshold_km2=float(threshold_km2),
        equivalent_cells=float(threshold_km2 * 1_000_000.0 / cell_area_m2),
        stream_cells=stream_cells,
        stream_length_km=stream_length_km,
        drainage_density_km_per_km2=density,
        order1_samples=int(order1.size),
        order1_mean_drop=float(np.mean(order1)) if order1.size else np.nan,
        high_order_samples=int(high.size),
        high_order_mean_drop=float(np.mean(high)) if high.size else np.nan,
        t_statistic=t_value,
        p_value=p_value,
        passed=passed,
        rejection_reason=reason,
    )


def _line_sse(x: np.ndarray, y: np.ndarray) -> float:
    if x.size < 2:
        return np.inf
    coeff = np.polyfit(x, y, 1)
    residual = y - np.polyval(coeff, x)
    return float(np.sum(residual * residual))


def piecewise_density_change_point(
    thresholds_km2: np.ndarray,
    drainage_density: np.ndarray,
    *,
    min_side: int = 2,
) -> float | None:
    x_raw = np.asarray(thresholds_km2, dtype=float)
    y_raw = np.asarray(drainage_density, dtype=float)
    valid = np.isfinite(x_raw) & np.isfinite(y_raw) & (x_raw > 0) & (y_raw > 0)
    x_raw = x_raw[valid]
    y_raw = y_raw[valid]
    if x_raw.size < max(6, min_side * 2 + 1):
        return None
    sort_index = np.argsort(x_raw)
    x_raw = x_raw[sort_index]
    y_raw = y_raw[sort_index]
    x = np.log10(x_raw)
    y = np.log10(y_raw)
    best_index: int | None = None
    best_sse = np.inf
    for index in range(min_side, x.size - min_side):
        left_sse = _line_sse(x[: index + 1], y[: index + 1])
        right_sse = _line_sse(x[index:], y[index:])
        total = left_sse + right_sse
        if total < best_sse:
            best_sse = total
            best_index = index
    if best_index is None or best_index <= 0 or best_index >= x.size - 1:
        return None
    return float(x_raw[best_index])


def choose_from_evaluated(
    candidates: list[ThresholdCandidate],
    *,
    min_samples: int,
    t_abs_limit: float,
    fixed_fallback_km2: float = 5.0,
) -> ThresholdSelection:
    ordered = sorted(candidates, key=lambda row: row.threshold_km2)
    passes = [
        row.order1_samples >= min_samples
        and row.high_order_samples >= min_samples
        and np.isfinite(row.t_statistic)
        and abs(row.t_statistic) < t_abs_limit
        for row in ordered
    ]
    if any(passes):
        first = passes.index(True)
        upper = first
        while upper + 1 < len(passes) and passes[upper + 1]:
            upper += 1
        return ThresholdSelection(
            threshold_km2=ordered[first].threshold_km2,
            selection_method="constant_stream_drop",
            status="selected",
            stability_lower_km2=ordered[first].threshold_km2,
            stability_upper_km2=ordered[upper].threshold_km2,
        )

    thresholds = np.asarray([row.threshold_km2 for row in ordered], dtype=float)
    densities = np.asarray([row.drainage_density_km_per_km2 for row in ordered], dtype=float)
    change_point = piecewise_density_change_point(thresholds, densities, min_side=2)
    if change_point is not None:
        return ThresholdSelection(
            threshold_km2=change_point,
            selection_method="piecewise_change_point",
            status="constant_drop_not_met",
        )
    return ThresholdSelection(
        threshold_km2=float(fixed_fallback_km2),
        selection_method="fallback_fixed_5km2",
        status="insufficient_valid_candidates",
    )


def select_threshold(
    resolution: str,
    graph: GraphData,
    conditioned_dem: np.ndarray,
    accumulation_area_m2: np.ndarray,
    cell_area_m2: float,
    config: ThresholdConfig,
    reporting_mask: np.ndarray | None = None,
) -> tuple[ThresholdSelection, list[ThresholdCandidate]]:
    finite_area = np.asarray(accumulation_area_m2, dtype=float).ravel()
    if reporting_mask is not None:
        report = np.asarray(reporting_mask, dtype=bool).ravel()
        if report.shape != finite_area.shape:
            raise ValueError("reporting_mask 与汇流面积形状不一致。")
        finite_area = finite_area[report]
    max_area = float(np.nanmax(finite_area)) if np.isfinite(finite_area).any() else 0.0
    values = generate_candidates(cell_area_m2, max_area, config)
    candidates = [
        evaluate_candidate(
            resolution,
            graph,
            conditioned_dem,
            accumulation_area_m2,
            cell_area_m2,
            value,
            min_samples=config.min_segment_samples,
            t_abs_limit=config.t_abs_limit,
            reporting_mask=reporting_mask,
        )
        for value in values
    ]
    selection = choose_from_evaluated(
        candidates,
        min_samples=config.min_segment_samples,
        t_abs_limit=config.t_abs_limit,
        fixed_fallback_km2=config.fixed_km2,
    )
    return selection, candidates
