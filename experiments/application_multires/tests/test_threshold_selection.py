from __future__ import annotations

import numpy as np
import pytest

from experiment_config import ThresholdConfig
from ic_core import GraphData
from threshold_selection import (
    ThresholdCandidate,
    choose_from_evaluated,
    evaluate_candidate,
    generate_candidates,
    piecewise_density_change_point,
    stream_segment_drops,
    stream_strahler_order,
)


def candidate(
    threshold: float,
    *,
    t: float = np.nan,
    n1: int = 0,
    nh: int = 0,
    density: float = np.nan,
) -> ThresholdCandidate:
    return ThresholdCandidate(
        resolution="30m",
        threshold_km2=threshold,
        equivalent_cells=threshold * 1_000_000 / 900,
        stream_cells=100,
        stream_length_km=density * 10 if np.isfinite(density) else np.nan,
        drainage_density_km_per_km2=density,
        order1_samples=n1,
        order1_mean_drop=10.0,
        high_order_samples=nh,
        high_order_mean_drop=10.0,
        t_statistic=t,
        p_value=0.1,
        passed=False,
        rejection_reason="",
    )


def test_strahler_order_on_y_network():
    receiver = np.array([2, 2, 3, 4, -1], dtype=np.int64)
    stream = np.ones(5, dtype=bool)
    topo = np.array([0, 1, 2, 3, 4], dtype=np.int64)
    order = stream_strahler_order(receiver, stream, topo)
    np.testing.assert_array_equal(order, [1, 1, 2, 2, 2])


def test_segment_drops_break_at_junction_and_order_change():
    receiver = np.array([2, 2, 3, 4, -1], dtype=np.int64)
    elevation = np.array([10.0, 12.0, 8.0, 5.0, 2.0])
    link = np.ones(5, dtype=float)
    segments = stream_segment_drops(
        receiver, np.ones(5, bool), np.array([0, 1, 2, 3, 4]), elevation, link
    )
    assert sorted((s.order, s.drop) for s in segments) == [(1, 2.0), (1, 4.0), (2, 6.0)]


def test_generate_candidates_uses_area_limits_and_forced_values():
    cfg = ThresholdConfig(log_candidate_count=4, forced_candidates_km2=(1.0, 3.0, 5.0, 10.0))
    values = generate_candidates(cell_area_m2=900.0, max_area_m2=100_000_000.0, config=cfg)
    assert values[0] == pytest.approx(0.1)
    assert values[-1] == pytest.approx(10.0)
    assert {1.0, 3.0, 5.0, 10.0} <= set(values)
    assert len(values) == len(set(values))


def test_selects_smallest_candidate_passing_welch_rule():
    rows = [
        candidate(1.0, t=3.1, n1=25, nh=25),
        candidate(3.0, t=1.7, n1=24, nh=22),
        candidate(5.0, t=0.5, n1=20, nh=20),
    ]
    result = choose_from_evaluated(rows, min_samples=20, t_abs_limit=2.0)
    assert result.threshold_km2 == 3.0
    assert result.selection_method == "constant_stream_drop"
    assert result.stability_upper_km2 == 5.0


def test_piecewise_change_point_finds_known_elbow():
    x = np.array([0.1, 0.2, 0.5, 1, 2, 5, 10, 20])
    density = np.array([10, 8, 5, 3, 1.8, 1.65, 1.58, 1.54])
    assert piecewise_density_change_point(x, density, min_side=2) == 2.0


def test_degenerate_candidates_use_labelled_fixed_fallback():
    rows = [candidate(1.0, density=np.nan), candidate(3.0, density=np.nan)]
    result = choose_from_evaluated(rows, min_samples=20, t_abs_limit=2.0)
    assert result.threshold_km2 == 5.0
    assert result.selection_method == "fallback_fixed_5km2"
    assert result.status == "insufficient_valid_candidates"


def test_six_density_points_use_change_point_when_t_rule_fails():
    thresholds = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
    density = [10, 8, 5, 3, 1.8, 1.65, 1.58, 1.54]
    rows = [candidate(x, t=4.0, n1=30, nh=30, density=y) for x, y in zip(thresholds, density)]
    result = choose_from_evaluated(rows, min_samples=20, t_abs_limit=2.0)
    assert result.threshold_km2 == 2.0
    assert result.selection_method == "piecewise_change_point"


def test_candidate_statistics_are_restricted_to_reporting_polygon():
    graph = GraphData(
        receiver=np.array([1, 2, 3, -1], dtype=np.int64),
        link_distance=np.array([1000.0, 1000.0, 1000.0, np.nan]),
        order=np.array([0, 1, 2, 3], dtype=np.int64),
        level_offsets=np.array([0, 1, 2, 3, 4], dtype=np.int64),
        valid_flat=np.ones(4, dtype=bool),
        cycle_mask=np.zeros(4, dtype=bool),
        nrows=1,
        ncols=4,
    )
    result = evaluate_candidate(
        "30m",
        graph,
        np.array([[4.0, 3.0, 2.0, 1.0]]),
        np.full(4, 2_000_000.0),
        1_000_000.0,
        1.0,
        min_samples=1,
        t_abs_limit=2.0,
        reporting_mask=np.array([[True, True, False, False]]),
    )
    assert result.stream_cells == 2
    assert result.stream_length_km == pytest.approx(1.0)
    assert result.drainage_density_km_per_km2 == pytest.approx(0.5)
