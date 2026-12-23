from __future__ import annotations

import numpy as np
import pytest

from landcover_weights import (
    build_weight_scenarios,
    landcover_area_frame,
    merge_water_target,
    weight_mapping_frame,
)


def test_default_mapping_and_masks():
    classes = np.array([[1, 2, 3, 4], [5, 6, 7, 8]], dtype=float)
    result = build_weight_scenarios(classes, np.ones_like(classes, dtype=bool))
    np.testing.assert_allclose(
        result.weights["base"][[0, 0, 0, 0, 1, 1, 1, 1], [0, 1, 2, 3, 0, 1, 2, 3]],
        [0.327, 0.090, 0.085, 0.101, 1.0, np.nan, 1.0, 0.200],
        equal_nan=True,
    )
    assert result.water_mask[1, 0]
    assert not result.analysis_valid[1, 1]


@pytest.mark.parametrize("bad", [9.0, 2.5])
def test_unknown_or_fractional_class_reports_value_and_count(bad):
    classes = np.array([[1.0, bad, bad]])
    with pytest.raises(ValueError, match=rf"{bad}.*2"):
        build_weight_scenarios(classes, np.ones_like(classes, dtype=bool))


def test_minimum_weight_policy_and_override_are_applied():
    classes = np.array([[6.0, 8.0]])
    result = build_weight_scenarios(
        classes,
        np.ones_like(classes, dtype=bool),
        ice_policy="minimum_weight",
        ice_weight=0.002,
        mapping_overrides={"base": {8: 0.25}},
    )
    np.testing.assert_allclose(result.weights["base"], [[0.002, 0.25]])
    assert result.analysis_valid.all()


def test_merge_water_target_is_union_without_mutating_inputs():
    stream = np.array([[True, False], [False, False]])
    water = np.array([[False, True], [False, True]])
    valid = np.array([[True, True], [True, False]])
    before_stream = stream.copy()
    before_water = water.copy()
    merged = merge_water_target(stream, water, valid)
    np.testing.assert_array_equal(merged, [[True, True], [False, False]])
    np.testing.assert_array_equal(stream, before_stream)
    np.testing.assert_array_equal(water, before_water)


def test_mapping_and_area_frames_are_complete():
    mapping = weight_mapping_frame()
    assert mapping["code"].tolist() == list(range(1, 9))
    ice = mapping.loc[mapping["code"] == 6].iloc[0]
    assert np.isnan(ice["weight_base"])
    assert ice["default_treatment"] == "exclude"

    classes = np.array([[1, 1], [5, 6]], dtype=float)
    result = build_weight_scenarios(classes, np.ones_like(classes, dtype=bool))
    area = landcover_area_frame(result, cell_area_m2=100.0)
    assert area["cell_count"].sum() == 4
    assert area["area_km2"].sum() == pytest.approx(0.0004)
    assert area["area_fraction"].sum() == pytest.approx(1.0)
