from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

from arcpy_preprocess import GridSpec
from resolution_compare import (
    aggregate_to_reference_grid,
    common_mask_or_raise,
    compute_pair_metrics,
    hotspot_metrics,
)


def _write(path: Path, values: np.ndarray, transform) -> None:
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        width=values.shape[1],
        height=values.shape[0],
        count=1,
        dtype="float32",
        crs="EPSG:32649",
        transform=transform,
        nodata=-9999.0,
    ) as dst:
        dst.write(values.astype(np.float32), 1)


def test_pair_metrics_use_only_common_finite_cells():
    ref = np.array([1.0, 2.0, 3.0, np.nan])
    other = np.array([1.0, 4.0, 3.0, 99.0])
    metrics = compute_pair_metrics(ref, other, cell_area_m2=250_000.0)
    assert metrics["n_common"] == 3
    assert metrics["common_area_km2"] == 0.75
    assert metrics["bias"] == pytest.approx(2.0 / 3.0)
    assert metrics["rmse"] == pytest.approx(np.sqrt(4.0 / 3.0))


def test_hotspot_jaccard_and_recall():
    ref = np.array([True, True, False, False])
    other = np.array([True, False, True, False])
    metrics = hotspot_metrics(ref, other, np.ones(4, bool))
    assert metrics["jaccard"] == pytest.approx(1 / 3)
    assert metrics["recall_vs_30m"] == pytest.approx(1 / 2)


def test_common_area_guard_reports_observed_and_required():
    arrays = {
        "30m": np.array([1.0, np.nan, np.nan, np.nan]),
        "90m": np.array([1.0, 2.0, np.nan, np.nan]),
    }
    with pytest.raises(ValueError, match=r"observed=0.250000.*required=0.750000"):
        common_mask_or_raise(arrays, np.ones(4, bool), minimum_fraction=0.75)


def test_area_average_to_aligned_and_shifted_reference_grid(tmp_path):
    values = np.array(
        [[1, 1, 2, 2], [1, 1, 2, 2], [3, 3, 4, 4], [3, 3, 4, 4]],
        dtype=np.float32,
    )
    source = tmp_path / "source.tif"
    _write(source, values, from_origin(0, 1000, 250, 250))
    grid = GridSpec(
        crs_wkt="EPSG:32649",
        transform=from_origin(0, 1000, 500, 500),
        width=2,
        height=2,
        resolution_m=500.0,
        bounds=(0.0, 0.0, 1000.0, 1000.0),
    )
    aligned = aggregate_to_reference_grid(source, grid, tmp_path / "aligned.tif")
    with rasterio.open(aligned) as src:
        np.testing.assert_allclose(src.read(1), [[1, 2], [3, 4]])

    shifted_source = tmp_path / "shifted_source.tif"
    _write(shifted_source, values, from_origin(125, 875, 250, 250))
    shifted = aggregate_to_reference_grid(shifted_source, grid, tmp_path / "shifted.tif")
    with rasterio.open(shifted) as src:
        shifted_values = src.read(1, masked=True).filled(np.nan)
    assert not np.allclose(shifted_values, [[1, 2], [3, 4]], equal_nan=True)
    assert np.any((shifted_values > 1) & (shifted_values < 4))


def test_aggregated_output_is_masked_to_exact_reference_polygon(tmp_path):
    source = tmp_path / "source.tif"
    _write(source, np.ones((4, 4), dtype=np.float32), from_origin(0, 1000, 250, 250))
    grid = GridSpec(
        crs_wkt="EPSG:32649",
        transform=from_origin(0, 1000, 500, 500),
        width=2,
        height=2,
        resolution_m=500.0,
        bounds=(0.0, 0.0, 1000.0, 1000.0),
    )
    exact = np.array([[True, False], [False, False]])
    output = aggregate_to_reference_grid(
        source,
        grid,
        tmp_path / "masked.tif",
        output_mask=exact,
    )
    with rasterio.open(output) as dataset:
        mask = np.ma.getmaskarray(dataset.read(1, masked=True))
    np.testing.assert_array_equal(mask, ~exact)
