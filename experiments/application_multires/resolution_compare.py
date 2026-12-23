from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.warp import reproject
from scipy import stats

from arcpy_preprocess import GridSpec, PreparedResolution


@dataclass(frozen=True)
class ComparisonResult:
    metrics_path: Path
    raster_paths: tuple[Path, ...]
    status_path: Path


def aggregate_to_reference_grid(
    source_path: Path,
    reference_grid: GridSpec,
    destination_path: Path,
    categorical_fraction: bool = False,
    output_mask: np.ndarray | None = None,
) -> Path:
    destination_path.parent.mkdir(parents=True, exist_ok=True)
    destination = np.full(
        (reference_grid.height, reference_grid.width), np.nan, dtype=np.float32
    )
    with rasterio.open(source_path) as source:
        source_array = source.read(1, masked=True).filled(np.nan).astype(np.float32)
        reproject(
            source=source_array,
            destination=destination,
            src_transform=source.transform,
            src_crs=source.crs,
            src_nodata=np.nan,
            dst_transform=reference_grid.transform,
            dst_crs=reference_grid.crs_wkt,
            dst_nodata=np.nan,
            resampling=Resampling.average,
        )
    if categorical_fraction:
        destination = np.clip(destination, 0.0, 1.0)
    if output_mask is not None:
        mask = np.asarray(output_mask, dtype=bool)
        if mask.shape != destination.shape:
            raise ValueError("output_mask 与参考网格形状不一致。")
        destination[~mask] = np.nan
    output = destination.copy()
    output[~np.isfinite(output)] = -9999.0
    with rasterio.open(
        destination_path,
        "w",
        driver="GTiff",
        width=reference_grid.width,
        height=reference_grid.height,
        count=1,
        dtype="float32",
        crs=reference_grid.crs_wkt,
        transform=reference_grid.transform,
        nodata=-9999.0,
        compress="deflate",
        BIGTIFF="IF_SAFER",
    ) as target:
        target.write(output, 1)
    return destination_path


def common_mask_or_raise(
    arrays: dict[str, np.ndarray],
    reference_valid: np.ndarray,
    *,
    minimum_fraction: float,
) -> tuple[np.ndarray, float]:
    valid = np.asarray(reference_valid, dtype=bool).copy()
    for array in arrays.values():
        if np.asarray(array).shape != valid.shape:
            raise ValueError("共同比较数组形状不一致。")
        valid &= np.isfinite(array)
    reference_count = int(np.count_nonzero(reference_valid))
    fraction = int(np.count_nonzero(valid)) / max(reference_count, 1)
    if fraction < minimum_fraction:
        raise ValueError(
            "共同比较区域不足："
            f"observed={fraction:.6f}, required={minimum_fraction:.6f}"
        )
    return valid, fraction


def compute_pair_metrics(
    reference: np.ndarray,
    candidate: np.ndarray,
    cell_area_m2: float,
    mask: np.ndarray | None = None,
) -> dict[str, float | int | str]:
    ref = np.asarray(reference, dtype=float)
    other = np.asarray(candidate, dtype=float)
    valid = np.isfinite(ref) & np.isfinite(other)
    if mask is not None:
        valid &= np.asarray(mask, dtype=bool)
    n_common = int(np.count_nonzero(valid))
    result: dict[str, float | int | str] = {
        "n_common": n_common,
        "common_area_km2": n_common * cell_area_m2 / 1_000_000.0,
    }
    if n_common == 0:
        result.update(
            {
                "spearman_rho": np.nan,
                "spearman_p": np.nan,
                "rmse": np.nan,
                "mae": np.nan,
                "bias": np.nan,
                "median_difference": np.nan,
                "metric_status": "no_common_finite_cells",
            }
        )
        for percentile in (5, 10, 25, 75, 90, 95):
            result[f"difference_p{percentile:02d}"] = np.nan
        return result

    difference = other[valid] - ref[valid]
    result.update(
        {
            "rmse": float(np.sqrt(np.mean(difference * difference))),
            "mae": float(np.mean(np.abs(difference))),
            "bias": float(np.mean(difference)),
            "median_difference": float(np.median(difference)),
        }
    )
    for percentile, value in zip(
        (5, 10, 25, 75, 90, 95), np.percentile(difference, [5, 10, 25, 75, 90, 95])
    ):
        result[f"difference_p{percentile:02d}"] = float(value)
    if n_common >= 3 and np.std(ref[valid]) > 0 and np.std(other[valid]) > 0:
        correlation = stats.spearmanr(ref[valid], other[valid])
        result["spearman_rho"] = float(correlation.statistic)
        result["spearman_p"] = float(correlation.pvalue)
        result["metric_status"] = "ok"
    else:
        result["spearman_rho"] = np.nan
        result["spearman_p"] = np.nan
        result["metric_status"] = "insufficient_or_constant_values"
    return result


def hotspot_metrics(
    reference_hotspot: np.ndarray,
    candidate_hotspot: np.ndarray,
    valid_mask: np.ndarray,
    *,
    cell_area_m2: float = 1.0,
) -> dict[str, float | int]:
    valid = np.asarray(valid_mask, dtype=bool)
    ref = np.asarray(reference_hotspot, dtype=bool) & valid
    candidate = np.asarray(candidate_hotspot, dtype=bool) & valid
    intersection = int(np.count_nonzero(ref & candidate))
    union = int(np.count_nonzero(ref | candidate))
    reference_count = int(np.count_nonzero(ref))
    scale = cell_area_m2 / 1_000_000.0
    return {
        "hotspot_intersection_cells": intersection,
        "hotspot_union_cells": union,
        "hotspot_reference_cells": reference_count,
        "hotspot_intersection_km2": intersection * scale,
        "hotspot_union_km2": union * scale,
        "hotspot_reference_km2": reference_count * scale,
        "jaccard": intersection / union if union else np.nan,
        "recall_vs_30m": intersection / reference_count if reference_count else np.nan,
    }


def _read_float(path: Path) -> np.ndarray:
    with rasterio.open(path) as source:
        return source.read(1, masked=True).filled(np.nan).astype(float)


def compare_resolutions(
    experiment_dir: Path,
    prepared_500m: PreparedResolution,
    scenario_ids: Iterable[str],
    common_area_min_fraction: float,
) -> ComparisonResult:
    output_root = experiment_dir / "common_grid"
    output_root.mkdir(parents=True, exist_ok=True)
    status_path = output_root / "comparison_status.json"
    reference_path = prepared_500m.reporting_mask_path or prepared_500m.dem_path
    with rasterio.open(reference_path) as source:
        if prepared_500m.reporting_mask_path is not None:
            reference_valid = source.read(1) == 1
        else:
            reference_valid = ~source.read(1, masked=True).mask
        if np.isscalar(reference_valid):
            reference_valid = np.full((source.height, source.width), bool(reference_valid))

    all_rows: list[dict[str, Any]] = []
    output_rasters: list[Path] = []
    status: dict[str, Any] = {"minimum_fraction": common_area_min_fraction, "scenarios": {}}
    for scenario_id in scenario_ids:
        scenario_root = output_root / scenario_id
        arrays: dict[str, np.ndarray] = {}
        hotspot_fractions: dict[str, np.ndarray] = {}
        for label in ("12.5m", "30m", "90m", "500m"):
            source_dir = experiment_dir / "resolutions" / label / "scenarios" / scenario_id
            ic_path = aggregate_to_reference_grid(
                source_dir / "ic.tif",
                prepared_500m.grid,
                scenario_root / f"{label}_ic_500m.tif",
                output_mask=reference_valid,
            )
            hotspot_path = aggregate_to_reference_grid(
                source_dir / "hotspot_top10.tif",
                prepared_500m.grid,
                scenario_root / f"{label}_hotspot_fraction_500m.tif",
                categorical_fraction=True,
                output_mask=reference_valid,
            )
            arrays[label] = _read_float(ic_path)
            hotspot_fractions[label] = _read_float(hotspot_path)
            output_rasters.extend([ic_path, hotspot_path])
        try:
            common, common_fraction = common_mask_or_raise(
                arrays,
                reference_valid,
                minimum_fraction=common_area_min_fraction,
            )
        except ValueError:
            common = np.asarray(reference_valid, dtype=bool).copy()
            for array in arrays.values():
                common &= np.isfinite(array)
            observed = int(np.count_nonzero(common)) / max(int(np.count_nonzero(reference_valid)), 1)
            status["scenarios"][scenario_id] = {
                "status": "failed_common_area",
                "observed_fraction": observed,
                "required_fraction": common_area_min_fraction,
            }
            status_path.write_text(json.dumps(status, ensure_ascii=False, indent=2), encoding="utf-8")
            raise
        status["scenarios"][scenario_id] = {
            "status": "ok",
            "observed_fraction": common_fraction,
            "required_fraction": common_area_min_fraction,
        }
        ref = arrays["30m"]
        ref_hot = hotspot_fractions["30m"] >= 0.5
        for label in ("12.5m", "90m", "500m"):
            metrics = compute_pair_metrics(
                ref,
                arrays[label],
                prepared_500m.grid.resolution_m**2,
                mask=common,
            )
            metrics["common_fraction"] = common_fraction
            metrics.update(
                hotspot_metrics(
                    ref_hot,
                    hotspot_fractions[label] >= 0.5,
                    common,
                    cell_area_m2=prepared_500m.grid.resolution_m**2,
                )
            )
            all_rows.append(
                {
                    "scenario": scenario_id,
                    "comparison": f"{label}_vs_30m",
                    **metrics,
                }
            )
    metrics_path = experiment_dir / "cross_resolution_metrics.csv"
    pd.DataFrame(all_rows).to_csv(metrics_path, index=False, encoding="utf-8-sig")
    status["status"] = "complete"
    status_path.write_text(json.dumps(status, ensure_ascii=False, indent=2), encoding="utf-8")
    return ComparisonResult(metrics_path, tuple(output_rasters), status_path)
