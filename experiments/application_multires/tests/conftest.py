from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pytest
import rasterio
import yaml
from rasterio.transform import from_origin

from experiment_config import PreprocessConfig, RuntimeConfig
from experiment_config import ExperimentConfig, load_experiment_config
from landcover_weights import WeightBuildResult, build_weight_scenarios


REQUIRED_LABELS = ("12.5m", "30m", "90m", "500m")


def write_config(
    tmp_path: Path,
    *,
    dem_labels: tuple[str, ...] = REQUIRED_LABELS,
    duplicate_paths: bool = False,
    overrides: dict | None = None,
) -> Path:
    data_dir = tmp_path / "inputs"
    data_dir.mkdir(exist_ok=True)
    dems = {}
    for label in dem_labels:
        filename = "shared.tif" if duplicate_paths else f"dem_{label.replace('.', '_')}.tif"
        path = data_dir / filename
        path.touch(exist_ok=True)
        resolution = float(label.removesuffix("m"))
        dems[label] = {
            "path": str(path.relative_to(tmp_path)),
            "resolution_m": resolution,
            "source_crs": "EPSG:32649",
        }
    landcover = data_dir / "landcover.tif"
    landcover.touch()
    config = {
        "backend": "rasterio",
        "target_crs": None,
        "inputs": {
            "dems": dems,
            "landcover": {"path": str(landcover.relative_to(tmp_path)), "source_crs": "EPSG:32649"},
        },
        "output_dir": "results",
        "thresholds": {
            "fixed_km2": 5.0,
            "forced_candidates_km2": [1.0, 3.0, 5.0, 10.0],
            "log_candidate_count": 24,
            "min_segment_samples": 20,
            "t_abs_limit": 2.0,
        },
        "weights": {"overrides": overrides or {}},
        "experiments": {
            "threads": [1, 2],
            "block_sizes": [32],
            "performance_resolutions": ["12.5m", "30m"],
            "common_area_min_fraction": 0.75,
            "random_seed": 42,
            "continue_on_resolution_error": True,
        },
    }
    path = tmp_path / "config.yml"
    path.write_text(yaml.safe_dump(config, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


def output_hashes(root: Path) -> dict[str, str]:
    return {
        str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


def target_grid():
    from affine import Affine
    from arcpy_preprocess import GridSpec

    return GridSpec(
        crs_wkt="EPSG:32649",
        transform=Affine(30.0, 0.0, 500000.0, 0.0, -30.0, 4100000.0),
        width=4,
        height=4,
        resolution_m=30.0,
        bounds=(500000.0, 4099880.0, 500120.0, 4100000.0),
    )


@dataclass
class SyntheticPreparedInputs:
    dem: Path
    analysis_valid: np.ndarray
    preprocess_config: PreprocessConfig
    runtime_config: RuntimeConfig
    weight_result: WeightBuildResult
    shared_output_dir: Path


@pytest.fixture
def synthetic_prepared_inputs(tmp_path: Path) -> SyntheticPreparedInputs:
    size = 96
    rows, cols = np.mgrid[0:size, 0:size]
    dem = 1000.0 - rows * 2.0 + np.abs(cols - (size - 1) / 2.0) * 0.2
    dem_path = tmp_path / "dem.tif"
    with rasterio.open(
        dem_path,
        "w",
        driver="GTiff",
        width=size,
        height=size,
        count=1,
        dtype="float32",
        crs="EPSG:32649",
        transform=from_origin(500000.0, 4100000.0, 30.0, 30.0),
        nodata=-9999.0,
    ) as dst:
        dst.write(dem.astype(np.float32), 1)
    classes = np.ones((size, size), dtype=float)
    classes[-1, size // 2] = 5
    valid = np.ones((size, size), dtype=bool)
    weights = build_weight_scenarios(classes, valid)
    return SyntheticPreparedInputs(
        dem=dem_path,
        analysis_valid=weights.analysis_valid,
        preprocess_config=PreprocessConfig(cycle_tolerance_fraction=0.0),
        runtime_config=RuntimeConfig(),
        weight_result=weights,
        shared_output_dir=tmp_path / "shared",
    )


@pytest.fixture
def weight_result(synthetic_prepared_inputs: SyntheticPreparedInputs) -> WeightBuildResult:
    return synthetic_prepared_inputs.weight_result


@pytest.fixture
def runtime_config(synthetic_prepared_inputs: SyntheticPreparedInputs) -> RuntimeConfig:
    return synthetic_prepared_inputs.runtime_config


def scenario(scenario_id: str, threshold_km2: float, weight_scenario: str, **kwargs):
    from ic_scenario import ScenarioSpec

    return ScenarioSpec(scenario_id, threshold_km2, weight_scenario, **kwargs)


@pytest.fixture
def minimal_config(tmp_path: Path) -> ExperimentConfig:
    cfg_path = write_config(tmp_path)
    raw = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    raw["thresholds"]["log_candidate_count"] = 6
    raw["thresholds"]["min_segment_samples"] = 2
    raw["experiments"]["threads"] = [1]
    raw["experiments"]["block_sizes"] = [8]
    raw["experiments"]["performance_resolutions"] = []
    cfg_path.write_text(yaml.safe_dump(raw, allow_unicode=True, sort_keys=False), encoding="utf-8")

    for label, item in raw["inputs"]["dems"].items():
        resolution = float(item["resolution_m"])
        size = {12.5: 160, 30.0: 67, 90.0: 23, 500.0: 4}[resolution]
        rows, cols = np.mgrid[0:size, 0:size]
        dem = 500.0 - rows * 2.0 + np.abs(cols - (size - 1) / 2.0) * 0.1
        path = (tmp_path / item["path"]).resolve()
        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            width=size,
            height=size,
            count=1,
            dtype="float32",
            crs="EPSG:32649",
            transform=from_origin(500000.0, 4100000.0, resolution, resolution),
            nodata=-9999.0,
        ) as dst:
            dst.write(dem.astype(np.float32), 1)
    landcover_path = (tmp_path / raw["inputs"]["landcover"]["path"]).resolve()
    landcover = np.ones((67, 67), dtype=np.uint8)
    # A downstream water band keeps the fixed-threshold target non-empty while
    # preserving upstream cells for common-grid IC comparison.
    landcover[50:, :] = 5
    with rasterio.open(
        landcover_path,
        "w",
        driver="GTiff",
        width=67,
        height=67,
        count=1,
        dtype="uint8",
        crs="EPSG:32649",
        transform=from_origin(500000.0, 4100000.0, 30.0, 30.0),
        nodata=0,
    ) as dst:
        dst.write(landcover, 1)
    return load_experiment_config(cfg_path)


@pytest.fixture
def minimal_finished_output(minimal_config: ExperimentConfig) -> Path:
    from run_multires_experiment import run_experiment

    return run_experiment(minimal_config).output_dir
