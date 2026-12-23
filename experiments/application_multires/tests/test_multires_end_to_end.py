from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import rasterio
import yaml
from rasterio.transform import from_origin

from experiment_config import load_experiment_config
from run_multires_experiment import run_experiment


def make_synthetic_multires_config(tmp_path: Path, *, backend: str = "rasterio") -> Path:
    input_dir = tmp_path / "inputs"
    input_dir.mkdir(parents=True, exist_ok=True)
    dems: dict[str, dict[str, object]] = {}
    for label, resolution, size in (
        ("12.5m", 12.5, 400),
        ("30m", 30.0, 167),
        ("90m", 90.0, 56),
        ("500m", 500.0, 10),
    ):
        x = (np.arange(size) + 0.5) * resolution
        y = 5000.0 - (np.arange(size) + 0.5) * resolution
        xx, yy = np.meshgrid(x, y)
        valley = 0.00008 * (xx - 2500.0) ** 2
        downstream = 0.02 * (5000.0 - yy)
        tributaries = 4.0 * np.sin(xx / 350.0) * np.cos(yy / 600.0)
        dem = 500.0 + valley + downstream + tributaries
        path = input_dir / f"dem_{label.replace('.', '_')}.tif"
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
        ) as target:
            target.write(dem.astype(np.float32), 1)
        dems[label] = {
            "path": str(path),
            "resolution_m": resolution,
            "source_crs": "EPSG:32649",
        }

    landcover = np.ones((167, 167), dtype=np.uint8)
    # Retain every YRCC code without turning whole vertical stripes into targets.
    for index, code in enumerate((2, 3, 4, 5, 7, 8)):
        row = 24 + (index // 3) * 22
        col = 24 + (index % 3) * 42
        landcover[row : row + 12, col : col + 12] = code
    landcover[0, :] = 5
    landcover[-1, :] = 5
    landcover[:, 0] = 5
    landcover[:, -1] = 5
    landcover[8:16, 8:16] = 6  # 64 / 27889 = 0.23%.
    landcover_path = input_dir / "yrcc_lplc_2022.tif"
    with rasterio.open(
        landcover_path,
        "w",
        driver="GTiff",
        width=167,
        height=167,
        count=1,
        dtype="uint8",
        crs="EPSG:32649",
        transform=from_origin(500000.0, 4100000.0, 30.0, 30.0),
        nodata=0,
    ) as target:
        target.write(landcover, 1)

    config = {
        "backend": backend,
        "target_crs": "EPSG:32649",
        "inputs": {
            "dems": dems,
            "landcover": {"path": str(landcover_path), "source_crs": "EPSG:32649"},
        },
        "output_dir": str(tmp_path / "results"),
        "thresholds": {
            "fixed_km2": 5.0,
            "forced_candidates_km2": [0.25, 0.5, 1.0, 2.0, 5.0, 10.0],
            "log_candidate_count": 6,
            "min_segment_samples": 2,
            "t_abs_limit": 2.0,
        },
        "experiments": {
            "threads": [1],
            "block_sizes": [32],
            "performance_resolutions": [],
            "common_area_min_fraction": 0.70,
            "random_seed": 42,
            "continue_on_resolution_error": False,
        },
    }
    path = tmp_path / "config.multires.yml"
    path.write_text(yaml.safe_dump(config, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return path


@pytest.mark.slow
def test_full_synthetic_experiment_writes_contract(tmp_path: Path):
    config_path = make_synthetic_multires_config(tmp_path)
    result = run_experiment(load_experiment_config(config_path))
    required_root_tables = {
        "threshold_candidates.csv",
        "threshold_selection_summary.csv",
        "resolution_experiment_summary.csv",
        "landcover_weight_summary.csv",
        "threshold_sensitivity_summary.csv",
        "cross_resolution_metrics.csv",
        "weight_mapping_used.csv",
        "input_crs_audit.csv",
        "run_manifest.json",
        "resolved_config.yml",
        "PAPER_METHODS_AND_REFERENCES.md",
    }
    for name in required_root_tables:
        assert (result.output_dir / name).exists(), name
    assert set(pd.read_csv(result.output_dir / "threshold_selection_summary.csv")["resolution"]) == {
        "12.5m",
        "30m",
        "90m",
        "500m",
    }
    metrics = pd.read_csv(result.output_dir / "cross_resolution_metrics.csv")
    assert set(metrics["comparison"]) == {
        "12.5m_vs_30m",
        "90m_vs_30m",
        "500m_vs_30m",
    }
    assert set(metrics["scenario"]) == {"fixed_5km2_w1", "adaptive_base"}
    assert len(list((result.output_dir / "figures").glob("*.png"))) == 6
    assert len(list((result.output_dir / "figures").glob("*.pdf"))) == 6
    manifest = json.loads((result.output_dir / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["status"] == "complete"
    assert not result.failed_resolutions
