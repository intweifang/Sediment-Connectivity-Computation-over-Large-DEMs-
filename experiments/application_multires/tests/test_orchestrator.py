from __future__ import annotations

from dataclasses import replace
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import fiona
import rasterio
from shapely.geometry import box, mapping

import run_multires_experiment as orchestrator
from conftest import output_hashes
from experiment_config import StudyAreaConfig
from run_multires_experiment import (
    _read_threshold_candidates,
    build_scenario_matrix,
    run_experiment,
)


def test_scenario_matrix_is_complete_and_deduplicated():
    matrix = build_scenario_matrix(selected=3.0, lower=1.0, upper=5.0, fixed=5.0)
    ids = [s.scenario_id for s in matrix]
    assert ids[:6] == [
        "fixed_5km2_w1",
        "adaptive_w1",
        "fixed_5km2_base",
        "adaptive_base",
        "adaptive_low",
        "adaptive_high",
    ]
    assert len(ids) == len(set(ids))
    assert {
        s.threshold_km2 for s in matrix if s.scenario_id.startswith("sensitivity_")
    } == {1.0, 3.0, 5.0}
    assert all(
        s.weight_scenario == "base"
        for s in matrix
        if s.scenario_id.startswith("sensitivity_")
    )


def test_utc_timestamp_does_not_depend_on_datetime_name(tmp_path, monkeypatch):
    import datetime as datetime_module

    monkeypatch.setattr(orchestrator, "datetime", datetime_module, raising=False)
    manifest = orchestrator.ManifestStore(tmp_path / "run_manifest.json")
    orchestrator._record_step(manifest, "regression", "abc", [])
    timestamp = manifest.data["steps"]["regression"]["completed_at"]
    assert timestamp.endswith("Z")
    assert len(timestamp) == 20
    assert timestamp[4] == "-" and timestamp[10] == "T"


def test_minimal_run_writes_root_tables(minimal_config):
    result = run_experiment(minimal_config)
    expected = {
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
    }
    assert expected <= {path.name for path in result.output_dir.iterdir()}
    assert set(pd.read_csv(result.output_dir / "threshold_selection_summary.csv")["resolution"]) == {
        "12.5m", "30m", "90m", "500m"
    }
    assert not result.failed_resolutions
    metrics = pd.read_csv(result.output_dir / "cross_resolution_metrics.csv")
    assert set(metrics["comparison"]) == {
        "12.5m_vs_30m", "90m_vs_30m", "500m_vs_30m"
    }


def test_identical_rerun_skips_and_parameter_change_invalidates(
    minimal_config, monkeypatch
):
    first = run_experiment(minimal_config)
    hashes_before = output_hashes(first.output_dir)
    original = orchestrator.run_ic_scenario
    calls = []

    def counted(*args, **kwargs):
        calls.append(args[1].scenario_id)
        return original(*args, **kwargs)

    monkeypatch.setattr(orchestrator, "run_ic_scenario", counted)
    second = run_experiment(minimal_config)
    assert calls == []
    assert second.skipped_steps > 0
    assert output_hashes(first.output_dir) == hashes_before

    audit_path = first.output_dir / "input_crs_audit.csv"
    audit_path.unlink()
    run_experiment(minimal_config)
    assert audit_path.exists()
    assert calls == []

    changed = replace(
        minimal_config,
        thresholds=replace(minimal_config.thresholds, fixed_km2=6.0),
    )
    run_experiment(changed)
    assert calls


@pytest.mark.parametrize("continue_on_error", [True, False])
def test_resolution_failure_is_recorded_or_raised(
    minimal_config, monkeypatch, continue_on_error
):
    cfg = replace(minimal_config, continue_on_resolution_error=continue_on_error)
    original = orchestrator.run_resolution

    def fail_500(*args, **kwargs):
        prepared = args[1]
        if prepared.label == "500m":
            raise RuntimeError("synthetic 500m failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(orchestrator, "run_resolution", fail_500)
    if continue_on_error:
        result = run_experiment(cfg)
        assert result.failed_resolutions == ("500m",)
        rows = pd.read_csv(result.output_dir / "threshold_selection_summary.csv")
        assert set(rows["resolution"]) == {"12.5m", "30m", "90m"}
    else:
        with pytest.raises(RuntimeError, match="synthetic 500m failure"):
            run_experiment(cfg)


def test_empty_threshold_candidate_cache_loads_as_empty_list(tmp_path):
    cache = tmp_path / "threshold_candidates.csv"
    cache.write_text("", encoding="utf-8")
    assert _read_threshold_candidates(cache) == []


def test_cli_help_survives_non_chinese_windows_codepage():
    environment = os.environ.copy()
    environment["PYTHONIOENCODING"] = "cp1252"
    result = subprocess.run(
        [sys.executable, str(Path(orchestrator.__file__)), "--help"],
        capture_output=True,
        env=environment,
        check=False,
    )
    assert result.returncode == 0, result.stderr.decode("utf-8", errors="replace")


def test_study_area_drives_projection_buffer_and_final_exact_clip(minimal_config):
    shp = minimal_config.config_path.parent / "重点水土流失区.shp"
    schema = {"geometry": "Polygon", "properties": {"id": "int"}}
    exact_polygon = box(500500, 4098500, 501500, 4099500)
    with fiona.open(shp, "w", driver="ESRI Shapefile", crs="EPSG:32649", schema=schema) as sink:
        sink.write({"geometry": mapping(exact_polygon), "properties": {"id": 1}})
    config = replace(
        minimal_config,
        target_crs="EPSG:3857",
        common_area_min_fraction=0.5,
        study_area=StudyAreaConfig(
            path=shp,
            use_vector_crs_as_target=True,
            force_reproject=True,
            hydrology_buffer_m=250.0,
            final_exact_clip=True,
        ),
    )
    result = run_experiment(config)
    mask_path = result.output_dir / "preprocessed" / "30m" / "reporting_mask.tif"
    dem_path = result.output_dir / "preprocessed" / "30m" / "dem.tif"
    with rasterio.open(mask_path) as source:
        reporting = source.read(1) == 1
        assert source.crs == rasterio.crs.CRS.from_epsg(32649)
    with rasterio.open(dem_path) as source:
        hydrology_valid = ~source.read(1, masked=True).mask
    assert np.count_nonzero(hydrology_valid) > np.count_nonzero(reporting) > 0
    scenario_ic = (
        result.output_dir
        / "resolutions"
        / "30m"
        / "scenarios"
        / "adaptive_base"
        / "ic.tif"
    )
    with rasterio.open(scenario_ic) as source:
        output_mask = np.ma.getmaskarray(source.read(1, masked=True))
    assert np.all(output_mask[~reporting])
    audit = pd.read_csv(result.output_dir / "input_crs_audit.csv")
    assert "study_area" in set(audit["input_id"])
    assert "force_project" in set(audit["action"])


def test_dotted_study_area_sidecars_invalidate_run_fingerprint(minimal_config, tmp_path):
    shp = tmp_path / "study.area.shp"
    for suffix in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
        shp.with_suffix(suffix).write_bytes(suffix.encode("ascii"))
    config = replace(minimal_config, study_area=StudyAreaConfig(path=shp))
    first, first_hashes = orchestrator._run_fingerprint(config)
    shp.with_suffix(".dbf").write_bytes(b"changed")
    second, second_hashes = orchestrator._run_fingerprint(config)
    assert first != second
    assert first_hashes["study_area:.dbf"] != second_hashes["study_area:.dbf"]
