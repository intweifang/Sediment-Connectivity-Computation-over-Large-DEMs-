from __future__ import annotations

import json

import pytest
import yaml

from conftest import write_config
from experiment_config import ManifestStore, load_experiment_config, object_sha256


def test_load_config_resolves_four_required_dems(tmp_path):
    cfg_path = write_config(tmp_path, dem_labels=("12.5m", "30m", "90m", "500m"))
    cfg = load_experiment_config(cfg_path)
    assert set(cfg.dems) == {"12.5m", "30m", "90m", "500m"}
    assert cfg.dems["30m"].resolution_m == 30.0
    assert cfg.landcover.path.is_absolute()
    assert cfg.output_dir == (tmp_path / "results").resolve()


def test_load_config_rejects_missing_resolution(tmp_path):
    cfg_path = write_config(tmp_path, dem_labels=("12.5m", "30m", "90m"))
    with pytest.raises(ValueError, match="500m"):
        load_experiment_config(cfg_path)


def test_load_config_rejects_duplicate_dem_paths(tmp_path):
    cfg_path = write_config(tmp_path, duplicate_paths=True)
    with pytest.raises(ValueError, match="重复"):
        load_experiment_config(cfg_path)


def test_load_config_rejects_invalid_weight_override(tmp_path):
    cfg_path = write_config(tmp_path, overrides={"base": {9: 0.2}})
    with pytest.raises(ValueError, match="1..8"):
        load_experiment_config(cfg_path)


def test_manifest_reuses_only_identical_fingerprint(tmp_path):
    store = ManifestStore(tmp_path / "run_manifest.json")
    store.complete("preprocess:30m", "abc", {"raster": "dem.tif"})
    assert store.is_complete("preprocess:30m", "abc")
    assert not store.is_complete("preprocess:30m", "changed")
    payload = json.loads((tmp_path / "run_manifest.json").read_text(encoding="utf-8"))
    assert payload["steps"]["preprocess:30m"]["outputs"] == {"raster": "dem.tif"}


def test_object_hash_is_order_independent():
    assert object_sha256({"b": 2, "a": 1}) == object_sha256({"a": 1, "b": 2})


def test_study_area_configuration_is_resolved_and_validated(tmp_path):
    config_path = write_config(tmp_path)
    study_area = tmp_path / "重点水土流失区.shp"
    study_area.touch()
    raw = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    raw["study_area"] = {
        "path": str(study_area),
        "source_crs": None,
        "use_vector_crs_as_target": True,
        "force_reproject": True,
        "hydrology_buffer_m": 10000,
        "final_exact_clip": True,
    }
    config_path.write_text(
        yaml.safe_dump(raw, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    config = load_experiment_config(config_path)
    assert config.study_area is not None
    assert config.study_area.path == study_area.resolve()
    assert config.study_area.hydrology_buffer_m == 10000
    assert config.study_area.force_reproject


def test_study_area_rejects_negative_buffer(tmp_path):
    config_path = write_config(tmp_path)
    study_area = tmp_path / "aoi.shp"
    study_area.touch()
    raw = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    raw["study_area"] = {"path": str(study_area), "hydrology_buffer_m": -1}
    config_path.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    with pytest.raises(ValueError, match="hydrology_buffer_m"):
        load_experiment_config(config_path)
