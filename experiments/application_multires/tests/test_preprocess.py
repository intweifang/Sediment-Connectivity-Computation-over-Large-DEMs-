from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import rasterio
import fiona
import yaml
from affine import Affine
from rasterio.crs import CRS
from rasterio.transform import from_origin
from rasterio.warp import transform_bounds
from shapely.geometry import box, mapping

from arcpy_preprocess import (
    ArcPyBackend,
    GridSpec,
    RasterInfo,
    RasterioBackend,
    apply_study_area_masks,
    choose_target_crs,
    decide_crs_action,
    prepare_all_inputs,
    prepare_raster,
    select_backend,
)
from conftest import target_grid, write_config
from experiment_config import ManifestStore, load_experiment_config


def _write_tif(path: Path, array: np.ndarray, crs: str, transform: Affine, nodata=-9999.0) -> None:
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        width=array.shape[1],
        height=array.shape[0],
        count=1,
        dtype=str(array.dtype),
        crs=crs,
        transform=transform,
        nodata=nodata,
    ) as dst:
        dst.write(array, 1)


class FakeBackend:
    name = "fake"

    def __init__(self, crs_by_path: dict[str, str | None]):
        self.crs_by_path = crs_by_path

    def inspect(self, path: Path) -> RasterInfo:
        crs = self.crs_by_path.get(path.name)
        return RasterInfo(path, crs, bool(crs), "metre" if crs else None, Affine.identity(), 1, 1, (0, 0, 1, 1), None)

    def prepare_dem(self, *args, **kwargs):
        raise AssertionError("unknown CRS should fail before writing")

    align_landcover = prepare_dem


def test_same_projected_crs_uses_existing_grid():
    d = decide_crs_action("EPSG:32649", "EPSG:32649", None)
    assert d.action == "reuse_or_crop"


def test_geographic_crs_is_projected():
    d = decide_crs_action("EPSG:4326", "EPSG:32649", None)
    assert d.action == "project"


def test_unknown_crs_without_override_fails_before_output(tmp_path):
    backend = FakeBackend(crs_by_path={"dem.tif": None})
    with pytest.raises(ValueError, match="source_crs"):
        prepare_raster(Path("dem.tif"), tmp_path / "never.tif", target_grid(), None, "dem", backend)
    assert list(tmp_path.iterdir()) == []


def test_rasterio_backend_projects_geographic_dem(tmp_path):
    src = tmp_path / "geo.tif"
    arr = np.arange(16, dtype=np.float32).reshape(4, 4)
    transform = from_origin(110.0, 37.0, 0.01, 0.01)
    _write_tif(src, arr, "EPSG:4326", transform)
    left, bottom, right, top = transform_bounds("EPSG:4326", "EPSG:32649", *rasterio.open(src).bounds)
    grid = GridSpec(
        crs_wkt=CRS.from_epsg(32649).to_wkt(),
        transform=from_origin(left, top, 1000.0, 1000.0),
        width=max(1, int(np.ceil((right - left) / 1000.0))),
        height=max(1, int(np.ceil((top - bottom) / 1000.0))),
        resolution_m=1000.0,
        bounds=(left, top - max(1, int(np.ceil((top - bottom) / 1000.0))) * 1000.0,
                left + max(1, int(np.ceil((right - left) / 1000.0))) * 1000.0, top),
    )
    dst = tmp_path / "projected.tif"
    prepare_raster(src, dst, grid, None, "dem", RasterioBackend())
    with rasterio.open(dst) as out:
        assert out.crs.is_projected
        assert out.transform.b == 0 and out.transform.d == 0
        assert abs(out.transform.a) == 1000.0
        assert np.isfinite(out.read(1, masked=True).filled(np.nan)).any()


def test_auto_backend_falls_back_to_rasterio(monkeypatch):
    def missing(*args, **kwargs):
        raise ModuleNotFoundError("arcpy")

    monkeypatch.setattr("arcpy_preprocess.ArcPyBackend", missing)
    assert isinstance(select_backend("auto"), RasterioBackend)


def test_arcpy_unknown_override_defines_before_project(tmp_path):
    calls: list[tuple[str, tuple]] = []
    environments: list[dict] = []

    class Env:
        def __init__(self, **kwargs):
            self.kwargs = kwargs
        def __enter__(self):
            environments.append(self.kwargs)
            return self
        def __exit__(self, *args):
            return False

    management = SimpleNamespace(
        CopyRaster=lambda *a, **k: calls.append(("copy", a)),
        DefineProjection=lambda *a, **k: calls.append(("define", a)),
        ProjectRaster=lambda *a, **k: calls.append(("project", a)),
        Delete=lambda *a, **k: calls.append(("delete", a)),
    )

    class FakeSpatialReference:
        def __init__(self):
            self.wkt = None

        def loadFromString(self, text):
            self.wkt = text

    fake = SimpleNamespace(
        CheckExtension=lambda name: "Available",
        CheckOutExtension=lambda name: calls.append(("checkout", (name,))),
        EnvManager=Env,
        SpatialReference=FakeSpatialReference,
        management=management,
    )
    backend = ArcPyBackend(arcpy_module=fake)
    backend._inspect = lambda path: RasterInfo(path, None, False, None, Affine.identity(), 1, 1, (0, 0, 1, 1), None)
    source = Path("unknown.tif")
    backend.prepare_dem(source, tmp_path / "out.tif", target_grid(), "EPSG:4326")
    names = [name for name, _ in calls]
    assert names.index("copy") < names.index("define") < names.index("project")
    define_call = next(args for name, args in calls if name == "define")
    assert Path(define_call[0]) != source
    project_call = next(args for name, args in calls if name == "project")
    assert Path(project_call[1]) == tmp_path / "out.tif"
    assert Path(environments[0]["extent"]).name == "out.arcpy_snap.tif"
    assert environments[0]["outputCoordinateSystem"].wkt == target_grid().crs_wkt


def test_study_area_mask_persists_nodata_when_inputs_lack_metadata(tmp_path):
    grid = GridSpec(
        crs_wkt=CRS.from_epsg(32649).to_wkt(),
        transform=from_origin(0, 120, 30, 30),
        width=4,
        height=4,
        resolution_m=30.0,
        bounds=(0.0, 0.0, 120.0, 120.0),
    )
    dem_path = tmp_path / "dem_without_nodata.tif"
    land_path = tmp_path / "land_without_nodata.tif"
    report_path = tmp_path / "report.tif"
    _write_tif(dem_path, np.ones((4, 4), np.float32), "EPSG:32649", grid.transform, nodata=None)
    _write_tif(land_path, np.ones((4, 4), np.uint8), "EPSG:32649", grid.transform, nodata=None)
    apply_study_area_masks(
        dem_path,
        land_path,
        report_path,
        grid,
        mapping(box(30, 30, 90, 90)),
        mapping(box(30, 30, 90, 90)),
    )
    with rasterio.open(dem_path) as source:
        assert source.nodata == -9999.0
        assert np.count_nonzero(source.read(1, masked=True).mask) == 12
    with rasterio.open(land_path) as source:
        assert source.nodata == 0
        assert np.count_nonzero(source.read(1, masked=True).mask) == 12


def test_prepare_all_inputs_writes_root_audit(tmp_path):
    cfg_path = write_config(tmp_path)
    raw = load_experiment_config(cfg_path)
    for item in raw.dems.values():
        size = {12.5: 72, 30.0: 30, 90.0: 10, 500.0: 2}[item.resolution_m]
        _write_tif(item.path, np.ones((size, size), np.float32), "EPSG:32649", from_origin(500000, 4100000, item.resolution_m, item.resolution_m))
    _write_tif(raw.landcover.path, np.ones((30, 30), np.uint8), "EPSG:32649", from_origin(500000, 4100000, 30, 30), nodata=0)
    manifest = ManifestStore(raw.output_dir / "run_manifest.json")
    prepared = prepare_all_inputs(raw, manifest)
    assert set(prepared) == {"12.5m", "30m", "90m", "500m"}
    audit = pd.read_csv(raw.output_dir / "input_crs_audit.csv")
    assert len(audit) == 8
    assert set(audit["backend"]) == {"rasterio"}
    for value in prepared.values():
        assert value.dem_path.exists() and value.landcover_path.exists()


def test_study_area_vector_crs_overrides_differently_named_target(tmp_path):
    cfg_path = write_config(tmp_path)
    shp = tmp_path / "study_area.shp"
    schema = {"geometry": "Polygon", "properties": {"id": "int"}}
    with fiona.open(shp, "w", driver="ESRI Shapefile", crs="EPSG:32649", schema=schema) as sink:
        sink.write({"geometry": mapping(box(500000, 4099000, 501000, 4100000)), "properties": {"id": 1}})
    raw = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    raw["target_crs"] = "EPSG:3857"
    raw["study_area"] = {
        "path": str(shp),
        "use_vector_crs_as_target": True,
        "hydrology_buffer_m": 10000,
    }
    cfg_path.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    config = load_experiment_config(cfg_path)
    chosen = CRS.from_wkt(choose_target_crs(config, RasterioBackend()))
    assert chosen == CRS.from_epsg(32649)


def test_exact_reporting_mask_and_buffered_hydrology_mask_are_separate(tmp_path):
    grid = GridSpec(
        crs_wkt=CRS.from_epsg(32649).to_wkt(),
        transform=from_origin(0, 180, 30, 30),
        width=6,
        height=6,
        resolution_m=30.0,
        bounds=(0.0, 0.0, 180.0, 180.0),
    )
    dem_path = tmp_path / "dem.tif"
    landcover_path = tmp_path / "landcover.tif"
    report_path = tmp_path / "reporting_mask.tif"
    _write_tif(dem_path, np.ones((6, 6), np.float32), "EPSG:32649", grid.transform)
    _write_tif(
        landcover_path,
        np.ones((6, 6), np.uint8),
        "EPSG:32649",
        grid.transform,
        nodata=0,
    )
    exact = mapping(box(60, 60, 120, 120))
    buffered = mapping(box(30, 30, 150, 150))
    apply_study_area_masks(
        dem_path,
        landcover_path,
        report_path,
        grid,
        exact,
        buffered,
    )
    with rasterio.open(report_path) as source:
        reporting = source.read(1) == 1
    with rasterio.open(dem_path) as source:
        hydrology_valid = ~source.read(1, masked=True).mask
    with rasterio.open(landcover_path) as source:
        landcover_valid = source.read(1) != source.nodata
    assert np.count_nonzero(reporting) == 4
    assert np.count_nonzero(hydrology_valid) == 16
    np.testing.assert_array_equal(hydrology_valid, landcover_valid)
    assert np.all(hydrology_valid[reporting])


def test_requested_hydrology_buffer_must_be_fully_covered(tmp_path):
    cfg_path = write_config(tmp_path)
    raw = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    shp = tmp_path / "study_area.shp"
    schema = {"geometry": "Polygon", "properties": {"id": "int"}}
    with fiona.open(shp, "w", driver="ESRI Shapefile", crs="EPSG:32649", schema=schema) as sink:
        sink.write({"geometry": mapping(box(500500, 4098500, 501500, 4099500)), "properties": {"id": 1}})
    raw["study_area"] = {
        "path": str(shp),
        "use_vector_crs_as_target": True,
        "hydrology_buffer_m": 600,
    }
    cfg_path.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    config = load_experiment_config(cfg_path)
    for item in config.dems.values():
        size = {12.5: 160, 30.0: 67, 90.0: 23, 500.0: 4}[item.resolution_m]
        _write_tif(
            item.path,
            np.ones((size, size), np.float32),
            "EPSG:32649",
            from_origin(500000, 4100000, item.resolution_m, item.resolution_m),
        )
    _write_tif(
        config.landcover.path,
        np.ones((67, 67), np.uint8),
        "EPSG:32649",
        from_origin(500000, 4100000, 30, 30),
        nodata=0,
    )
    manifest = ManifestStore(config.output_dir / "run_manifest.json")
    with pytest.raises(ValueError, match="缓冲区.*完整覆盖"):
        prepare_all_inputs(config, manifest)
