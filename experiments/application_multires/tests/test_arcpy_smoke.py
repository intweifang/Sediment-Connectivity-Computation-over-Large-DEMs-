from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import rasterio
import fiona
import yaml
from rasterio.crs import CRS
from rasterio.warp import transform_bounds
from rasterio.transform import from_origin
from shapely.geometry import box, mapping

arcpy = pytest.importorskip("arcpy")

from arcpy_preprocess import prepare_all_inputs
from experiment_config import ManifestStore, load_experiment_config


def _geographic_fixture(tmp_path: Path) -> Path:
    inputs = tmp_path / "geographic_inputs"
    inputs.mkdir()
    dems = {}
    for label, resolution in (("12.5m", 12.5), ("30m", 30.0), ("90m", 90.0), ("500m", 500.0)):
        path = inputs / f"dem_{label.replace('.', '_')}.tif"
        array = np.add.outer(np.arange(16), np.arange(16)).astype(np.float32)
        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            width=16,
            height=16,
            count=1,
            dtype="float32",
            crs="EPSG:4326",
            transform=from_origin(110.95, 35.05, 0.001, 0.001),
            nodata=-9999.0,
        ) as target:
            target.write(array, 1)
        dems[label] = {
            "path": str(path),
            "resolution_m": resolution,
            "source_crs": "EPSG:4326",
        }
    landcover_path = inputs / "landcover.tif"
    landcover = np.resize(np.arange(1, 9, dtype=np.uint8), (16, 16))
    with rasterio.open(
        landcover_path,
        "w",
        driver="GTiff",
        width=16,
        height=16,
        count=1,
        dtype="uint8",
        crs="EPSG:4326",
        transform=from_origin(110.95, 35.05, 0.001, 0.001),
        nodata=0,
    ) as target:
        target.write(landcover, 1)
    albers = CRS.from_proj4(
        "+proj=aea +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 "
        "+x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
    )
    left, bottom, right, top = transform_bounds(
        "EPSG:4326", albers, 110.95, 35.034, 110.966, 35.05, densify_pts=21
    )
    inset_x = (right - left) * 0.2
    inset_y = (top - bottom) * 0.2
    study_area = inputs / "loess_custom_albers.shp"
    with fiona.open(
        study_area,
        "w",
        driver="ESRI Shapefile",
        crs_wkt=albers.to_wkt(),
        schema={"geometry": "Polygon", "properties": {"id": "int"}},
    ) as sink:
        sink.write(
            {
                "geometry": mapping(
                    box(left + inset_x, bottom + inset_y, right - inset_x, top - inset_y)
                ),
                "properties": {"id": 1},
            }
        )
    config = {
        "backend": "arcpy",
        "target_crs": None,
        "study_area": {
            "path": str(study_area),
            "use_vector_crs_as_target": True,
            "hydrology_buffer_m": 0,
            "final_exact_clip": True,
        },
        "inputs": {
            "dems": dems,
            "landcover": {"path": str(landcover_path), "source_crs": "EPSG:4326"},
        },
        "output_dir": str(tmp_path / "results"),
    }
    path = tmp_path / "arcpy_config.yml"
    path.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")
    return path


@pytest.mark.arcpy
def test_arcpy_projects_dem_and_nearest_aligns_landcover(tmp_path: Path):
    config = load_experiment_config(_geographic_fixture(tmp_path))
    manifest = ManifestStore(tmp_path / "run_manifest.json")
    prepared = prepare_all_inputs(config, manifest)
    with rasterio.open(prepared["30m"].dem_path) as dem:
        assert dem.crs.is_projected
        assert "Albers" in dem.crs.to_wkt()
    with rasterio.open(prepared["30m"].landcover_path) as landcover_source:
        nodata = landcover_source.nodata
        values = set(np.unique(landcover_source.read(1)))
    if nodata is not None:
        values.discard(nodata)
    assert values <= set(range(1, 9))
