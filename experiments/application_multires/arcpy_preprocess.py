from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal, Protocol

import fiona
import numpy as np
import pandas as pd
import rasterio
from affine import Affine
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.features import geometry_mask
from rasterio.transform import array_bounds
from rasterio.warp import reproject, transform_bounds, transform_geom
from rasterio import windows
from rasterio.windows import Window
from shapely import make_valid
from shapely.geometry import mapping, shape
from shapely.ops import unary_union

from experiment_config import ExperimentConfig, ManifestStore


@dataclass(frozen=True)
class CRSDecision:
    source_crs: str | None
    defined_crs: str | None
    target_crs: str
    action: Literal["reuse_or_crop", "define_then_reuse", "project", "define_then_project"]


@dataclass(frozen=True)
class RasterInfo:
    path: Path
    crs_wkt: str | None
    crs_is_projected: bool
    linear_units: str | None
    transform: Affine
    width: int
    height: int
    bounds: tuple[float, float, float, float]
    nodata: float | int | None


@dataclass(frozen=True)
class GridSpec:
    crs_wkt: str
    transform: Affine
    width: int
    height: int
    resolution_m: float
    bounds: tuple[float, float, float, float]


@dataclass(frozen=True)
class PreparedResolution:
    label: str
    dem_path: Path
    landcover_path: Path
    grid: GridSpec
    backend: str
    reporting_mask_path: Path | None = None


@dataclass(frozen=True)
class StudyAreaGeometry:
    source_crs_wkt: str
    target_crs_wkt: str
    exact_geometry: dict[str, Any]
    buffered_geometry: dict[str, Any]
    exact_bounds: tuple[float, float, float, float]
    buffered_bounds: tuple[float, float, float, float]


class RasterBackend(Protocol):
    name: str

    def inspect(self, path: Path) -> RasterInfo: ...

    def prepare_dem(
        self,
        source: Path,
        destination: Path,
        grid: GridSpec,
        source_override: str | None,
    ) -> None: ...

    def align_landcover(
        self,
        source: Path,
        destination: Path,
        grid: GridSpec,
        source_override: str | None,
    ) -> None: ...


def _crs(value: str) -> CRS:
    try:
        return CRS.from_user_input(value)
    except Exception as exc:
        raise ValueError(f"无法解析坐标系：{value!r}") from exc


def decide_crs_action(
    source_crs: str | None,
    target_crs: str,
    source_override: str | None,
) -> CRSDecision:
    target = _crs(target_crs)
    if source_crs:
        source = _crs(source_crs)
        action: Literal["reuse_or_crop", "define_then_reuse", "project", "define_then_project"]
        action = "reuse_or_crop" if source == target else "project"
        return CRSDecision(source_crs, None, target.to_wkt(), action)
    if not source_override:
        raise ValueError("输入栅格空间参考为 Unknown；必须在配置中提供 source_crs。")
    defined = _crs(source_override)
    action = "define_then_reuse" if defined == target else "define_then_project"
    return CRSDecision(None, defined.to_wkt(), target.to_wkt(), action)


class RasterioBackend:
    name = "rasterio"

    def inspect(self, path: Path) -> RasterInfo:
        with rasterio.open(path) as src:
            crs_wkt = src.crs.to_wkt() if src.crs else None
            return RasterInfo(
                path=Path(path),
                crs_wkt=crs_wkt,
                crs_is_projected=bool(src.crs and src.crs.is_projected),
                linear_units=(src.crs.linear_units if src.crs else None),
                transform=src.transform,
                width=src.width,
                height=src.height,
                bounds=(src.bounds.left, src.bounds.bottom, src.bounds.right, src.bounds.top),
                nodata=src.nodata,
            )

    def _prepare(
        self,
        source: Path,
        destination: Path,
        grid: GridSpec,
        source_override: str | None,
        *,
        categorical: bool,
    ) -> None:
        destination.parent.mkdir(parents=True, exist_ok=True)
        if categorical:
            dtype = "int16"
            nodata = 0
            resampling = Resampling.nearest
        else:
            dtype = "float32"
            nodata = -9999.0
            resampling = Resampling.bilinear
        dst_crs = _crs(grid.crs_wkt)
        profile = {
            "driver": "GTiff",
            "height": grid.height,
            "width": grid.width,
            "count": 1,
            "dtype": dtype,
            "crs": dst_crs,
            "transform": grid.transform,
            "nodata": nodata,
            "compress": "deflate",
            "tiled": True,
            "BIGTIFF": "IF_SAFER",
        }
        block = 1024
        with rasterio.open(source) as src:
            src_crs = src.crs or (_crs(source_override) if source_override else None)
            if src_crs is None:
                raise ValueError("输入栅格空间参考为 Unknown；必须在配置中提供 source_crs。")
            with rasterio.open(destination, "w", **profile) as dst:
                for y_off in range(0, grid.height, block):
                    rows = min(block, grid.height - y_off)
                    for x_off in range(0, grid.width, block):
                        cols = min(block, grid.width - x_off)
                        dst_window = Window(x_off, y_off, cols, rows)
                        dst_bounds = windows.bounds(dst_window, grid.transform)
                        src_bounds = transform_bounds(dst_crs, src_crs, *dst_bounds, densify_pts=21)
                        src_window = windows.from_bounds(*src_bounds, transform=src.transform)
                        src_window = src_window.round_offsets().round_lengths()
                        src_window = src_window.intersection(Window(0, 0, src.width, src.height))
                        if src_window.width < 1 or src_window.height < 1:
                            continue
                        src_data = src.read(1, window=src_window)
                        dst_data = np.full((rows, cols), nodata, dtype=np.float32 if not categorical else np.int16)
                        reproject(
                            source=src_data,
                            destination=dst_data,
                            src_transform=src.window_transform(src_window),
                            src_crs=src_crs,
                            src_nodata=src.nodata,
                            dst_transform=windows.transform(dst_window, grid.transform),
                            dst_crs=dst_crs,
                            dst_nodata=nodata,
                            resampling=resampling,
                        )
                        dst.write(dst_data, 1, window=dst_window)

    def prepare_dem(self, source: Path, destination: Path, grid: GridSpec, source_override: str | None) -> None:
        self._prepare(source, destination, grid, source_override, categorical=False)

    def align_landcover(self, source: Path, destination: Path, grid: GridSpec, source_override: str | None) -> None:
        self._prepare(source, destination, grid, source_override, categorical=True)


class ArcPyBackend:
    name = "arcpy"

    def __init__(self, arcpy_module=None):
        if arcpy_module is None:
            import arcpy as arcpy_module  # type: ignore[import-not-found]
        self.arcpy = arcpy_module
        if self.arcpy.CheckExtension("Spatial") != "Available":
            raise RuntimeError("ArcGIS Spatial Analyst 扩展不可用。")
        self.arcpy.CheckOutExtension("Spatial")

    def _inspect(self, path: Path) -> RasterInfo:
        desc = self.arcpy.Describe(str(path))
        sr = getattr(desc, "spatialReference", None)
        name = getattr(sr, "name", "Unknown") if sr is not None else "Unknown"
        crs_wkt = None if name in {None, "", "Unknown"} else sr.exportToString()
        extent = desc.extent
        xres = float(desc.meanCellWidth)
        yres = float(desc.meanCellHeight)
        transform = Affine(xres, 0.0, float(extent.XMin), 0.0, -yres, float(extent.YMax))
        return RasterInfo(
            path=Path(path),
            crs_wkt=crs_wkt,
            crs_is_projected=bool(sr is not None and getattr(sr, "type", "") == "Projected"),
            linear_units=(getattr(sr, "linearUnitName", None) if sr is not None else None),
            transform=transform,
            width=int(desc.width),
            height=int(desc.height),
            bounds=(float(extent.XMin), float(extent.YMin), float(extent.XMax), float(extent.YMax)),
            nodata=None,
        )

    def inspect(self, path: Path) -> RasterInfo:
        return self._inspect(path)

    def _prepare(
        self,
        source: Path,
        destination: Path,
        grid: GridSpec,
        source_override: str | None,
        resampling: str,
    ) -> None:
        info = self.inspect(source)
        source_for_projection = source
        defined_copy: Path | None = None
        if info.crs_wkt is None:
            if not source_override:
                raise ValueError("输入栅格空间参考为 Unknown；必须在配置中提供 source_crs。")
            destination.parent.mkdir(parents=True, exist_ok=True)
            defined_copy = destination.with_name(destination.stem + ".arcpy_defined.tif")
            self.arcpy.management.CopyRaster(str(source), str(defined_copy))
            self.arcpy.management.DefineProjection(str(defined_copy), source_override)
            source_for_projection = defined_copy
        destination.parent.mkdir(parents=True, exist_ok=True)
        snap_raster = destination.with_name(destination.stem + ".arcpy_snap.tif")
        with rasterio.open(
            snap_raster,
            "w",
            driver="GTiff",
            width=grid.width,
            height=grid.height,
            count=1,
            dtype="uint8",
            crs=_crs(grid.crs_wkt),
            transform=grid.transform,
            nodata=0,
            compress="deflate",
        ) as snap:
            pass
        target_spatial_reference = self.arcpy.SpatialReference()
        target_spatial_reference.loadFromString(grid.crs_wkt)
        try:
            with self.arcpy.EnvManager(
                outputCoordinateSystem=target_spatial_reference,
                extent=str(snap_raster),
                cellSize=grid.resolution_m,
                snapRaster=str(snap_raster),
                overwriteOutput=True,
            ):
                self.arcpy.management.ProjectRaster(
                    str(source_for_projection),
                    str(destination),
                    target_spatial_reference,
                    resampling,
                    grid.resolution_m,
                )
        finally:
            for scratch in (snap_raster, defined_copy):
                if scratch is None:
                    continue
                try:
                    self.arcpy.management.Delete(str(scratch))
                except Exception:
                    if scratch.exists():
                        scratch.unlink()

    def prepare_dem(self, source: Path, destination: Path, grid: GridSpec, source_override: str | None) -> None:
        self._prepare(source, destination, grid, source_override, "BILINEAR")

    def align_landcover(self, source: Path, destination: Path, grid: GridSpec, source_override: str | None) -> None:
        self._prepare(source, destination, grid, source_override, "NEAREST")


def select_backend(name: str) -> RasterBackend:
    selected = str(name).strip().lower()
    if selected == "rasterio":
        return RasterioBackend()
    if selected == "arcpy":
        return ArcPyBackend()
    if selected == "auto":
        try:
            return ArcPyBackend()
        except (ImportError, ModuleNotFoundError, RuntimeError):
            return RasterioBackend()
    raise ValueError("backend 只能是 auto、arcpy 或 rasterio。")


def _study_area_source_crs(config: ExperimentConfig) -> str:
    if config.study_area is None:
        raise ValueError("未配置 study_area。")
    with fiona.open(config.study_area.path) as source:
        vector_crs = source.crs_wkt or (source.crs.to_wkt() if source.crs else None)
    value = vector_crs or config.study_area.source_crs
    if not value:
        raise ValueError("研究区 SHP 空间参考为 Unknown；必须配置 study_area.source_crs。")
    return _crs(value).to_wkt()


def choose_target_crs(config: ExperimentConfig, backend: RasterBackend) -> str:
    if config.study_area and config.study_area.use_vector_crs_as_target:
        target = _crs(_study_area_source_crs(config))
    elif config.target_crs:
        target = _crs(config.target_crs)
    else:
        item = config.dems["30m"]
        info = backend.inspect(item.path)
        source_value = info.crs_wkt or item.source_crs
        if not source_value:
            raise ValueError("30 m DEM 空间参考为 Unknown；必须配置 source_crs 或 target_crs。")
        target = _crs(source_value)
    if not target.is_projected:
        raise ValueError("目标坐标系必须是投影坐标系。")
    units = (target.linear_units or "").lower()
    if units not in {"metre", "meter", "metres", "meters", "m"}:
        raise ValueError(f"目标投影线性单位必须为米，当前为 {target.linear_units!r}。")
    return target.to_wkt()


def load_study_area_geometry(
    config: ExperimentConfig,
    target_crs: str,
) -> StudyAreaGeometry | None:
    if config.study_area is None:
        return None
    source_crs = _study_area_source_crs(config)
    geometries = []
    with fiona.open(config.study_area.path) as source:
        for feature in source:
            if feature.geometry:
                geometries.append(shape(feature.geometry))
    if not geometries:
        raise ValueError("研究区 SHP 不包含有效多边形。")
    merged = make_valid(unary_union(geometries))
    if merged.is_empty or merged.geom_type not in {"Polygon", "MultiPolygon"}:
        raise ValueError("研究区 SHP 必须包含非空 Polygon 或 MultiPolygon。")
    if _crs(source_crs) != _crs(target_crs):
        transformed = transform_geom(
            _crs(source_crs),
            _crs(target_crs),
            mapping(merged),
            antimeridian_cutting=False,
            precision=-1,
        )
        merged = make_valid(shape(transformed))
    buffered = make_valid(merged.buffer(config.study_area.hydrology_buffer_m))
    return StudyAreaGeometry(
        source_crs_wkt=source_crs,
        target_crs_wkt=_crs(target_crs).to_wkt(),
        exact_geometry=mapping(merged),
        buffered_geometry=mapping(buffered),
        exact_bounds=tuple(float(value) for value in merged.bounds),
        buffered_bounds=tuple(float(value) for value in buffered.bounds),
    )


def apply_study_area_masks(
    dem_path: Path,
    landcover_path: Path,
    reporting_mask_path: Path,
    grid: GridSpec,
    exact_geometry: dict[str, Any],
    buffered_geometry: dict[str, Any],
) -> tuple[int, int]:
    shape_2d = (grid.height, grid.width)
    hydrology_mask = geometry_mask(
        [buffered_geometry],
        out_shape=shape_2d,
        transform=grid.transform,
        invert=True,
        all_touched=False,
    )
    reporting_mask = geometry_mask(
        [exact_geometry],
        out_shape=shape_2d,
        transform=grid.transform,
        invert=True,
        all_touched=False,
    )
    reporting_mask &= hydrology_mask
    for path in (dem_path, landcover_path):
        with rasterio.open(path, "r+") as dataset:
            array = dataset.read(1)
            nodata = dataset.nodata
            if nodata is None:
                nodata = -9999.0 if np.issubdtype(array.dtype, np.floating) else 0
            valid_before_mask = dataset.dataset_mask() > 0
            if np.issubdtype(array.dtype, np.floating):
                valid_before_mask &= np.isfinite(array)
            valid_before_mask &= array != nodata
            missing = hydrology_mask & ~valid_before_mask
            if np.any(missing):
                raise ValueError(
                    f"请求的水文缓冲区内存在 {int(np.count_nonzero(missing))} 个 "
                    f"NoData 像元：{path}"
                )
            dataset.nodata = nodata
            array[~hydrology_mask] = nodata
            dataset.write(array, 1)
    reporting_mask_path.parent.mkdir(parents=True, exist_ok=True)
    profile = {
        "driver": "GTiff",
        "height": grid.height,
        "width": grid.width,
        "count": 1,
        "dtype": "uint8",
        "crs": _crs(grid.crs_wkt),
        "transform": grid.transform,
        "nodata": 0,
        "compress": "deflate",
        "BIGTIFF": "IF_SAFER",
    }
    with rasterio.open(reporting_mask_path, "w", **profile) as destination:
        destination.write(reporting_mask.astype(np.uint8), 1)
    return int(np.count_nonzero(hydrology_mask)), int(np.count_nonzero(reporting_mask))


def prepare_raster(
    source: Path,
    destination: Path,
    grid: GridSpec,
    source_override: str | None,
    raster_kind: Literal["dem", "landcover"],
    backend: RasterBackend,
) -> CRSDecision:
    info = backend.inspect(source)
    decision = decide_crs_action(info.crs_wkt, grid.crs_wkt, source_override)
    if raster_kind == "dem":
        backend.prepare_dem(source, destination, grid, source_override)
    elif raster_kind == "landcover":
        backend.align_landcover(source, destination, grid, source_override)
    else:
        raise ValueError(f"未知栅格类型：{raster_kind}")
    return decision


def _bounds_in_target(info: RasterInfo, source_override: str | None, target_crs: str) -> tuple[float, float, float, float]:
    source = info.crs_wkt or source_override
    if not source:
        raise ValueError(f"{info.path} 空间参考为 Unknown；必须配置 source_crs。")
    if _crs(source) == _crs(target_crs):
        return info.bounds
    return transform_bounds(_crs(source), _crs(target_crs), *info.bounds, densify_pts=21)


def _grid_for_resolution(
    shared: tuple[float, float, float, float],
    anchor_x: float,
    anchor_y: float,
    resolution: float,
    target_crs: str,
) -> GridSpec:
    left, bottom, right, top = shared
    snapped_left = anchor_x + math.ceil((left - anchor_x) / resolution - 1e-12) * resolution
    snapped_right = anchor_x + math.floor((right - anchor_x) / resolution + 1e-12) * resolution
    snapped_top = anchor_y - math.ceil((anchor_y - top) / resolution - 1e-12) * resolution
    snapped_bottom = anchor_y - math.floor((anchor_y - bottom) / resolution + 1e-12) * resolution
    width = int(round((snapped_right - snapped_left) / resolution))
    height = int(round((snapped_top - snapped_bottom) / resolution))
    if width < 1 or height < 1:
        raise ValueError(f"共同研究区不足以生成 {resolution:g} m 栅格。")
    transform = Affine(resolution, 0.0, snapped_left, 0.0, -resolution, snapped_top)
    bounds = tuple(float(v) for v in array_bounds(height, width, transform))
    return GridSpec(target_crs, transform, width, height, resolution, bounds)


def _bounds_cover(
    outer: tuple[float, float, float, float],
    inner: tuple[float, float, float, float],
) -> bool:
    tolerance = max(inner[2] - inner[0], inner[3] - inner[1], 1.0) * 1e-9
    return (
        outer[0] <= inner[0] + tolerance
        and outer[1] <= inner[1] + tolerance
        and outer[2] >= inner[2] - tolerance
        and outer[3] >= inner[3] - tolerance
    )


def _validate_prepared(path: Path, grid: GridSpec) -> None:
    if not path.exists():
        raise RuntimeError(f"预处理输出未生成：{path}")
    with rasterio.open(path) as src:
        if src.width != grid.width or src.height != grid.height:
            raise RuntimeError(f"预处理输出形状不匹配：{path}")
        if src.crs != _crs(grid.crs_wkt):
            raise RuntimeError(f"预处理输出坐标系不匹配：{path}")
        if not src.transform.almost_equals(grid.transform):
            raise RuntimeError(f"预处理输出网格原点或分辨率不匹配：{path}")


def prepare_all_inputs(
    config: ExperimentConfig,
    manifest: ManifestStore,
) -> dict[str, PreparedResolution]:
    backend = select_backend(config.backend)
    target_crs = choose_target_crs(config, backend)
    study_area = load_study_area_geometry(config, target_crs)
    dem_infos = {label: backend.inspect(item.path) for label, item in config.dems.items()}
    target_bounds = {
        label: _bounds_in_target(info, config.dems[label].source_crs, target_crs)
        for label, info in dem_infos.items()
    }
    land_info = backend.inspect(config.landcover.path)
    land_bounds = _bounds_in_target(
        land_info,
        config.landcover.source_crs,
        target_crs,
    )
    shared = (
        max(bounds[0] for bounds in target_bounds.values()),
        max(bounds[1] for bounds in target_bounds.values()),
        min(bounds[2] for bounds in target_bounds.values()),
        min(bounds[3] for bounds in target_bounds.values()),
    )
    if shared[0] >= shared[2] or shared[1] >= shared[3]:
        raise ValueError("四幅 DEM 在目标投影下没有共同覆盖范围。")
    if study_area is not None:
        buffered = study_area.buffered_bounds
        missing_inputs = [
            f"DEM {label}"
            for label, bounds in target_bounds.items()
            if not _bounds_cover(bounds, buffered)
        ]
        if not _bounds_cover(land_bounds, buffered):
            missing_inputs.append("土地利用")
        if missing_inputs:
            raise ValueError(
                "请求的水文缓冲区未被全部输入完整覆盖："
                + "、".join(missing_inputs)
                + "。请扩大输入范围或减小 study_area.hydrology_buffer_m。"
            )
        shared = buffered
        anchor_bounds = study_area.buffered_bounds
    else:
        anchor_bounds = target_bounds["30m"]
    anchor_x, anchor_y = anchor_bounds[0], anchor_bounds[3]

    audit_rows: list[dict[str, object]] = []
    prepared: dict[str, PreparedResolution] = {}
    prep_root = config.output_dir / "preprocessed"
    for label, item in config.dems.items():
        grid = _grid_for_resolution(shared, anchor_x, anchor_y, item.resolution_m, target_crs)
        label_dir = prep_root / label
        dem_output = label_dir / "dem.tif"
        land_output = label_dir / "landcover.tif"
        reporting_mask_output = label_dir / "reporting_mask.tif"
        dem_decision = prepare_raster(item.path, dem_output, grid, item.source_crs, "dem", backend)
        land_decision = prepare_raster(
            config.landcover.path,
            land_output,
            grid,
            config.landcover.source_crs,
            "landcover",
            backend,
        )
        hydrology_cells = reporting_cells = None
        if study_area is not None:
            reporting_geometry = (
                study_area.exact_geometry
                if config.study_area and config.study_area.final_exact_clip
                else study_area.buffered_geometry
            )
            hydrology_cells, reporting_cells = apply_study_area_masks(
                dem_output,
                land_output,
                reporting_mask_output,
                grid,
                reporting_geometry,
                study_area.buffered_geometry,
            )
        _validate_prepared(dem_output, grid)
        _validate_prepared(land_output, grid)
        prepared[label] = PreparedResolution(
            label,
            dem_output,
            land_output,
            grid,
            backend.name,
            reporting_mask_output if study_area is not None else None,
        )

        for input_id, source, info, decision, resampling, output in (
            (f"dem:{label}", item.path, dem_infos[label], dem_decision, "bilinear", dem_output),
            (f"landcover:{label}", config.landcover.path, land_info, land_decision, "nearest", land_output),
        ):
            audit_rows.append(
                {
                    "input_id": input_id,
                    "source_path": str(source),
                    "source_crs": info.crs_wkt,
                    "declared_source_crs": decision.defined_crs,
                    "target_crs": target_crs,
                    "action": (
                        "force_project"
                        if config.study_area and config.study_area.force_reproject
                        else decision.action
                    ),
                    "resampling": resampling,
                    "source_resolution": f"{abs(info.transform.a):g},{abs(info.transform.e):g}",
                    "output_resolution": grid.resolution_m,
                    "output_path": str(output),
                    "backend": backend.name,
                    "study_area_path": (
                        str(config.study_area.path) if config.study_area else None
                    ),
                    "hydrology_buffer_m": (
                        config.study_area.hydrology_buffer_m
                        if config.study_area
                        else None
                    ),
                    "hydrology_mask_cells": hydrology_cells,
                    "reporting_mask_cells": reporting_cells,
                }
            )

    if study_area is not None:
        audit_rows.append(
            {
                "input_id": "study_area",
                "source_path": str(config.study_area.path),
                "source_crs": study_area.source_crs_wkt,
                "declared_source_crs": config.study_area.source_crs,
                "target_crs": target_crs,
                "action": "target_crs_and_exact_reporting_mask",
                "resampling": "not_applicable",
                "source_resolution": None,
                "output_resolution": None,
                "output_path": None,
                "backend": backend.name,
                "study_area_path": str(config.study_area.path),
                "hydrology_buffer_m": config.study_area.hydrology_buffer_m,
                "hydrology_mask_cells": None,
                "reporting_mask_cells": None,
            }
        )

    config.output_dir.mkdir(parents=True, exist_ok=True)
    audit_path = config.output_dir / "input_crs_audit.csv"
    pd.DataFrame(audit_rows).to_csv(audit_path, index=False, encoding="utf-8-sig")
    manifest.data["preprocessing_backend"] = backend.name
    manifest.data["target_crs"] = target_crs
    manifest._write()
    return prepared
