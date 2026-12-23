from __future__ import annotations

import dataclasses
import hashlib
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml


REQUIRED_RESOLUTIONS = {
    "12.5m": 12.5,
    "30m": 30.0,
    "90m": 90.0,
    "500m": 500.0,
}


def _utc_now_iso() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


@dataclass(frozen=True)
class RasterInput:
    path: Path
    source_crs: str | None = None


@dataclass(frozen=True)
class ResolutionInput:
    label: str
    resolution_m: float
    path: Path
    source_crs: str | None = None


@dataclass(frozen=True)
class PreprocessConfig:
    fill_depressions: bool = True
    slope_min: float = 0.005
    slope_max: float = 10.0
    ice_policy: str = "exclude"
    ice_weight: float = 0.001
    water_as_target: bool = True
    cycle_tolerance_fraction: float = 0.0


@dataclass(frozen=True)
class RuntimeConfig:
    epsilon: float = 1e-6
    mask_target_in_ic: bool = True
    boundary_width_pixels: int = 5


@dataclass(frozen=True)
class ThresholdConfig:
    fixed_km2: float = 5.0
    forced_candidates_km2: tuple[float, ...] = (1.0, 3.0, 5.0, 10.0)
    log_candidate_count: int = 24
    min_segment_samples: int = 20
    t_abs_limit: float = 2.0
    max_threshold_km2: float = 100.0


@dataclass(frozen=True)
class StudyAreaConfig:
    path: Path
    source_crs: str | None = None
    use_vector_crs_as_target: bool = True
    force_reproject: bool = True
    hydrology_buffer_m: float = 10000.0
    final_exact_clip: bool = True


@dataclass(frozen=True)
class ExperimentConfig:
    config_path: Path
    output_dir: Path
    backend: str
    target_crs: str | None
    dems: dict[str, ResolutionInput]
    landcover: RasterInput
    preprocess: PreprocessConfig
    runtime: RuntimeConfig
    weight_overrides: dict[str, dict[int, float]]
    thresholds: ThresholdConfig
    threads: tuple[int, ...]
    block_sizes: tuple[int, ...]
    performance_resolutions: tuple[str, ...]
    common_area_min_fraction: float
    random_seed: int
    continue_on_resolution_error: bool
    study_area: StudyAreaConfig | None = None


def _resolve_existing_path(value: Any, base: Path, field: str) -> Path:
    if value is None or not str(value).strip():
        raise ValueError(f"{field} 不能为空。")
    path = Path(os.path.expandvars(str(value))).expanduser()
    if not path.is_absolute():
        path = base / path
    path = path.resolve()
    if not path.exists():
        raise ValueError(f"{field} 文件不存在：{path}")
    return path


def _positive(value: Any, field: str) -> float:
    number = float(value)
    if not number > 0:
        raise ValueError(f"{field} 必须大于 0。")
    return number


def _normalise_weight_overrides(raw: Any) -> dict[str, dict[int, float]]:
    if raw in (None, {}):
        return {}
    if not isinstance(raw, dict):
        raise ValueError("weights.overrides 必须是字典。")
    result: dict[str, dict[int, float]] = {}
    for scenario, values in raw.items():
        scenario_name = str(scenario).lower()
        if scenario_name not in {"low", "base", "high"}:
            raise ValueError("权重情景只能是 low、base 或 high。")
        if not isinstance(values, dict):
            raise ValueError(f"权重情景 {scenario_name} 必须是编码到权重的字典。")
        result[scenario_name] = {}
        for code_raw, weight_raw in values.items():
            code = int(code_raw)
            if str(code) != str(code_raw).strip() and not isinstance(code_raw, int):
                raise ValueError(f"土地覆盖编码必须是整数 1..8：{code_raw!r}")
            if code not in range(1, 9):
                raise ValueError(f"土地覆盖编码必须位于 1..8：{code}")
            weight = float(weight_raw)
            if not 0 < weight <= 1:
                raise ValueError(f"权重必须位于 (0, 1]：情景 {scenario_name}，编码 {code}")
            result[scenario_name][code] = weight
    return result


def load_experiment_config(path: str | Path) -> ExperimentConfig:
    config_path = Path(path).expanduser().resolve()
    with config_path.open("r", encoding="utf-8") as stream:
        raw = yaml.safe_load(stream) or {}
    base = config_path.parent

    backend = str(raw.get("backend", "auto")).strip().lower()
    if backend not in {"auto", "arcpy", "rasterio"}:
        raise ValueError("backend 只能是 auto、arcpy 或 rasterio。")

    inputs = raw.get("inputs") or {}
    raw_dems = inputs.get("dems") or {}
    labels = set(raw_dems)
    required = set(REQUIRED_RESOLUTIONS)
    if labels != required:
        missing = sorted(required - labels)
        extra = sorted(labels - required)
        raise ValueError(f"DEM 分辨率标签必须完整；缺少={missing}，多余={extra}")

    dems: dict[str, ResolutionInput] = {}
    seen_paths: set[str] = set()
    for label, expected_resolution in REQUIRED_RESOLUTIONS.items():
        item = raw_dems[label] or {}
        resolution = _positive(item.get("resolution_m", expected_resolution), f"inputs.dems.{label}.resolution_m")
        if abs(resolution - expected_resolution) > 1e-9:
            raise ValueError(f"{label} 的 resolution_m 应为 {expected_resolution}。")
        dem_path = _resolve_existing_path(item.get("path"), base, f"inputs.dems.{label}.path")
        identity = os.path.normcase(str(dem_path))
        if identity in seen_paths:
            raise ValueError(f"DEM 输入路径重复：{dem_path}")
        seen_paths.add(identity)
        source_crs = item.get("source_crs")
        dems[label] = ResolutionInput(
            label=label,
            resolution_m=resolution,
            path=dem_path,
            source_crs=str(source_crs) if source_crs else None,
        )

    land_raw = inputs.get("landcover") or {}
    landcover = RasterInput(
        path=_resolve_existing_path(land_raw.get("path"), base, "inputs.landcover.path"),
        source_crs=str(land_raw["source_crs"]) if land_raw.get("source_crs") else None,
    )

    output_raw = Path(os.path.expandvars(str(raw.get("output_dir", "multires_ic_output")))).expanduser()
    output_dir = (output_raw if output_raw.is_absolute() else base / output_raw).resolve()

    prep_raw = raw.get("preprocess") or {}
    preprocess = PreprocessConfig(
        fill_depressions=bool(prep_raw.get("fill_depressions", True)),
        slope_min=_positive(prep_raw.get("slope_min", 0.005), "preprocess.slope_min"),
        slope_max=_positive(prep_raw.get("slope_max", 10.0), "preprocess.slope_max"),
        ice_policy=str(prep_raw.get("ice_policy", "exclude")).strip().lower(),
        ice_weight=_positive(prep_raw.get("ice_weight", 0.001), "preprocess.ice_weight"),
        water_as_target=bool(prep_raw.get("water_as_target", True)),
        cycle_tolerance_fraction=float(prep_raw.get("cycle_tolerance_fraction", 0.0)),
    )
    if preprocess.slope_max < preprocess.slope_min:
        raise ValueError("preprocess.slope_max 不能小于 slope_min。")
    if preprocess.ice_policy not in {"exclude", "minimum_weight"}:
        raise ValueError("preprocess.ice_policy 只能是 exclude 或 minimum_weight。")
    if not 0 <= preprocess.cycle_tolerance_fraction <= 1:
        raise ValueError("cycle_tolerance_fraction 必须位于 [0, 1]。")

    runtime_raw = raw.get("runtime") or {}
    runtime = RuntimeConfig(
        epsilon=_positive(runtime_raw.get("epsilon", 1e-6), "runtime.epsilon"),
        mask_target_in_ic=bool(runtime_raw.get("mask_target_in_ic", True)),
        boundary_width_pixels=int(runtime_raw.get("boundary_width_pixels", 5)),
    )
    if runtime.boundary_width_pixels < 0:
        raise ValueError("boundary_width_pixels 不能小于 0。")

    threshold_raw = raw.get("thresholds") or {}
    thresholds = ThresholdConfig(
        fixed_km2=_positive(threshold_raw.get("fixed_km2", 5.0), "thresholds.fixed_km2"),
        forced_candidates_km2=tuple(
            _positive(v, "thresholds.forced_candidates_km2")
            for v in threshold_raw.get("forced_candidates_km2", [1.0, 3.0, 5.0, 10.0])
        ),
        log_candidate_count=int(threshold_raw.get("log_candidate_count", 24)),
        min_segment_samples=int(threshold_raw.get("min_segment_samples", 20)),
        t_abs_limit=_positive(threshold_raw.get("t_abs_limit", 2.0), "thresholds.t_abs_limit"),
        max_threshold_km2=_positive(threshold_raw.get("max_threshold_km2", 100.0), "thresholds.max_threshold_km2"),
    )
    if thresholds.log_candidate_count < 2:
        raise ValueError("log_candidate_count 必须至少为 2。")
    if thresholds.min_segment_samples < 2:
        raise ValueError("min_segment_samples 必须至少为 2。")

    exp = raw.get("experiments") or {}
    threads = tuple(sorted({int(v) for v in exp.get("threads", [1, 2, 4, 8])}))
    block_sizes = tuple(sorted({int(v) for v in exp.get("block_sizes", [256, 512, 1024])}))
    if not threads or min(threads) < 1:
        raise ValueError("experiments.threads 必须是正整数。")
    if any(v < 2 for v in block_sizes):
        raise ValueError("experiments.block_sizes 必须不小于 2。")
    performance = tuple(str(v) for v in exp.get("performance_resolutions", ["12.5m", "30m"]))
    if not set(performance) <= required:
        raise ValueError("performance_resolutions 含未知分辨率标签。")
    common_fraction = float(exp.get("common_area_min_fraction", 0.75))
    if not 0 < common_fraction <= 1:
        raise ValueError("common_area_min_fraction 必须位于 (0, 1]。")

    study_raw = raw.get("study_area")
    study_area: StudyAreaConfig | None = None
    if study_raw:
        if not isinstance(study_raw, dict):
            raise ValueError("study_area 必须是字典。")
        buffer_m = float(study_raw.get("hydrology_buffer_m", 10000.0))
        if buffer_m < 0:
            raise ValueError("study_area.hydrology_buffer_m 不能小于 0。")
        study_area = StudyAreaConfig(
            path=_resolve_existing_path(study_raw.get("path"), base, "study_area.path"),
            source_crs=(
                str(study_raw["source_crs"])
                if study_raw.get("source_crs")
                else None
            ),
            use_vector_crs_as_target=bool(
                study_raw.get("use_vector_crs_as_target", True)
            ),
            force_reproject=bool(study_raw.get("force_reproject", True)),
            hydrology_buffer_m=buffer_m,
            final_exact_clip=bool(study_raw.get("final_exact_clip", True)),
        )

    target_crs = raw.get("target_crs")
    return ExperimentConfig(
        config_path=config_path,
        output_dir=output_dir,
        backend=backend,
        target_crs=str(target_crs) if target_crs else None,
        dems=dems,
        landcover=landcover,
        preprocess=preprocess,
        runtime=runtime,
        weight_overrides=_normalise_weight_overrides((raw.get("weights") or {}).get("overrides")),
        thresholds=thresholds,
        threads=threads,
        block_sizes=block_sizes,
        performance_resolutions=performance,
        common_area_min_fraction=common_fraction,
        random_seed=int(exp.get("random_seed", 42)),
        continue_on_resolution_error=bool(exp.get("continue_on_resolution_error", True)),
        study_area=study_area,
    )


def file_sha256(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json_default(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if dataclasses.is_dataclass(value):
        return dataclasses.asdict(value)
    if isinstance(value, tuple):
        return list(value)
    raise TypeError(f"不支持哈希的对象类型：{type(value).__name__}")


def object_sha256(value: Any) -> str:
    payload = json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        default=_json_default,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


class ManifestStore:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.data: dict[str, Any] = {"steps": {}}
        if self.path.exists():
            with self.path.open("r", encoding="utf-8") as stream:
                loaded = json.load(stream)
            if isinstance(loaded, dict):
                self.data = loaded
        self.data.setdefault("steps", {})

    def is_complete(self, step: str, fingerprint: str) -> bool:
        record = self.data["steps"].get(step)
        return bool(
            record
            and record.get("status") == "complete"
            and record.get("fingerprint") == fingerprint
        )

    def complete(self, step: str, fingerprint: str, outputs: dict[str, Any]) -> None:
        self.data["steps"][step] = {
            "status": "complete",
            "fingerprint": fingerprint,
            "outputs": outputs,
            "completed_at": _utc_now_iso(),
        }
        self._write()

    def fail(self, step: str, fingerprint: str, message: str) -> None:
        self.data["steps"][step] = {
            "status": "failed",
            "fingerprint": fingerprint,
            "message": message,
            "failed_at": _utc_now_iso(),
        }
        self._write()

    def _write(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        temporary = self.path.with_name(self.path.name + ".tmp")
        temporary.write_text(
            json.dumps(self.data, ensure_ascii=False, indent=2, default=_json_default),
            encoding="utf-8",
        )
        temporary.replace(self.path)
