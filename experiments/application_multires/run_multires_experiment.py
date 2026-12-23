from __future__ import annotations

import argparse
import dataclasses
import json
import platform
import shutil
import sys
import time
import traceback
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numba
import numpy as np
import pandas as pd
import rasterio
import scipy
import yaml
from affine import Affine
from scipy import stats

from arcpy_preprocess import GridSpec, PreparedResolution, prepare_all_inputs
from experiment_config import (
    ExperimentConfig,
    ManifestStore,
    file_sha256,
    load_experiment_config,
    object_sha256,
)
from ic_core import GraphData, RasterGrid, read_dem
from ic_scenario import (
    HydrologyContext,
    ScenarioSpec,
    prepare_hydrology,
    run_ic_scenario,
)
from landcover_weights import (
    WeightBuildResult,
    build_weight_scenarios,
    landcover_area_frame,
    weight_mapping_frame,
)
from make_experiment_figures import make_all_figures, write_paper_materials
from resolution_compare import compare_resolutions
from threshold_selection import (
    ThresholdCandidate,
    ThresholdSelection,
    select_threshold,
)


WORKFLOW_VERSION = "1.1.0"
RESOLUTION_ORDER = ("12.5m",)


def _utc_now_iso() -> str:
    """Return a stable UTC timestamp without relying on the datetime name."""
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


@dataclass(frozen=True)
class ExperimentResult:
    output_dir: Path
    backend: str
    completed_steps: int
    skipped_steps: int
    failed_resolutions: tuple[str, ...]


@dataclass
class ResolutionRunResult:
    resolution: str
    selection: ThresholdSelection
    candidates: list[ThresholdCandidate]
    scenario_summaries: dict[str, dict[str, Any]]
    scenario_dirs: dict[str, Path]
    completed_steps: int = 0
    skipped_steps: int = 0


def build_scenario_matrix(
    *,
    selected: float,
    lower: float,
    upper: float,
    fixed: float,
) -> list[ScenarioSpec]:
    scenarios = [
        ScenarioSpec("fixed_5km2_w1", fixed, "constant"),
        ScenarioSpec("adaptive_w1", selected, "constant"),
        ScenarioSpec("fixed_5km2_base", fixed, "base"),
        ScenarioSpec("adaptive_base", selected, "base", run_block_validation=True),
        ScenarioSpec("adaptive_low", selected, "low"),
        ScenarioSpec("adaptive_high", selected, "high"),
    ]
    sensitivity_values: list[float] = []
    for value in (lower, selected, upper, fixed):
        if not any(abs(value - prior) <= 1e-10 * max(abs(value), abs(prior), 1.0) for prior in sensitivity_values):
            sensitivity_values.append(float(value))
    for value in sorted(sensitivity_values):
        token = f"{value:g}".replace(".", "p")
        scenarios.append(ScenarioSpec(f"sensitivity_{token}km2", value, "base"))
    seen: set[str] = set()
    unique: list[ScenarioSpec] = []
    for spec in scenarios:
        if spec.scenario_id not in seen:
            seen.add(spec.scenario_id)
            unique.append(spec)
    return unique


def _normalise(value: Any) -> Any:
    if dataclasses.is_dataclass(value):
        return {key: _normalise(item) for key, item in dataclasses.asdict(value).items()}
    if isinstance(value, Path):
        return str(value.resolve())
    if isinstance(value, Affine):
        return list(value)
    if isinstance(value, dict):
        return {str(key): _normalise(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_normalise(item) for item in value]
    return value


def _file_records(paths: list[Path]) -> list[dict[str, str]]:
    return [
        {"path": str(path.resolve()), "sha256": file_sha256(path)}
        for path in sorted({path.resolve() for path in paths})
        if path.is_file()
    ]


def _record_step(
    manifest: ManifestStore,
    name: str,
    fingerprint: str,
    paths: list[Path],
    extra: dict[str, Any] | None = None,
) -> None:
    manifest.data["steps"][name] = {
        "status": "complete",
        "fingerprint": fingerprint,
        "files": _file_records(paths),
        "extra": extra or {},
        "completed_at": _utc_now_iso(),
    }
    manifest._write()


def _step_valid(manifest: ManifestStore, name: str, fingerprint: str) -> bool:
    record = manifest.data.get("steps", {}).get(name)
    if not record or record.get("status") != "complete" or record.get("fingerprint") != fingerprint:
        return False
    files = record.get("files") or []
    if not files:
        return False
    for item in files:
        path = Path(item["path"])
        if not path.is_file() or file_sha256(path) != item.get("sha256"):
            return False
    return True


def _load_prepared(config: ExperimentConfig, label: str, backend: str) -> PreparedResolution:
    label_dir = config.output_dir / "preprocessed" / label
    dem_path = label_dir / "dem.tif"
    landcover_path = label_dir / "landcover.tif"
    reporting_mask_path = label_dir / "reporting_mask.tif"
    with rasterio.open(dem_path) as src:
        resolution = abs(float(src.transform.a))
        grid = GridSpec(
            crs_wkt=src.crs.to_wkt(),
            transform=src.transform,
            width=src.width,
            height=src.height,
            resolution_m=resolution,
            bounds=(src.bounds.left, src.bounds.bottom, src.bounds.right, src.bounds.top),
        )
    return PreparedResolution(
        label,
        dem_path,
        landcover_path,
        grid,
        backend,
        reporting_mask_path if reporting_mask_path.exists() else None,
    )


def _read_reporting_mask(prepared: PreparedResolution) -> np.ndarray | None:
    if prepared.reporting_mask_path is None:
        return None
    with rasterio.open(prepared.reporting_mask_path) as source:
        return source.read(1) == 1


def _read_landcover_and_weights(
    prepared: PreparedResolution,
    config: ExperimentConfig,
) -> WeightBuildResult:
    dem_grid = read_dem(prepared.dem_path)
    with rasterio.open(prepared.landcover_path) as src:
        classes = src.read(1).astype(np.float64)
        valid = dem_grid.valid.copy()
        if src.nodata is not None:
            valid &= classes != src.nodata
    return build_weight_scenarios(
        classes,
        valid,
        ice_policy=config.preprocess.ice_policy,
        ice_weight=config.preprocess.ice_weight,
        mapping_overrides=config.weight_overrides,
        reporting_mask=_read_reporting_mask(prepared),
    )


def _save_context(path: Path, context: HydrologyContext) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path,
        dem_conditioned=context.dem_conditioned,
        slope=context.slope,
        receiver=context.graph.receiver,
        link_distance=context.graph.link_distance,
        order=context.graph.order,
        level_offsets=context.graph.level_offsets,
        valid_flat=context.graph.valid_flat,
        cycle_mask=context.graph.cycle_mask,
        accumulation_area_m2=context.accumulation_area_m2,
        valid=context.valid,
        reporting_mask=(
            context.reporting_mask
            if context.reporting_mask is not None
            else context.valid
        ),
        preparation_keys=np.asarray(list(context.preparation_seconds)),
        preparation_values=np.asarray(list(context.preparation_seconds.values()), dtype=float),
    )


def _load_context(
    cache_path: Path,
    prepared: PreparedResolution,
) -> HydrologyContext:
    grid = read_dem(prepared.dem_path)
    with np.load(cache_path, allow_pickle=False) as cache:
        graph = GraphData(
            receiver=cache["receiver"],
            link_distance=cache["link_distance"],
            order=cache["order"],
            level_offsets=cache["level_offsets"],
            valid_flat=cache["valid_flat"],
            cycle_mask=cache["cycle_mask"],
            nrows=grid.array.shape[0],
            ncols=grid.array.shape[1],
        )
        keys = [str(value) for value in cache["preparation_keys"]]
        values = [float(value) for value in cache["preparation_values"]]
        return HydrologyContext(
            grid=grid,
            dem_conditioned=cache["dem_conditioned"],
            slope=cache["slope"],
            graph=graph,
            accumulation_area_m2=cache["accumulation_area_m2"],
            valid=cache["valid"],
            preparation_seconds=dict(zip(keys, values)),
            backend=prepared.backend,
            reporting_mask=(
                cache["reporting_mask"]
                if "reporting_mask" in cache.files
                else cache["valid"]
            ),
        )


def _threshold_neighbours(
    selected: float,
    candidates: list[ThresholdCandidate],
) -> tuple[float, float]:
    values = sorted({row.threshold_km2 for row in candidates})
    lower_values = [value for value in values if value < selected]
    upper_values = [value for value in values if value > selected]
    return (
        lower_values[-1] if lower_values else selected,
        upper_values[0] if upper_values else selected,
    )


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _read_threshold_candidates(path: Path) -> list[ThresholdCandidate]:
    try:
        frame = pd.read_csv(path, float_precision="round_trip")
    except pd.errors.EmptyDataError:
        return []
    return [ThresholdCandidate(**row) for row in frame.to_dict(orient="records")]


def _replace_directory(partial: Path, destination: Path) -> None:
    if destination.exists():
        shutil.rmtree(destination)
    partial.replace(destination)


def run_resolution(
    config: ExperimentConfig,
    prepared: PreparedResolution,
    manifest: ManifestStore,
) -> ResolutionRunResult:
    label = prepared.label
    completed = 0
    skipped = 0
    weights = _read_landcover_and_weights(prepared, config)
    reporting_mask_hash = (
        file_sha256(prepared.reporting_mask_path)
        if prepared.reporting_mask_path is not None
        else None
    )
    weight_dir = config.output_dir / "resolutions" / label / "weights"
    area_path = weight_dir / "landcover_area.csv"
    weight_fp = object_sha256(
        {
            "landcover": file_sha256(prepared.landcover_path),
            "reporting_mask": reporting_mask_hash,
            "ice_policy": config.preprocess.ice_policy,
            "ice_weight": config.preprocess.ice_weight,
            "overrides": config.weight_overrides,
            "version": WORKFLOW_VERSION,
        }
    )
    weight_step = f"weights:{label}"
    if _step_valid(manifest, weight_step, weight_fp):
        skipped += 1
    else:
        weight_dir.mkdir(parents=True, exist_ok=True)
        landcover_area_frame(weights, prepared.grid.resolution_m**2).to_csv(
            area_path, index=False, encoding="utf-8-sig"
        )
        _record_step(manifest, weight_step, weight_fp, [area_path])
        completed += 1

    valid_digest = object_sha256({"shape": list(weights.analysis_valid.shape), "sha256": __import__("hashlib").sha256(weights.analysis_valid.tobytes()).hexdigest()})
    hydrology_dir = config.output_dir / "resolutions" / label / "shared"
    context_cache = hydrology_dir / "hydrology_context.npz"
    hydrology_fp = object_sha256(
        {
            "dem": file_sha256(prepared.dem_path),
            "analysis_valid": valid_digest,
            "reporting_mask": reporting_mask_hash,
            "preprocess": config.preprocess,
            "version": WORKFLOW_VERSION,
        }
    )
    hydrology_step = f"hydrology:{label}"
    if _step_valid(manifest, hydrology_step, hydrology_fp):
        context = _load_context(context_cache, prepared)
        skipped += 1
    else:
        context = prepare_hydrology(
            prepared.dem_path,
            weights.analysis_valid,
            config.preprocess,
            hydrology_dir,
            reporting_mask=_read_reporting_mask(prepared),
        )
        context.backend = prepared.backend
        _save_context(context_cache, context)
        shared_files = [path for path in hydrology_dir.iterdir() if path.is_file()]
        _record_step(manifest, hydrology_step, hydrology_fp, shared_files)
        completed += 1

    threshold_dir = config.output_dir / "resolutions" / label / "threshold"
    candidate_path = threshold_dir / "threshold_candidates.csv"
    selection_path = threshold_dir / "threshold_selection.json"
    threshold_fp = object_sha256(
        {
            "hydrology": file_sha256(context_cache),
            "thresholds": config.thresholds,
            "version": WORKFLOW_VERSION,
        }
    )
    threshold_step = f"threshold:{label}"
    if _step_valid(manifest, threshold_step, threshold_fp):
        candidates = _read_threshold_candidates(candidate_path)
        selection = ThresholdSelection(**_read_json(selection_path))
        skipped += 1
    else:
        selection, candidates = select_threshold(
            label,
            context.graph,
            context.dem_conditioned,
            context.accumulation_area_m2,
            context.grid.cell_area,
            config.thresholds,
            reporting_mask=context.reporting_mask,
        )
        threshold_dir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(
            [row.to_dict() for row in candidates],
            columns=list(ThresholdCandidate.__dataclass_fields__),
        ).to_csv(
            candidate_path, index=False, encoding="utf-8-sig"
        )
        selection_path.write_text(
            json.dumps(selection.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8"
        )
        _record_step(manifest, threshold_step, threshold_fp, [candidate_path, selection_path])
        completed += 1

    # 阈值选取完成后，释放填洼后的 DEM（后续 IC 场景不再需要），降低峰值内存
    context.dem_conditioned = None
    lower, upper = _threshold_neighbours(selection.threshold_km2, candidates)
    matrix = build_scenario_matrix(
        selected=selection.threshold_km2,
        lower=lower,
        upper=upper,
        fixed=config.thresholds.fixed_km2,
    )
    scenario_summaries: dict[str, dict[str, Any]] = {}
    scenario_dirs: dict[str, Path] = {}
    for base_spec in matrix:
        spec = dataclasses.replace(
            base_spec,
            run_performance_matrix=(
                base_spec.scenario_id == "adaptive_base"
                and label in config.performance_resolutions
            ),
        )
        destination = config.output_dir / "resolutions" / label / "scenarios" / spec.scenario_id
        summary_path = destination / "scenario_summary.json"
        scenario_fp = object_sha256(
            {
                "hydrology": file_sha256(context_cache),
                "weights": weight_fp,
                "scenario": spec,
                "runtime": config.runtime,
                "threads": config.threads,
                "block_sizes": config.block_sizes,
                "version": WORKFLOW_VERSION,
            }
        )
        step_name = f"scenario:{label}:{spec.scenario_id}"
        if _step_valid(manifest, step_name, scenario_fp):
            scenario_summaries[spec.scenario_id] = _read_json(summary_path)
            scenario_dirs[spec.scenario_id] = destination
            skipped += 1
            continue
        partial = destination.with_name(destination.name + ".partial")
        if partial.exists():
            shutil.rmtree(partial)
        result = run_ic_scenario(
            context,
            spec,
            weights,
            partial,
            config.runtime,
            config.threads,
            config.block_sizes,
        )
        _replace_directory(partial, destination)
        summary = _read_json(destination / "scenario_summary.json")
        scenario_summaries[spec.scenario_id] = summary
        scenario_dirs[spec.scenario_id] = destination
        _record_step(
            manifest,
            step_name,
            scenario_fp,
            [path for path in destination.iterdir() if path.is_file()],
            {"threshold_km2": result.spec.threshold_km2},
        )
        # 释放本场景的 selected_state 大数组（已写入栅格），避免下一个场景内存叠加
        result = None
        completed += 1

    summary_step = f"summaries:{label}"
    summary_marker = config.output_dir / "resolutions" / label / "summary_complete.json"
    summary_fp = object_sha256(
        {name: file_sha256(path / "scenario_summary.json") for name, path in scenario_dirs.items()}
    )
    summary_marker.write_text(
        json.dumps(
            {"resolution": label, "selection": selection.to_dict(), "scenarios": sorted(scenario_dirs)},
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    _record_step(manifest, summary_step, summary_fp, [summary_marker])
    completed += 1
    return ResolutionRunResult(
        label,
        selection,
        candidates,
        scenario_summaries,
        scenario_dirs,
        completed,
        skipped,
    )


def _read_raster(path: Path) -> np.ndarray:
    with rasterio.open(path) as src:
        return src.read(1, masked=True).filled(np.nan).astype(float)


def _same_grid_metrics(reference_dir: Path, candidate_dir: Path) -> dict[str, float | int]:
    reference = _read_raster(reference_dir / "ic.tif")
    candidate = _read_raster(candidate_dir / "ic.tif")
    valid = np.isfinite(reference) & np.isfinite(candidate)
    if np.count_nonzero(valid) >= 3 and np.std(reference[valid]) > 0 and np.std(candidate[valid]) > 0:
        rho = float(stats.spearmanr(reference[valid], candidate[valid]).statistic)
    else:
        rho = np.nan
    ref_hot = _read_raster(reference_dir / "hotspot_top10.tif") == 1
    cand_hot = _read_raster(candidate_dir / "hotspot_top10.tif") == 1
    intersection = int(np.count_nonzero(valid & ref_hot & cand_hot))
    union = int(np.count_nonzero(valid & (ref_hot | cand_hot)))
    return {
        "spearman_vs_selected": rho,
        "hotspot_jaccard_vs_selected": intersection / union if union else np.nan,
    }


def _write_summary_tables(
    config: ExperimentConfig,
    results: list[ResolutionRunResult],
) -> list[Path]:
    candidate_rows: list[dict[str, Any]] = []
    selection_rows: list[dict[str, Any]] = []
    resolution_rows: list[dict[str, Any]] = []
    weight_rows: list[dict[str, Any]] = []
    sensitivity_rows: list[dict[str, Any]] = []
    summary_keys = (
        "valid_cells", "target_fraction", "reachable_fraction", "topological_levels",
        "core_seconds", "end_to_end_seconds", "peak_rss_mb", "ic_mean", "ic_std",
        "ic_median", "ic_iqr", "ic_p05", "ic_p10", "ic_p90", "ic_p95",
    )
    for result in results:
        candidate_rows.extend(row.to_dict() for row in result.candidates)
        selection_rows.append({"resolution": result.resolution, **result.selection.to_dict()})
        row: dict[str, Any] = {
            "resolution": result.resolution,
            "selected_threshold_km2": result.selection.threshold_km2,
            "selection_method": result.selection.selection_method,
            "selection_status": result.selection.status,
        }
        for prefix, scenario_id in (("fixed", "fixed_5km2_w1"), ("adaptive", "adaptive_base")):
            summary = result.scenario_summaries[scenario_id]
            for key in summary_keys:
                row[f"{prefix}_{key}"] = summary.get(key)
        resolution_rows.append(row)

        base = result.scenario_summaries["adaptive_base"]
        block = (base.get("block_validation") or [{}])[0]
        for scenario_id in ("adaptive_low", "adaptive_base", "adaptive_high"):
            summary = result.scenario_summaries[scenario_id]
            weight_rows.append(
                {
                    "resolution": result.resolution,
                    "weight_scenario": summary["weight_scenario"],
                    **{key: summary.get(key) for key in summary_keys if key.startswith("ic_")},
                    "bidirectional_rmse": block.get("rmse") if scenario_id == "adaptive_base" else np.nan,
                    "bidirectional_max_abs": block.get("max_abs") if scenario_id == "adaptive_base" else np.nan,
                    "bidirectional_new_unreachable": block.get("new_unreachable_cells") if scenario_id == "adaptive_base" else np.nan,
                }
            )

        reference_dir = result.scenario_dirs["adaptive_base"]
        for scenario_id, scenario_dir in result.scenario_dirs.items():
            if not scenario_id.startswith("sensitivity_"):
                continue
            summary = result.scenario_summaries[scenario_id]
            sensitivity_rows.append(
                {
                    "resolution": result.resolution,
                    "scenario_id": scenario_id,
                    "threshold_km2": summary["threshold_km2"],
                    "threshold_equivalent_cells": summary["threshold_equivalent_cells"],
                    "target_fraction": summary["target_fraction"],
                    **{key: summary.get(key) for key in summary_keys if key.startswith("ic_")},
                    **_same_grid_metrics(reference_dir, scenario_dir),
                }
            )

    outputs = {
        "threshold_candidates.csv": pd.DataFrame(candidate_rows),
        "threshold_selection_summary.csv": pd.DataFrame(selection_rows),
        "resolution_experiment_summary.csv": pd.DataFrame(resolution_rows),
        "landcover_weight_summary.csv": pd.DataFrame(weight_rows),
        "threshold_sensitivity_summary.csv": pd.DataFrame(sensitivity_rows),
        "weight_mapping_used.csv": weight_mapping_frame(config.weight_overrides),
    }
    paths = []
    for filename, frame in outputs.items():
        path = config.output_dir / filename
        frame.to_csv(path, index=False, encoding="utf-8-sig")
        paths.append(path)
    return paths


def _software_versions() -> dict[str, str | None]:
    try:
        import arcpy  # type: ignore[import-not-found]
        arcpy_version = str(arcpy.GetInstallInfo().get("Version"))
    except Exception:
        arcpy_version = None
    return {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "rasterio": rasterio.__version__,
        "numba": numba.__version__,
        "arcpy": arcpy_version,
    }


def _run_fingerprint(config: ExperimentConfig) -> tuple[str, dict[str, str]]:
    input_hashes = {
        **{f"dem:{label}": file_sha256(item.path) for label, item in config.dems.items()},
        "landcover": file_sha256(config.landcover.path),
    }
    if config.study_area is not None:
        for suffix in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
            sidecar = config.study_area.path.with_suffix(suffix)
            if sidecar.is_file():
                input_hashes[f"study_area:{suffix}"] = file_sha256(sidecar)
    fingerprint = object_sha256(
        {"config": _normalise(config), "inputs": input_hashes, "version": WORKFLOW_VERSION}
    )
    return fingerprint, input_hashes


def _root_outputs_valid(manifest: ManifestStore) -> bool:
    records = manifest.data.get("output_files") or []
    if not records:
        return False
    return all(
        Path(item["path"]).is_file() and file_sha256(item["path"]) == item.get("sha256")
        for item in records
    )


def run_experiment(config: ExperimentConfig) -> ExperimentResult:
    config.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = ManifestStore(config.output_dir / "run_manifest.json")
    run_fp, input_hashes = _run_fingerprint(config)
    if (
        manifest.data.get("status") == "complete"
        and manifest.data.get("run_fingerprint") == run_fp
        and _root_outputs_valid(manifest)
    ):
        return ExperimentResult(
            config.output_dir,
            str(manifest.data.get("backend", config.backend)),
            0,
            len(manifest.data.get("steps", {})),
            (),
        )

    manifest.data.update(
        {
            "workflow_version": WORKFLOW_VERSION,
            "run_fingerprint": run_fp,
            "status": "running",
            "started_at": _utc_now_iso(),
            "resolved_config": _normalise(config),
            "random_seed": config.random_seed,
            "software_versions": _software_versions(),
            "input_hashes": input_hashes,
            "warnings": [],
        }
    )
    manifest._write()
    resolved_config_path = config.output_dir / "resolved_config.yml"
    resolved_config_path.write_text(
        yaml.safe_dump(_normalise(config), allow_unicode=True, sort_keys=False),
        encoding="utf-8",
    )

    preprocess_fingerprints = {
        label: object_sha256(
            {
                "dem": input_hashes[f"dem:{label}"],
                "landcover": input_hashes["landcover"],
                "target_crs": config.target_crs,
                "source_crs": config.dems[label].source_crs,
                "landcover_source_crs": config.landcover.source_crs,
                "resolution": config.dems[label].resolution_m,
                "backend": config.backend,
                "study_area": config.study_area,
                "study_area_hashes": {
                    key: value
                    for key, value in input_hashes.items()
                    if key.startswith("study_area:")
                },
                "version": WORKFLOW_VERSION,
            }
        )
        for label in RESOLUTION_ORDER
    }
    audit_path = config.output_dir / "input_crs_audit.csv"
    all_preprocessed = audit_path.is_file() and all(
        _step_valid(manifest, f"preprocess:{label}", preprocess_fingerprints[label])
        for label in RESOLUTION_ORDER
    )
    completed_steps = 0
    skipped_steps = 0
    if all_preprocessed:
        backend_name = str(manifest.data.get("backend", manifest.data.get("preprocessing_backend", config.backend)))
        prepared = {
            label: _load_prepared(config, label, backend_name) for label in RESOLUTION_ORDER
        }
        skipped_steps += 4
    else:
        prepared = prepare_all_inputs(config, manifest)
        backend_name = next(iter(prepared.values())).backend
        manifest.data["backend"] = backend_name
        for label in RESOLUTION_ORDER:
            item = prepared[label]
            _record_step(
                manifest,
                f"preprocess:{label}",
                preprocess_fingerprints[label],
                [
                    item.dem_path,
                    item.landcover_path,
                    *(
                        [item.reporting_mask_path]
                        if item.reporting_mask_path is not None
                        else []
                    ),
                ],
            )
            completed_steps += 1

    results: list[ResolutionRunResult] = []
    failures: list[str] = []
    for label in RESOLUTION_ORDER:
        try:
            result = run_resolution(config, prepared[label], manifest)
            results.append(result)
            completed_steps += result.completed_steps
            skipped_steps += result.skipped_steps
        except Exception as exc:
            failures.append(label)
            trace_dir = config.output_dir / "failures"
            trace_dir.mkdir(parents=True, exist_ok=True)
            trace_path = trace_dir / f"{label}_traceback.txt"
            trace_path.write_text(traceback.format_exc(), encoding="utf-8")
            manifest.data["steps"][f"resolution:{label}"] = {
                "status": "failed",
                "exception_type": type(exc).__name__,
                "message": str(exc),
                "traceback_path": str(trace_path.resolve()),
                "failed_at": _utc_now_iso(),
                "last_completed_step": next(
                    (
                        name
                        for name in reversed(list(manifest.data["steps"]))
                        if name.endswith(f":{label}") and manifest.data["steps"][name].get("status") == "complete"
                    ),
                    None,
                ),
            }
            manifest._write()
            if not config.continue_on_resolution_error:
                manifest.data["status"] = "failed"
                manifest._write()
                raise

    table_paths = _write_summary_tables(config, results)
    comparison_paths: list[Path] = []
    if not failures and len(results) == 4:
        comparison_sources = []
        for result in results:
            for scenario_id in ("fixed_5km2_w1", "adaptive_base"):
                directory = result.scenario_dirs[scenario_id]
                comparison_sources.extend(
                    [directory / "ic.tif", directory / "hotspot_top10.tif"]
                )
        comparison_fp = object_sha256(
            {
                "sources": {str(path): file_sha256(path) for path in comparison_sources},
                "reference_grid": _normalise(prepared["500m"].grid),
                "minimum_fraction": config.common_area_min_fraction,
                "version": WORKFLOW_VERSION,
            }
        )
        comparison_step = "compare:common_grid"
        if _step_valid(manifest, comparison_step, comparison_fp):
            comparison_record = manifest.data["steps"][comparison_step]
            comparison_paths = [Path(item["path"]) for item in comparison_record["files"]]
            skipped_steps += 1
        else:
            try:
                comparison = compare_resolutions(
                    config.output_dir,
                    prepared["500m"],
                    ("fixed_5km2_w1", "adaptive_base"),
                    config.common_area_min_fraction,
                )
            except ValueError as exc:
                status_path = config.output_dir / "common_grid" / "comparison_status.json"
                status = _read_json(status_path) if status_path.exists() else {}
                manifest.data["steps"][comparison_step] = {
                    "status": "failed",
                    "fingerprint": comparison_fp,
                    "message": str(exc),
                    "common_area_status": status,
                    "failed_at": _utc_now_iso(),
                }
                manifest.data["status"] = "failed_comparison"
                manifest._write()
                raise
            comparison_paths = [
                comparison.metrics_path,
                comparison.status_path,
                *comparison.raster_paths,
            ]
            _record_step(
                manifest,
                comparison_step,
                comparison_fp,
                comparison_paths,
            )
            completed_steps += 1
    publication_paths: list[Path] = []
    artifact_failures: list[str] = []
    if not failures and comparison_paths:
        figure_sources = [
            path
            for path in table_paths + comparison_paths
            if path.is_file()
        ]
        figure_fp = object_sha256(
            {
                "sources": {str(path): file_sha256(path) for path in figure_sources},
                "version": WORKFLOW_VERSION,
            }
        )
        figure_step = "publication:figures"
        if _step_valid(manifest, figure_step, figure_fp):
            publication_paths.extend(
                Path(item["path"]) for item in manifest.data["steps"][figure_step]["files"]
            )
            skipped_steps += 1
        else:
            try:
                figure_paths = make_all_figures(config.output_dir)
                publication_paths.extend(figure_paths)
                _record_step(manifest, figure_step, figure_fp, figure_paths)
                completed_steps += 1
            except Exception as exc:
                artifact_failures.append("figures")
                manifest.data["steps"][figure_step] = {
                    "status": "failed",
                    "fingerprint": figure_fp,
                    "exception_type": type(exc).__name__,
                    "message": str(exc),
                    "failed_at": _utc_now_iso(),
                }
                manifest.data["warnings"].append(f"论文图件生成失败：{type(exc).__name__}: {exc}")
                manifest._write()

    selection_table = config.output_dir / "threshold_selection_summary.csv"
    paper_fp = object_sha256(
        {
            "selection": file_sha256(selection_table) if selection_table.is_file() else None,
            "version": WORKFLOW_VERSION,
        }
    )
    paper_step = "publication:paper_materials"
    if _step_valid(manifest, paper_step, paper_fp):
        publication_paths.extend(
            Path(item["path"]) for item in manifest.data["steps"][paper_step]["files"]
        )
        skipped_steps += 1
    else:
        try:
            paper_path = write_paper_materials(config.output_dir)
            publication_paths.append(paper_path)
            _record_step(manifest, paper_step, paper_fp, [paper_path])
            completed_steps += 1
        except Exception as exc:
            artifact_failures.append("paper_materials")
            manifest.data["steps"][paper_step] = {
                "status": "failed",
                "fingerprint": paper_fp,
                "exception_type": type(exc).__name__,
                "message": str(exc),
                "failed_at": _utc_now_iso(),
            }
            manifest.data["warnings"].append(f"论文材料生成失败：{type(exc).__name__}: {exc}")
            manifest._write()

    root_files = table_paths + comparison_paths + publication_paths + [
        config.output_dir / "input_crs_audit.csv",
        resolved_config_path,
    ]
    for item in prepared.values():
        root_files.extend([item.dem_path, item.landcover_path])
        if item.reporting_mask_path is not None:
            root_files.append(item.reporting_mask_path)
    for result in results:
        for directory in result.scenario_dirs.values():
            root_files.extend(path for path in directory.iterdir() if path.is_file())
    manifest.data.update(
        {
            "status": (
                "partial_failure"
                if failures
                else "complete_with_warnings"
                if artifact_failures
                else "complete"
            ),
            "finished_at": _utc_now_iso(),
            "backend": backend_name,
            "completed_steps": completed_steps,
            "skipped_steps": skipped_steps,
            "failed_resolutions": failures,
            "failed_publication_artifacts": artifact_failures,
            "output_files": _file_records(root_files),
        }
    )
    manifest._write()
    return ExperimentResult(
        config.output_dir,
        backend_name,
        completed_steps,
        skipped_steps,
        tuple(failures),
    )


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        try:
            sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError):
            pass
    parser = argparse.ArgumentParser(description="四分辨率 DEM 沉积物连通性补充实验")
    parser.add_argument("--config", required=True, help="多分辨率实验 YAML 配置文件")
    args = parser.parse_args()
    config = load_experiment_config(args.config)
    result = run_experiment(config)
    print(f"输出目录: {result.output_dir}")
    print(f"预处理后端: {result.backend}")
    selection_path = result.output_dir / "threshold_selection_summary.csv"
    if selection_path.exists():
        for row in pd.read_csv(selection_path).to_dict(orient="records"):
            print(
                f"{row['resolution']}: {row['threshold_km2']:.6g} km² "
                f"({row['selection_method']})"
            )
    print(
        f"完成步骤={result.completed_steps}, 跳过步骤={result.skipped_steps}, "
        f"失败分辨率={len(result.failed_resolutions)}"
    )
    print(f"运行清单: {result.output_dir / 'run_manifest.json'}")
    return 1 if result.failed_resolutions else 0


if __name__ == "__main__":
    raise SystemExit(main())
