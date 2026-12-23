from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd


DEFAULT_WEIGHTS: dict[str, dict[int, float]] = {
    "low": {1: 0.200, 2: 0.040, 3: 0.040, 4: 0.040, 5: 1.000, 7: 0.800, 8: 0.100},
    "base": {1: 0.327, 2: 0.090, 3: 0.085, 4: 0.101, 5: 1.000, 7: 1.000, 8: 0.200},
    "high": {1: 0.450, 2: 0.140, 3: 0.140, 4: 0.140, 5: 1.000, 7: 1.000, 8: 0.300},
}

CLASS_NAMES = {
    1: "耕地",
    2: "林地",
    3: "灌丛",
    4: "草地",
    5: "水体",
    6: "冰雪",
    7: "裸地",
    8: "不透水面",
}

GEODERMA_DOI = "10.1016/j.geoderma.2023.116622"
BORSELLI_DOI = "10.1016/j.catena.2008.07.006"


@dataclass(frozen=True)
class WeightBuildResult:
    weights: dict[str, np.ndarray]
    analysis_valid: np.ndarray
    water_mask: np.ndarray
    ice_mask: np.ndarray
    class_counts: dict[int, int]


def _resolved_mapping(
    mapping_overrides: dict[str, dict[int, float]] | None,
) -> dict[str, dict[int, float]]:
    mapping = {name: values.copy() for name, values in DEFAULT_WEIGHTS.items()}
    for scenario, overrides in (mapping_overrides or {}).items():
        if scenario not in mapping:
            raise ValueError(f"未知权重情景：{scenario}")
        for code, value in overrides.items():
            code_int = int(code)
            weight = float(value)
            if code_int not in range(1, 9):
                raise ValueError(f"土地覆盖编码必须位于 1..8：{code_int}")
            if not 0 < weight <= 1:
                raise ValueError(f"权重必须位于 (0, 1]：{scenario}/{code_int}")
            if code_int == 6:
                raise ValueError("冰雪权重由 ice_policy 和 ice_weight 控制。")
            mapping[scenario][code_int] = weight
    return mapping


def _validate_classes(classes: np.ndarray, valid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(classes, dtype=np.float64)
    valid_mask = np.asarray(valid, dtype=bool)
    if values.shape != valid_mask.shape:
        raise ValueError("土地覆盖数组与有效区掩膜形状不一致。")
    finite_valid = valid_mask & np.isfinite(values)
    present = values[finite_valid]
    bad_mask = (np.rint(present) != present) | (present < 1) | (present > 8)
    if np.any(bad_mask):
        bad_values, counts = np.unique(present[bad_mask], return_counts=True)
        details = "；".join(f"{float(v)} 出现 {int(n)} 次" for v, n in zip(bad_values, counts))
        raise ValueError(f"存在未映射或非整数土地覆盖编码：{details}")
    codes = np.zeros(values.shape, dtype=np.int16)
    codes[finite_valid] = np.rint(values[finite_valid]).astype(np.int16)
    return codes, finite_valid


def build_weight_scenarios(
    classes: np.ndarray,
    valid: np.ndarray,
    ice_policy: str = "exclude",
    ice_weight: float = 0.001,
    mapping_overrides: dict[str, dict[int, float]] | None = None,
    reporting_mask: np.ndarray | None = None,
) -> WeightBuildResult:
    codes, finite_valid = _validate_classes(classes, valid)
    policy = str(ice_policy).strip().lower()
    if policy not in {"exclude", "minimum_weight"}:
        raise ValueError("ice_policy 只能是 exclude 或 minimum_weight。")
    if policy == "minimum_weight" and not 0 < float(ice_weight) <= 1:
        raise ValueError("ice_weight 必须位于 (0, 1]。")

    mapping = _resolved_mapping(mapping_overrides)
    water_mask = finite_valid & (codes == 5)
    ice_mask = finite_valid & (codes == 6)
    analysis_valid = finite_valid.copy()
    if policy == "exclude":
        analysis_valid[ice_mask] = False

    weights: dict[str, np.ndarray] = {}
    for scenario, values in mapping.items():
        weight = np.full(codes.shape, np.nan, dtype=np.float64)
        for code, value in values.items():
            weight[finite_valid & (codes == code)] = value
        if policy == "minimum_weight":
            weight[ice_mask] = float(ice_weight)
        weight[~analysis_valid] = np.nan
        weights[scenario] = weight

    if reporting_mask is None:
        reporting_valid = finite_valid
    else:
        report = np.asarray(reporting_mask, dtype=bool)
        if report.shape != finite_valid.shape:
            raise ValueError("reporting_mask 与土地覆盖数组形状不一致。")
        reporting_valid = finite_valid & report
    class_counts = {
        code: int(np.count_nonzero(reporting_valid & (codes == code)))
        for code in range(1, 9)
    }
    return WeightBuildResult(
        weights=weights,
        analysis_valid=analysis_valid,
        water_mask=water_mask,
        ice_mask=ice_mask,
        class_counts=class_counts,
    )


def merge_water_target(
    stream_target: np.ndarray,
    water_mask: np.ndarray,
    valid: np.ndarray,
) -> np.ndarray:
    stream = np.asarray(stream_target, dtype=bool)
    water = np.asarray(water_mask, dtype=bool)
    valid_mask = np.asarray(valid, dtype=bool)
    if stream.shape != water.shape or stream.shape != valid_mask.shape:
        raise ValueError("河网、水体和有效区掩膜形状必须一致。")
    return (stream | water) & valid_mask


def weight_mapping_frame(
    mapping_overrides: dict[str, dict[int, float]] | None = None,
) -> pd.DataFrame:
    mapping = _resolved_mapping(mapping_overrides)
    treatments = {
        1: "weighted_surface",
        2: "weighted_surface",
        3: "weighted_surface",
        4: "weighted_surface",
        5: "union_with_target",
        6: "exclude",
        7: "weighted_surface",
        8: "weighted_surface",
    }
    bases: dict[int, tuple[str, str]] = {
        1: ("黄土高原 LUCC—连通性研究的土地利用参数起点；需做敏感性分析", GEODERMA_DOI),
        2: ("黄土高原 LUCC—连通性研究的土地利用参数起点；需做敏感性分析", GEODERMA_DOI),
        3: ("黄土高原 LUCC—连通性研究的土地利用参数起点；需做敏感性分析", GEODERMA_DOI),
        4: ("黄土高原 LUCC—连通性研究的土地利用参数起点；需做敏感性分析", GEODERMA_DOI),
        5: ("水体并入输移目标；权重仅保持数值完整", BORSELLI_DOI),
        6: ("默认从分析有效区排除", ""),
        7: ("裸地高通畅度假设；以 1.0 为上限并做敏感性分析", GEODERMA_DOI),
        8: ("不透水面相对输移权重的预设范围；需做敏感性分析", GEODERMA_DOI),
    }
    rows: list[dict[str, Any]] = []
    for code in range(1, 9):
        basis, reference = bases[code]
        rows.append(
            {
                "code": code,
                "class_cn": CLASS_NAMES[code],
                "weight_low": mapping["low"].get(code, np.nan),
                "weight_base": mapping["base"].get(code, np.nan),
                "weight_high": mapping["high"].get(code, np.nan),
                "default_treatment": treatments[code],
                "parameter_basis": basis,
                "reference_doi": reference,
            }
        )
    return pd.DataFrame(rows)


def landcover_area_frame(result: WeightBuildResult, cell_area_m2: float) -> pd.DataFrame:
    if cell_area_m2 <= 0:
        raise ValueError("cell_area_m2 必须大于 0。")
    total = sum(result.class_counts.values())
    rows = []
    for code in range(1, 9):
        count = result.class_counts.get(code, 0)
        rows.append(
            {
                "code": code,
                "class_cn": CLASS_NAMES[code],
                "cell_count": count,
                "area_km2": count * cell_area_m2 / 1_000_000.0,
                "area_fraction": count / total if total else np.nan,
            }
        )
    return pd.DataFrame(rows)
