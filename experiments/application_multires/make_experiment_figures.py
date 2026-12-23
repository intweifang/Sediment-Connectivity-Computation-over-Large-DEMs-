from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib import font_manager


RESOLUTION_ORDER = ("12.5m", "30m", "90m", "500m")
FIGURE_STEMS = (
    "threshold_diagnostics",
    "ic_common_scale",
    "ic_quantile_scale",
    "difference_from_30m",
    "runtime_memory",
    "hotspot_overlap",
)


def _configure_plotting() -> None:
    available = {font.name for font in font_manager.fontManager.ttflist}
    preferred = [name for name in ("Microsoft YaHei", "SimHei", "DejaVu Sans") if name in available]
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": preferred or ["DejaVu Sans"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _manifest_hash(output_dir: Path) -> str:
    path = output_dir / "run_manifest.json"
    if not path.exists():
        return "unavailable"
    try:
        return str(json.loads(path.read_text(encoding="utf-8")).get("run_fingerprint", "unavailable"))
    except (OSError, json.JSONDecodeError):
        return "unavailable"


def _save_figure(fig: plt.Figure, figure_dir: Path, stem: str, run_hash: str) -> list[Path]:
    figure_dir.mkdir(parents=True, exist_ok=True)
    png = figure_dir / f"{stem}.png"
    pdf = figure_dir / f"{stem}.pdf"
    common = {"dpi": 300, "bbox_inches": "tight", "facecolor": "white"}
    fig.savefig(
        png,
        **common,
        metadata={"Software": "multires-dem-ic", "RunFingerprint": run_hash},
    )
    fig.savefig(
        pdf,
        **common,
        metadata={
            "Creator": "multires-dem-ic",
            "Subject": f"Run fingerprint: {run_hash}",
            "CreationDate": None,
            "ModDate": None,
        },
    )
    plt.close(fig)
    return [png, pdf]


def _read_raster(path: Path) -> tuple[np.ndarray, tuple[float, float, float, float]]:
    with rasterio.open(path) as source:
        array = source.read(1, masked=True).filled(np.nan).astype(float)
        bounds = source.bounds
    return array, (bounds.left, bounds.right, bounds.bottom, bounds.top)


def _finite_limits(arrays: Iterable[np.ndarray], low: float = 5, high: float = 95) -> tuple[float, float]:
    finite = [array[np.isfinite(array)] for array in arrays if np.any(np.isfinite(array))]
    if not finite:
        return 0.0, 1.0
    values = np.concatenate(finite)
    vmin, vmax = np.percentile(values, [low, high])
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmin == vmax:
        vmin, vmax = float(np.min(values)), float(np.max(values))
    if vmin == vmax:
        delta = max(abs(vmin) * 0.01, 0.5)
        vmin, vmax = vmin - delta, vmax + delta
    return float(vmin), float(vmax)


def _map_panel(
    ax: plt.Axes,
    array: np.ndarray,
    extent: tuple[float, float, float, float],
    title: str,
    *,
    vmin: float,
    vmax: float,
    cmap: str = "viridis",
) -> Any:
    masked = np.ma.masked_invalid(array)
    colour_map = matplotlib.colormaps[cmap].with_extremes(bad="#eeeeee")
    image = ax.imshow(
        masked,
        extent=extent,
        origin="upper",
        interpolation="nearest",
        cmap=colour_map,
        vmin=vmin,
        vmax=vmax,
    )
    ax.set_title(title)
    ax.set_xlabel("Easting (m)")
    ax.set_ylabel("Northing (m)")
    ax.ticklabel_format(style="plain", axis="both", useOffset=False)
    return image


def _plot_threshold_diagnostics(output_dir: Path) -> plt.Figure:
    candidate_path = output_dir / "threshold_candidates.csv"
    selection_path = output_dir / "threshold_selection_summary.csv"
    candidates = pd.read_csv(candidate_path) if candidate_path.exists() else pd.DataFrame()
    selections = pd.read_csv(selection_path) if selection_path.exists() else pd.DataFrame()
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)
    panels = (
        ("drainage_density_km_per_km2", "Drainage density (km km$^{-2}$)"),
        ("t_statistic", "Welch t statistic"),
        ("p_value", "Welch p value"),
    )
    for ax, (column, ylabel) in zip(axes, panels):
        if not candidates.empty and column in candidates:
            for label in RESOLUTION_ORDER:
                part = candidates[candidates["resolution"] == label].sort_values("threshold_km2")
                if not part.empty:
                    ax.plot(part["threshold_km2"], part[column], marker="o", ms=3, label=label)
            if not selections.empty and "threshold_km2" in selections:
                for _, row in selections.iterrows():
                    ax.axvline(float(row["threshold_km2"]), color="#888888", alpha=0.18, lw=0.8)
        else:
            ax.text(0.5, 0.5, "No candidate data", ha="center", va="center", transform=ax.transAxes)
        ax.set_xscale("log")
        ax.set_xlabel("Contributing-area threshold (km$^2$)")
        ax.set_ylabel(ylabel)
        ax.grid(alpha=0.25)
    axes[1].axhspan(-2, 2, color="#4daf4a", alpha=0.10)
    axes[1].axhline(-2, color="#4daf4a", ls="--", lw=0.8)
    axes[1].axhline(2, color="#4daf4a", ls="--", lw=0.8)
    axes[2].axhline(0.05, color="#d73027", ls="--", lw=0.9)
    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False)
    fig.suptitle("Objective channel-threshold diagnostics", y=1.04)
    return fig


def _load_common_ic(output_dir: Path) -> dict[str, tuple[np.ndarray, tuple[float, float, float, float]]]:
    root = output_dir / "common_grid" / "adaptive_base"
    return {label: _read_raster(root / f"{label}_ic_500m.tif") for label in RESOLUTION_ORDER}


def _plot_ic_maps(
    data: dict[str, tuple[np.ndarray, tuple[float, float, float, float]]],
    *,
    common_scale: bool,
) -> plt.Figure:
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True)
    global_limits = _finite_limits([item[0] for item in data.values()])
    last_image = None
    for ax, label in zip(axes.ravel(), RESOLUTION_ORDER):
        array, extent = data[label]
        limits = global_limits if common_scale else _finite_limits([array])
        last_image = _map_panel(ax, array, extent, label, vmin=limits[0], vmax=limits[1])
        if not common_scale:
            fig.colorbar(last_image, ax=ax, shrink=0.78, label="IC")
    if common_scale and last_image is not None:
        fig.colorbar(last_image, ax=list(axes.ravel()), shrink=0.82, label="IC (common 5–95% scale)")
    fig.suptitle("Sediment connectivity on the common 500 m grid")
    return fig


def _plot_differences(data: dict[str, tuple[np.ndarray, tuple[float, float, float, float]]]) -> plt.Figure:
    reference = data["30m"][0]
    labels = ("12.5m", "90m", "500m")
    differences = {label: data[label][0] - reference for label in labels}
    finite = [np.abs(value[np.isfinite(value)]) for value in differences.values() if np.any(np.isfinite(value))]
    limit = float(np.percentile(np.concatenate(finite), 95)) if finite else 1.0
    if not np.isfinite(limit) or limit == 0:
        limit = 1.0
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), constrained_layout=True)
    image = None
    for ax, label in zip(axes, labels):
        image = _map_panel(
            ax,
            differences[label],
            data[label][1],
            f"{label} − 30m",
            vmin=-limit,
            vmax=limit,
            cmap="RdBu_r",
        )
    if image is not None:
        fig.colorbar(image, ax=list(axes), shrink=0.82, label="IC difference")
    fig.suptitle("Resolution effect relative to the 30 m reference")
    return fig


def _plot_runtime_memory(output_dir: Path) -> plt.Figure:
    path = output_dir / "resolution_experiment_summary.csv"
    frame = pd.read_csv(path) if path.exists() else pd.DataFrame()
    fig, ax_time = plt.subplots(figsize=(8.2, 4.7), constrained_layout=True)
    if frame.empty:
        ax_time.text(0.5, 0.5, "No runtime data", ha="center", va="center", transform=ax_time.transAxes)
        return fig
    frame = frame.set_index("resolution").reindex(RESOLUTION_ORDER).reset_index()
    x = np.arange(len(frame))
    times = pd.to_numeric(frame.get("adaptive_end_to_end_seconds"), errors="coerce")
    memory = pd.to_numeric(frame.get("adaptive_peak_rss_mb"), errors="coerce")
    bars = ax_time.bar(x - 0.17, times, width=0.34, color="#377eb8", label="End-to-end time")
    ax_memory = ax_time.twinx()
    line = ax_memory.plot(x + 0.17, memory, color="#e41a1c", marker="o", lw=1.8, label="Peak RSS")[0]
    ax_time.set_xticks(x, frame["resolution"])
    ax_time.set_ylabel("Time (s)")
    ax_memory.set_ylabel("Peak RSS (MB)")
    ax_time.set_xlabel("DEM resolution")
    ax_time.grid(axis="y", alpha=0.25)
    ax_time.legend([bars, line], ["End-to-end time", "Peak RSS"], frameon=False, loc="upper left")
    ax_time.set_title("Runtime and memory by resolution (adaptive/base scenario)")
    return fig


def _plot_hotspot_overlap(output_dir: Path) -> plt.Figure:
    path = output_dir / "cross_resolution_metrics.csv"
    frame = pd.read_csv(path) if path.exists() else pd.DataFrame()
    fig, ax = plt.subplots(figsize=(8.2, 4.7), constrained_layout=True)
    if frame.empty:
        ax.text(0.5, 0.5, "No overlap data", ha="center", va="center", transform=ax.transAxes)
        return fig
    frame = frame[frame["scenario"] == "adaptive_base"].copy()
    frame["resolution"] = frame["comparison"].str.replace("_vs_30m", "", regex=False)
    frame = frame.set_index("resolution").reindex(("12.5m", "90m", "500m")).reset_index()
    x = np.arange(len(frame))
    width = 0.36
    ax.bar(x - width / 2, frame["jaccard"], width, label="Jaccard", color="#4daf4a")
    ax.bar(x + width / 2, frame["recall_vs_30m"], width, label="Recall vs 30m", color="#984ea3")
    ax.set_xticks(x, frame["resolution"])
    ax.set_ylim(0, 1)
    ax.set_ylabel("Overlap metric")
    ax.set_xlabel("Compared resolution")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False)
    ax.set_title("Top-10% IC hotspot agreement on the common grid")
    return fig


def make_all_figures(output_dir: str | Path) -> list[Path]:
    output_dir = Path(output_dir)
    _configure_plotting()
    figure_dir = output_dir / "figures"
    run_hash = _manifest_hash(output_dir)
    data = _load_common_ic(output_dir)
    figures = {
        "threshold_diagnostics": _plot_threshold_diagnostics(output_dir),
        "ic_common_scale": _plot_ic_maps(data, common_scale=True),
        "ic_quantile_scale": _plot_ic_maps(data, common_scale=False),
        "difference_from_30m": _plot_differences(data),
        "runtime_memory": _plot_runtime_memory(output_dir),
        "hotspot_overlap": _plot_hotspot_overlap(output_dir),
    }
    paths: list[Path] = []
    try:
        for stem in FIGURE_STEMS:
            paths.extend(_save_figure(figures[stem], figure_dir, stem, run_hash))
    finally:
        for figure in figures.values():
            plt.close(figure)
    return paths


def _threshold_narrative(rows: list[dict[str, Any]]) -> str:
    if not rows:
        return "尚未运行真实数据，不能填写数值结果。"
    statements: list[str] = []
    for row in rows:
        label = str(row.get("resolution", "未知分辨率"))
        method = str(row.get("selection_method", ""))
        value = row.get("threshold_km2")
        if method == "fallback_fixed_5km2":
            statements.append(
                f"{label} DEM 未形成满足统计判据的稳定候选区间，因此使用预注册的 5 km² 备用值；"
                "该值属于透明的算法回退，不代表现场河网验证结果。"
            )
        elif value is not None and pd.notna(value):
            statements.append(
                f"{label} DEM 采用 {float(value):g} km²，选择方法为 `{method or '未记录'}`。"
            )
        else:
            statements.append(f"{label} DEM 的阈值方法记录为 `{method or '未记录'}`，数值未记录。")
    return "\n\n".join(statements)


def write_paper_materials(
    output_dir: str | Path,
    selection_rows: list[dict[str, Any]] | None = None,
) -> Path:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    selection_path = output_dir / "threshold_selection_summary.csv"
    if selection_rows is None:
        if selection_path.exists():
            selection_rows = pd.read_csv(selection_path).to_dict(orient="records")
        else:
            selection_rows = []
    threshold_text = _threshold_narrative(selection_rows)
    audit_path = output_dir / "input_crs_audit.csv"
    study_area_text = "本次运行未配置专题区矢量掩膜。"
    projection_text = (
        "程序首先检查坐标参考系统；已处于目标米制投影的栅格直接写入统一目标网格，"
        "未定义坐标系的数据仅在配置中明确给出源坐标系后参与转换，其他数据重投影至统一目标坐标系。"
    )
    if audit_path.exists():
        audit = pd.read_csv(audit_path)
        study_rows = (
            audit[audit["input_id"] == "study_area"]
            if "input_id" in audit.columns
            else audit.iloc[0:0]
        )
        if not study_rows.empty:
            buffer_value = pd.to_numeric(
                study_rows.iloc[0].get("hydrology_buffer_m"), errors="coerce"
            )
            buffer_text = f"{float(buffer_value):g} m" if pd.notna(buffer_value) else "已配置距离"
            study_area_text = (
                "重点水土流失区属于专题管理边界而非假定的分水岭。程序读取 SHP 的完整 CRS WKT "
                "作为统一目标投影，在原多边形外扩 "
                f"{buffer_text} 的范围内完成水文拓扑和汇流计算，并在阈值统计、结果统计和制图阶段"
                "按原多边形精确掩膜，"
                "以降低边界截断对汇流路径的影响。"
            )
            projection_text = (
                "程序读取重点水土流失区 SHP 的完整自定义 Albers WKT 作为唯一目标坐标系；"
                "不依据各 DEM 内部显示的投影名称判断是否跳过，而将四幅 DEM 与土地利用均重新写入"
                "统一目标网格。"
            )
    text = f"""# 多分辨率 DEM 沉积物连通性补充实验：论文写作材料

> 本文件由程序根据运行结果生成。数值结果必须以同目录 CSV、GeoTIFF 和 `run_manifest.json` 为准；在真实研究数据运行完成前，不应用示例或合成数据替代论文结果。

## 1. 可直接改写的方法描述

本研究以 12.5 m、30 m、90 m 和 500 m 四种空间分辨率 DEM 及 YRCC-LPLC 2022 土地利用数据为输入。{projection_text} DEM 采用双线性重采样，土地利用采用最近邻重采样，并统一范围、像元原点和栅格对齐方式。

{study_area_text}

缺少可信矢量河网时，沟道起始阈值不以目视吻合为依据，而采用 Tarboton 等（1991）的恒定落差思想：对一组以贡献面积表示的候选阈值提取河网，计算一级河段与高阶河段的高程落差，并以 Welch t 检验评价两组均值差异。程序选择满足预设统计判据且河网密度进入稳定区间的最小阈值；如样本量不足或不存在稳定解，则明确回退到预注册的 5 km² 值，并同时输出相邻阈值敏感性实验。各分辨率均以 km² 而非像元数表达阈值，从而避免把相同像元数误当作相同地貌尺度。

本次运行的阈值记录如下：

{threshold_text}

沉积物连通性指数采用 Borselli 等（2008）提出、Cavalli 等（2013）发展的结构性 IC 框架。土地利用权重 W 表示相对输移通畅程度，值越大表示阻力越小。YRCC-LPLC 类别被重分类为低、基准和高三组权重情景；基准值参考 Zhang 等（2023）在黄土高原小流域 LUCC—沉积物连通性研究中的土地利用参数化思路，并结合 RUSLE-C 的相对量纲设置为预注册参数起点，而非逐类别本地率定值。因此论文中应同时报告三组敏感性结果，不宜把单组 W 解释成实测输沙率。YRCC-LPLC 2022 数据本身的正式引用应以数据下载页随附的作者、版本和 DOI 为准，定稿时补入，不应由程序猜测。

实验包含固定 5 km²、分辨率自适应阈值、W=1、土地利用基准权重及权重上下界情景。所有分辨率的 IC 先以面积平均聚合到实际 500 m 参考网格，再在共同有效区内计算 Spearman 相关、RMSE、MAE、偏差及分位数差异。高值区定义为各情景有效像元 IC 的前 10%，并以 Jaccard 系数和相对 30 m 的召回率评价空间一致性。30 m 仅作为跨分辨率比较参照，不被假定为真值。

## 2. 建议写入结果部分的结构

1. 报告四种分辨率最终阈值、选择状态、候选样本量及是否触发备用值。
2. 对比固定阈值与自适应阈值下 IC 的均值、离散度和高值区范围。
3. 在共同 500 m 网格上报告相对 30 m 的相关、误差和高值区重叠。
4. 报告基准、低和高土地利用权重情景的敏感性范围。
5. 报告运行时间、峰值内存及双向分块结果相对整体拓扑结果的误差。

## 3. 限制与解释边界

- 恒定落差法提供无外部河网条件下可复现的尺度判据，但不等同于河道实地调查；备用值必须按“回退规则”披露。
- 土地利用权重代表相对阻力，不能直接解释为侵蚀率或输沙量；缺少本地观测时应强调不确定性和敏感性。
- 聚合到 500 m 会平滑极值，故原分辨率图用于展示细节，共同网格用于统计比较。
- DEM 来源、垂直精度及水文校正差异可能与分辨率效应混杂，应在数据章节逐一说明。

## 4. 可核查输出

- `threshold_candidates.csv`：全部阈值候选及统计量。
- `threshold_selection_summary.csv`：最终阈值、方法与状态。
- `resolution_experiment_summary.csv`：固定/自适应情景的统计、耗时和内存。
- `cross_resolution_metrics.csv`：共同网格的跨分辨率指标。
- `landcover_weight_summary.csv` 与 `weight_mapping_used.csv`：权重敏感性和实际映射。
- `figures/`：六组 300 dpi PNG/PDF 图件。
- `run_manifest.json`：输入哈希、配置、软件版本、步骤状态和输出哈希。

## 5. 参考文献

1. Tarboton, D. G., Bras, R. L., & Rodríguez-Iturbe, I. (1991). On the extraction of channel networks from digital elevation data. *Hydrological Processes*, 5(1), 81–100. https://doi.org/10.1002/hyp.3360050107
2. Borselli, L., Cassi, P., & Torri, D. (2008). Prolegomena to sediment and flow connectivity in the landscape: A GIS and field numerical assessment. *CATENA*, 75(3), 268–277. https://doi.org/10.1016/j.catena.2008.07.006
3. Cavalli, M., Trevisani, S., Comiti, F., & Marchi, L. (2013). Geomorphometric assessment of spatial sediment connectivity in small Alpine catchments. *Geomorphology*, 188, 31–41. https://doi.org/10.1016/j.geomorph.2012.05.007
4. Crema, S., & Cavalli, M. (2018). SedInConnect: A stand-alone, free and open source tool for the assessment of sediment connectivity. *Computers & Geosciences*, 111, 39–45. https://doi.org/10.1016/j.cageo.2017.10.009
5. Renard, K. G., Foster, G. R., Weesies, G. A., McCool, D. K., & Yoder, D. C. (1997). *Predicting Soil Erosion by Water: A Guide to Conservation Planning with the Revised Universal Soil Loss Equation (RUSLE)*. USDA Agriculture Handbook 703.
6. Panagos, P., Borrelli, P., Meusburger, K., Alewell, C., Lugato, E., & Montanarella, L. (2015). Estimating the soil erosion cover-management factor at the European scale. *Land Use Policy*, 48, 38–50. https://doi.org/10.1016/j.landusepol.2015.05.021
7. Zhang, Q., Qin, W., Ding, L., Cao, W., Xu, H., Liu, Q., & Shi, C. (2023). Impact of land use/cover change (LUCC) on sediment connectivity in small watersheds based on a revised index algorithm. *Geoderma*, 438, 116622. https://doi.org/10.1016/j.geoderma.2023.116622
8. Jenson, S. K., & Domingue, J. O. (1988). Extracting topographic structure from digital elevation data for geographic information system analysis. *Photogrammetric Engineering and Remote Sensing*, 54(11), 1593–1600.
9. Montgomery, D. R., & Foufoula-Georgiou, E. (1993). Channel network source representation using digital elevation models. *Water Resources Research*, 29(12), 3925–3934. https://doi.org/10.1029/93WR02463
"""
    path = output_dir / "PAPER_METHODS_AND_REFERENCES.md"
    path.write_text(text, encoding="utf-8")
    return path


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="生成多分辨率 IC 论文图件和写作材料")
    parser.add_argument("output_dir", help="已完成实验的输出目录")
    arguments = parser.parse_args()
    for generated in make_all_figures(arguments.output_dir):
        print(generated)
    print(write_paper_materials(arguments.output_dir))
