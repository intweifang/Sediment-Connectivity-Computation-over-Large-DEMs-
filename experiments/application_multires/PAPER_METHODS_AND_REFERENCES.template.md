# 多分辨率 DEM 沉积物连通性补充实验模板

此模板用于论文定稿前的人工核对。正式运行后，程序会在输出目录生成包含实际阈值记录的 `PAPER_METHODS_AND_REFERENCES.md`，并保留全部 CSV、图件及运行清单作为依据。

## 方法写作要点

- 数据：12.5 m、30 m、90 m、500 m DEM 与 YRCC-LPLC 2022 土地利用。
- 投影：统一到配置指定的米制投影；连续 DEM 使用双线性重采样，分类土地利用使用最近邻重采样。
- 阈值：依据 Tarboton 等（1991）的恒定落差思想，对贡献面积候选值进行 Welch t 检验及河网密度稳定性判断。
- 回退：候选样本不足或无稳定解时，使用预注册的 5 km² 备用值，并明确披露为算法回退而非河网观测率定。
- 权重：按 YRCC-LPLC 类别映射为低、基准、高三组相对输移权重，参考 Zhang 等（2023）的黄土高原 LUCC—连通性参数化思路；基准值是预注册的文献参数起点，不是本地率定值。
- 比较：原分辨率用于空间展示；统计比较统一聚合到实际 500 m 网格，并以 30 m 作为参照而非真值。
- 专题区边界：以重点水土流失区 SHP 的自定义 Albers WKT 为目标 CRS；四幅 DEM 与土地利用完整覆盖外扩缓冲区后，在缓冲区内计算水文拓扑，在原多边形内完成阈值统计并精确掩膜最终结果，同时报告缓冲距离。

## 结果占位（不得用示例数值填充）

1. 四分辨率阈值及选择状态：以 `threshold_selection_summary.csv` 为准。
2. 固定/自适应阈值结果：以 `resolution_experiment_summary.csv` 为准。
3. 跨分辨率误差和相关：以 `cross_resolution_metrics.csv` 为准。
4. 权重敏感性：以 `landcover_weight_summary.csv` 为准。
5. 图件：以 `figures/` 下六组 PNG/PDF 为准。

## 核心参考文献

1. Tarboton, D. G., Bras, R. L., & Rodríguez-Iturbe, I. (1991). *Hydrological Processes*, 5(1), 81–100. https://doi.org/10.1002/hyp.3360050107
2. Borselli, L., Cassi, P., & Torri, D. (2008). *CATENA*, 75(3), 268–277. https://doi.org/10.1016/j.catena.2008.07.006
3. Cavalli, M., Trevisani, S., Comiti, F., & Marchi, L. (2013). *Geomorphology*, 188, 31–41. https://doi.org/10.1016/j.geomorph.2012.05.007
4. Crema, S., & Cavalli, M. (2018). *Computers & Geosciences*, 111, 39–45. https://doi.org/10.1016/j.cageo.2017.10.009
5. Renard, K. G., et al. (1997). *USDA Agriculture Handbook 703*.
6. Panagos, P., et al. (2015). *Land Use Policy*, 48, 38–50. https://doi.org/10.1016/j.landusepol.2015.05.021
7. Zhang, Q., Qin, W., Ding, L., Cao, W., Xu, H., Liu, Q., & Shi, C. (2023). *Geoderma*, 438, 116622. https://doi.org/10.1016/j.geoderma.2023.116622

YRCC-LPLC 2022 数据产品的作者、版本和 DOI 请从实际下载页面抄录后补入，避免引用到同名或不同版本数据。
