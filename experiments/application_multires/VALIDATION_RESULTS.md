# V2 合成 DEM 验证结果

测试数据为 192×192 像元、30 m 分辨率的人工坡面—谷地 DEM，主实验权重为 W=1，目标区由 2 km² 汇流面积阈值自动提取。

## 数值一致性

| 对比 | MAE | RMSE | 最大绝对误差 |
|---|---:|---:|---:|
| 串行拓扑 vs 4线程拓扑 | 7.30×10⁻²⁰ | 5.70×10⁻¹⁸ | 4.44×10⁻¹⁶ |
| 串行拓扑 vs 显式双向边界状态传递 | 8.52×10⁻²⁰ | 5.93×10⁻¹⁸ | 4.44×10⁻¹⁶ |

上述差异属于浮点加法顺序导致的机器精度误差。

## 普通分块边界误差

采用 48×48 像元独立分块并切断跨块流向后，块边界 4 像元带内：

- MAE = 0.3792
- RMSE = 0.4917
- 最大绝对误差 = 1.8320

同一块大小下，显式双向边界状态传递记录了 955 条上坡跨块状态和 949 条有效下坡返回状态，并保持与全幅串行结果一致。

这些数值仅用于程序回归测试，实际专利实验必须使用用户三座城市 DEM 和真实硬件重新统计。

## 四分辨率流程验收（2026-09-20）

运行环境：Python 3.12.13、NumPy 2.5.3、SciPy 1.18.1、Rasterio 1.5.1、Numba 0.67.0、Matplotlib 3.11.2。当前 Codex Python 环境没有 ArcPy，因此 ArcPy 冒烟测试被正常跳过；应在 ArcGIS Pro Python 环境中单独执行相同测试。

执行命令：

```powershell
$env:PYTHONPATH=(Get-Location).Path
.\.venv\Scripts\python.exe -m pytest tests\test_multires_end_to_end.py -q -m "not arcpy"
.\.venv\Scripts\python.exe -m pytest tests -q -m "not arcpy"
.\.venv\Scripts\python.exe tests\test_synthetic.py
```

验收结果：端到端测试 1 项通过（22.79 s）；最终完整 pytest 回归 45 项通过、1 项跳过（85.54 s）；旧版人工 DEM 数值验证通过，命令行帮助和模块编译检查也通过。串行/并行最大绝对 IC 误差与串行/双向边界状态传递最大绝对 IC 误差均为 `4.440892098500626e-16`。

端到端合成数据为 EPSG:32649 下 5 km × 5 km 解析坡面—谷地，包含 12.5 m、30 m、90 m、500 m 四个 DEM 以及全部 1–8 类 YRCC 编码；冰雪类面积为 0.23%。该次临时验收输出位于：

```text
%TEMP%\pytest-of-WFang\pytest-25\test_full_synthetic_experiment0\results
```

合成数据阈值选择记录：

| 分辨率 | 阈值（km²） | 方法 | 状态 |
|---|---:|---|---|
| 12.5 m | 0.5 | constant_stream_drop | selected |
| 30 m | 1.0 | constant_stream_drop | selected |
| 90 m | 0.25 | constant_stream_drop | selected |
| 500 m | 1.4369117009474022 | piecewise_change_point | constant_drop_not_met |

合成流程成功生成所有根目录表格、两类共同网格比较、六组 PNG/PDF 图件、中文论文方法材料和完整运行清单。上述阈值只用于软件验收，不得用于实际研究区解释。真实 12.5 m、30 m、90 m、500 m 结果仍未计算；只有在用户实际栅格路径写入配置并完成运行后，才可填写论文的数值结果。

## V1.1 研究区 SHP 与运行错误修复验收（2026-09-20）

- 完整回归：57 项通过、1 项跳过，用时 101.17 s。
- 已复现并修复 `AttributeError: module 'datetime' has no attribute 'now'`；运行清单时间戳不再依赖可能被同名模块覆盖的 `datetime` 名称。
- 已验证 SHP CRS 优先、缓冲水文域与精确报告域分离、最终情景栅格掩膜、阈值统计精确域限制、共同 500 m 输出掩膜、NoData 持久化和带点号 SHP 侧文件哈希。
- ArcPy 单元测试验证目标 WKT 通过 `SpatialReference.loadFromString` 传递，处理范围引用带目标 CRS 的 snap 栅格，而非无空间参考的裸坐标字符串。
- 唯一跳过项是需要本机 ArcGIS Pro 与 ArcPy 授权的真实地理坐标栅格到自定义 Albers 的集成测试；该测试已包含在 `tests/test_arcpy_smoke.py` 中，交付包可在目标环境直接执行。
