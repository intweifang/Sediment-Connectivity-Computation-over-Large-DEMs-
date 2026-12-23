# Multi-resolution IC application pipeline

Set `GULLYCONN_DATA_ROOT` to the local raster-data root and `GULLYCONN_OUTPUT_ROOT` to the output root before running. The supplied `config.12scene.*.yml` files use these two environment variables.

本版本对应“基于流向拓扑分层与双向边界状态传递的大范围 DEM 沉积物连通性指数并行计算方法”。已删除多年份、多阻抗情景、拓扑复用和增量更新内容，只保留并完整安排三项核心优化实验：

1. 将 IC 上坡累计重构为流向图拓扑层内并行传播。
2. 将逐像元完整下游路径追踪改为目标区向上游的反向动态递推。
3. 用上坡和下坡双向边界状态传递解决普通分块的路径截断和边界条带误差。

## 1. 输入最简模式

只需要一个米制投影的 DEM：

```bash
python -m pip install -r requirements.txt
python quick_run.py --dem data/dem.tif --output data/ic_output
```

默认行为：

- 未输入权重栅格时，全部有效像元 `W=1`。
- 未输入目标区时，根据汇流面积阈值自动提取河网。
- 默认执行水文填洼，可用 `--no-fill` 关闭。
- 自动运行串行、多线程、传统路径追踪和分块边界对比。

## 2. 配置文件运行

复制 `config.example.yml`，修改 DEM 和输出路径：

```bash
python run_ic.py --config config.city01.yml
```

三市批量运行：

```bash
python run_batch.py --batch batch.example.yml
```

## 3. 权重输入

`input.weight_mode` 支持：

- `auto`：有权重路径时读取栅格，否则 `W=1`。
- `constant`：强制 `W=1`，推荐用于专利性能实验。
- `raster`：读取连续权重栅格。
- `dem_roughness`：从 DEM 生成地形粗糙度权重，适合高分辨率 DTM 辅助试验。

程序要求的是输移权重：数值越大表示泥沙越容易通过。原始阻抗、粗糙度或 Manning n 越大通常表示越难通过，必须先反向转换，不能原样作为 W。

详见 `DATA_PREPARATION_GUIDE.md`。

## 4. IC 计算

- `IC = log10(D_up / D_down)`
- `D_up = W_bar × S_bar × sqrt(A)`
- `D_down = Σ[d_j / (W_j × S_j)]`

坡度为坡度正切值 m/m，面积为 m²，距离为 m。

## 5. 已实现的实验

### 5.1 逐像元路径追踪对比

小 DEM 执行全量完整路径追踪；大 DEM 随机抽样并给出全量时间估计。与反向拓扑递推比较 D_down 的误差和时间。

### 5.2 串行与多线程对比

测试 1、2、4、8 或自定义线程数，输出运行时间、加速比、并行效率、峰值内存以及 IC 的 MAE、RMSE 和最大误差。

### 5.3 普通分块与双向状态传递对比

- 普通独立分块会切断跨块流向。
- 双向边界状态实现会把上坡累计状态写入下游块边界收件箱，并把下坡阻抗状态返回上游块。
- 输出总体误差、块边界带误差、跨块边数量、状态记录数和估算通信量。

## 6. 输出文件

主要栅格：

- `ic.tif`
- `d_up.tif`
- `d_down.tif`
- `flow_accumulation_area_m2.tif`
- `flow_direction_d8_esri.tif`
- `topology_layer.tif`
- `slope_tangent.tif`
- `weight_used.tif`
- `target_used.tif`
- `target_id.tif`
- `diagnostic_code.tif`
- `roughness_index.tif`，仅 `dem_roughness` 模式生成

实验表：

- `thread_and_method_performance.csv`
- `block_boundary_experiment.csv`
- `stage_timing.csv`
- `run_summary.json`

## 7. 诊断码

- 0：正常。
- 1：出口或洼地终点。
- 2：流向循环。
- 3：目标不可达。
- 4：目标区。

若循环或目标不可达像元很多，应检查 DEM 填洼、边界 NoData 和目标河网阈值。

## 8. 推荐实验顺序

1. 一座城市的小裁剪区，`W=1`，确认程序和目标河网合理。
2. 同一裁剪区打开完整路径追踪，验证反向拓扑递推。
3. 城市全幅运行线程和块大小矩阵。
4. 三市批量运行并汇总。
5. 可选：选择一座城市加入土地覆盖权重，展示实际 IC 空间分布。

详见 `EXPERIMENT_PROTOCOL.md`。

## 9. 边界说明

V2 是单机内存版。代码实现了三项核心优化及其对比实验，但不包含 GPU、多节点分布式和真正超出单机内存的异步外存调度。运行前可参考 `run_summary.json` 中的内存估算；超大 DEM 应先降低范围或分辨率，或在后续版本中实现外存调度。

## 10. 四分辨率补充实验一键运行

本版本增加 12.5 m、30 m、90 m、500 m DEM 与 YRCC-LPLC 2022 土地利用的完整实验入口。先复制并修改 `config.multires.example.yml`，再运行：

```bash
python run_multires_experiment.py --config config.multires.yml
```

流程会自动检查和统一投影、对齐土地利用、生成三组 W 权重、客观选择各分辨率汇流面积阈值，并执行固定阈值、自适应阈值、权重敏感性、线程和分块验证。若没有足够证据选出稳定阈值，会明确使用预注册的 5 km² 备用值，不会把该值写成外部河网率定结果。

最终输出还包括：

- 六组 300 dpi PNG/PDF 论文图件；
- 跨分辨率共同 500 m 网格指标；
- 可直接改写的中文方法、限制与参考文献材料；
- 保存输入哈希、完整配置、软件版本和输出哈希的运行清单。

ArcGIS Pro 环境可选择 `backend: arcpy`；普通 Python 环境可选择 `backend: rasterio`。两种后端都由同一套后续 IC 计算与统计流程处理。

### 10.1 重点水土流失区 SHP 与自定义 Albers

如果研究范围是重点水土流失区等专题区，而不是严格的流域边界，推荐在配置中增加 `study_area`。程序读取 SHP 的完整 CRS WKT 作为目标坐标系，因此不会依赖不同软件显示的自定义投影名称。四幅 DEM 和土地利用均强制生成到该目标网格；DEM 使用双线性重采样，土地利用使用最近邻重采样。

程序不会在水文计算前沿专题区边界直接切断流路。默认先保留 SHP 外扩 10 km 的计算区，在缓冲区内完成填洼、流向、汇流和 IC，再把阈值候选统计、最终情景栅格、土地利用面积统计及跨分辨率比较按原始 SHP 多边形精确限制。四幅 DEM 和土地利用必须完整覆盖请求的缓冲区，且其中不能有 NoData 空洞；否则程序停止并指出问题输入，不会把不足 10 km 的范围仍报告成 10 km。缓冲距离可通过 `hydrology_buffer_m` 修改；建议对 5、10、20 km 做边界敏感性检查。原始输入文件不会被修改。

### 10.2 `datetime.now` 报错说明

V1 运行清单曾直接调用 `datetime.now(...)`；当旧运行目录里的导入名称被同名模块覆盖时，会出现 `AttributeError: module 'datetime' has no attribute 'now'`。V1.1 已改为不依赖该名称的 UTC 时间函数。请使用新压缩包完整替换旧代码目录后再运行；已有输入数据和结果目录无需删除，工作流版本变化会自动使旧缓存失效。
