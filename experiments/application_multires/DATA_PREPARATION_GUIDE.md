# IC 实验输入数据准备说明

## 1. 只有 DEM 时如何运行

代码只要求 DEM。未提供权重时自动使用 `W=1`；未提供目标区时根据汇流面积阈值自动提取河网。因此，最简单的专利实验只需要：

```bash
python quick_run.py --dem data/dem.tif --output data/ic_output
```

这种设置最适合验证计算方法，因为权重不会干扰串行、并行和分块边界对比。

## 2. DEM 要求

- GeoTIFF 单波段高程数据。
- 使用米制投影坐标系，不能直接使用经纬度栅格。
- 像元应为北向上规则网格，不应含旋转仿射项。
- 尽量裁剪到研究区并清理异常值。
- `fill_depressions: true` 时程序执行 Priority-Flood 水文校正；数据很大且内存不足时，应先在 ArcGIS、QGIS、WhiteboxTools 或 GRASS 中填洼，再将该参数改为 `false`。

建议先用一个较小裁剪区试跑，再运行完整城市 DEM。

## 3. 权重 W 的含义

程序输入的是“泥沙输移权重”而不是原始阻力值：

- `W` 越大，表示地表越利于径流和泥沙通过，下坡阻抗越小。
- `W` 越小，表示植被、粗糙度或工程措施的阻碍越强，下坡阻抗越大。
- `W` 必须大于 0，推荐约束到 `0.001~1`。

若手上是“阻抗”或“Manning n”等越大越难通过的指标，不能直接输入。可先转换为：

- 反向标准化：`W = 1 - R_norm`
- 倒数型转换：`W = 1 / (1 + R_norm)`

其中 `R_norm` 应先归一化到 `0~1`。

## 4. 三种权重方案

### 4.1 W=1：专利主实验首选

配置：

```yaml
input:
  weight_mode: constant
  weight: null
```

用途：验证逐像元路径追踪、拓扑递推、多线程和双向边界状态传递。它只反映地形控制下的潜在连通性，不用于解释土地覆盖差异。

### 4.2 土地覆盖或植被权重：真实应用首选

适合 10~30 m 城市或流域 DEM。步骤如下：

1. 准备土地覆盖分类栅格，例如 Copernicus/ESA 10 m 土地覆盖、当地土地利用调查或遥感分类结果。
2. 根据研究对象将各类别赋为 `0~1` 的输移权重。
3. 使用 `build_weight_from_landcover.py` 对齐并重分类：

```bash
python build_weight_from_landcover.py \
  --dem data/dem.tif \
  --landcover data/landcover.tif \
  --mapping landcover_mapping.example.csv \
  --output data/weight.tif
```

4. 在实验配置中设置：

```yaml
input:
  weight_mode: raster
  weight: "data/weight.tif"
```

`landcover_mapping.example.csv` 只提供起点值，不应直接当成最终论文参数。正式取值应结合当地植被、耕作、道路和工程措施调整，并进行敏感性检查。

### 4.3 DEM 粗糙度权重：只有高分辨率 DTM 时可选

配置：

```yaml
input:
  weight_mode: dem_roughness
  weight: null
parameters:
  roughness_window_pixels: 5
```

程序从 DEM 残差地形的局部标准差计算粗糙度 RI，再转换为 `W=1-RI_norm`。该方法不需要外部数据，但更适合约 0.5~2.5 m 的裸地 DTM。若 DEM 为 10 m、30 m 或更粗，粗糙度容易表示宏观地形而非真实地表阻力，建议主实验仍使用 `W=1`，真实应用改用土地覆盖权重。

## 5. 目标区如何准备

### 5.1 自动河网：最方便

不提供 `input.target`，代码根据汇流面积自动提取目标河网：

```yaml
input:
  target: null
parameters:
  target_area_threshold_km2: 5.0
```

运行后检查 `target_used.tif`：

- 河网过密：增大阈值，例如 5 改为 10 或 20 km²。
- 河网过稀：减小阈值，例如 5 改为 1 或 2 km²。

三个城市应先根据河网密度选定一个统一阈值，或在报告中说明各城市阈值及原因。

### 5.2 外部河网或沟道

可从当地水系数据、遥感解译、OpenStreetMap 或水文数据库获得河网矢量。在 QGIS/ArcGIS 中：

1. 将河网投影到 DEM 坐标系。
2. 按 DEM 的范围、像元大小和栅格对齐方式进行栅格化。
3. 河网像元赋值 1，其他像元赋值 0 或 NoData。
4. 配置 `input.target` 指向该栅格。

代码会自动将目标栅格重投影和对齐，但提前对齐更容易检查质量。

## 6. 三市数据文件建议

```text
city_01/
  dem_filled.tif
  weight.tif          # 可选
  target.tif          # 可选
  config.city01.yml
city_02/
  ...
city_03/
  ...
batch.yml
```

先用 `W=1 + 自动河网` 完成三市算法性能实验；确认无循环、目标不可达比例合理后，再选择一座城市补充土地覆盖权重应用图。

## 7. 本研究四分辨率数据的准备

推荐使用如下目录，并在 `config.multires.yml` 中填写绝对路径：

```text
study_data/
  dem_12_5m.tif
  dem_30m.tif
  dem_90m.tif
  dem_500m.tif
  yrcc_lplc_2022.tif
  config.multires.yml
```

程序对每个输入先读取 CRS。已有米制投影且与目标 CRS 一致时不重复投影；已定义但不一致时进行重投影；CRS 缺失时必须在配置的 `source_crs` 中明确填写其真实坐标系，禁止仅凭文件名猜测。四个 DEM 必须覆盖同一研究区，土地利用至少应覆盖它们的交集。

YRCC-LPLC 编码按 `weight_mapping_used.csv` 记录。默认把水体作为 IC 下坡目标，把冰雪类排除出分析域；若研究区确需保留冰雪，必须在配置中显式修改策略和权重。所有默认 W 都是可复现实验的文献参数起点，正式解释必须结合低—基准—高三组敏感性结果。

汇流阈值使用贡献面积（km²）而不是像元数。这样同一个物理尺度在 12.5 m、30 m、90 m 与 500 m 网格上分别换算为不同像元数。阈值选择诊断、最终选择及备用值触发原因分别保存在 `threshold_candidates.csv` 和 `threshold_selection_summary.csv` 中。

## 8. 重点水土流失区 SHP 的推荐处理

重点水土流失区属于专题边界，不一定与分水岭重合。若在流向和汇流计算前按边界硬裁剪，区外汇入路径会被切断，可能系统性改变边界附近的河网和 IC。因此程序采用“缓冲计算、精确报告”的两级范围：

1. 读取 SHP 的 CRS WKT，并检查它是否为米制投影；可直接使用自定义黄土高原 Albers。
2. 以 SHP 外扩范围限制读取和重投影区域，所有输入只重采样一次到最终目标网格。
3. 在缓冲区内完成水文计算。
4. 最终情景栅格、面积统计和共同网格比较按原始 SHP 多边形精确掩膜。

默认缓冲为 10 km。四幅 DEM 和土地利用必须完整覆盖该缓冲区，且缓冲区内不能存在 NoData 空洞；否则程序明确停止，不会静默缩小实际缓冲范围。该距离可以降低但不能数学上彻底消除专题边界造成的水文截断；正式论文建议补充 5、10、20 km 缓冲敏感性，或在条件允许时使用覆盖完整上游汇水区的 DEM。汇流拓扑和累积面积在缓冲区内计算，但阈值候选统计、最终情景栅格、土地利用面积统计及共同网格比较均限制在原 SHP 多边形内。若 SHP 的 `.prj` 缺失，必须在 `study_area.source_crs` 中提供真实 WKT/EPSG/PROJ 定义。仅知道投影名称不足以可靠重投影。
