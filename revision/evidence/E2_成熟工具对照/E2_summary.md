# E2 PyGeoprocessing 对照结果

- 版本：PyGeoprocessing 2.4.12；Python 3.11.11；ArcGIS Pro GDAL 3.10.2e（导入前将 osgeo.gdal.__version__ 由 3.10.2e 规范为 3.10.2；本地安装到 E2/site-packages；为加载 Cython 扩展额外提供 gdal.dll）。
- 同图、同目标：使用本文 D8 图编码为 PyGeoprocessing 方向（0=E,1=NE,2=N,3=NW,4=W,5=SW,6=S,7=SE；点外流/出界用 255 NoData；receiver=-1 用流向域外表示根）。无内部汇点（interior_sinks=0）。
- A/F_W/F_S 用 flow_accumulation_d8（权重=格面积、格面积×W、格面积×S；含本格）；D_dn 用 distance_to_channel_d8（权重=link_distance/max(WS,ε)，因为在提供权重栅格时距离直接采用权重、不再乘斜边 √2；通道格输出 0）。
- IC 为由 PyGeoprocessing 的 A、F_W、F_S、D_dn 按本文公式合成，属于外部组件核查，不是独立端到端 IC 实现。

| 案例 | 分量 | n_common | RMSE | max abs | 秒(含I/O) |
|---|---|---:|---:|---:|---:|
| dali_small_30m_w1 | A | 1362639 | 0 | 0 | 0.5488147999858484 |
| dali_small_30m_w1 | F_W | 1362639 | 0 | 0 | 0.5292174000060186 |
| dali_small_30m_w1 | F_S | 1362639 | 9.23e-09 | 5.96e-07 | 0.5715176000085194 |
| dali_small_30m_w1 | D_dn | 1342842 | 0 | 0 | 0.4194984000059776 |
| dali_small_30m_w1 | IC | 1331858 | 4.46e-17 | 8.88e-16 | nan |
| dali_small_30m_base | A | 1362639 | 0 | 0 | 0.5308505999855697 |
| dali_small_30m_base | F_W | 1362639 | 0 | 0 | 0.5427821000048425 |
| dali_small_30m_base | F_S | 1362639 | 9.23e-09 | 5.96e-07 | 0.5715437000035308 |
| dali_small_30m_base | D_dn | 1342842 | 0 | 0 | 0.4215843999991193 |
| dali_small_30m_base | IC | 1331858 | 6.1e-17 | 8.88e-16 | nan |
| hailiutu_30m_w1 | A | 2839717 | 0 | 0 | 1.1445298999897204 |
| hailiutu_30m_w1 | F_W | 2839717 | 0 | 0 | 1.1377755999856165 |
| hailiutu_30m_w1 | F_S | 2839717 | 2.28e-09 | 1.94e-07 | 1.222509799990803 |
| hailiutu_30m_w1 | D_dn | 2762322 | 0 | 0 | 0.8965515999880154 |
| hailiutu_30m_w1 | IC | 2728770 | 8.15e-17 | 8.88e-16 | nan |

- 可达像元：大理河小域 M1/PyGP 均 1,342,842；海流兔 2,762,322；lost/gained 均为 0。
- 小图测试：flow_accumulation 含本格（如权重 10,20,30,40 的链结果为 10,30,60,100）；无权重距离含对角 √2；带权重距离为当前格权重和（斜边因子不再另乘）；通道格吸收（0）；目标在第一个进入的通道处停止；流向平面测试内部格为 7（SE）。
- 备注：F_S 的微小差异（最大 5.96×10⁻⁷ m²）来自浮点求和/权重表示；A、F_W、D_dn 完全一致；IC 最大差 8.88×10⁻¹⁶。
