# E1 第二研究区（海流兔河）与大理河中域 30 m 对照

- 海流兔河：HydroBASINS v1c level 8，HYBAS_ID 4080517140，Albers 面积 2,555.7 km²；FABDEM 30 m 全覆盖（0 NoData）；全幅 2022 YRCC_LPLC 产品（`${GULLYCONN_LANDUSE_ROOT}/2022_landcover.tif`）在流域内 100% 覆盖，与大理河所用 2022 产品在重叠区逐像元一致，故补做了 baseline 权重情景（5 km² + 水体目标，36,177 目标格，2,765 水体格）。
- 大理河中域：result_中流域/preprocessed/30m/dem.tif，valid 3,201,704 格，面积 2,881.5 km²；单位权重、5 km² 面积阈值。
- 两种子区都使用同一口径：Priority-Flood、D8、Horn 坡度 [0.005,10]、ε=1e-6、W=1、area target 5 km²。

## 地形表

| 指标 | 海流兔河 | 大理河中域 |
|---|---:|---:|
| n_valid_cells | 2839717 | 3201704 |
| area_km2 | 2555.7 | 2881.5 |
| elev_min_m | 1022.0 | 581.3 |
| elev_max_m | 1478.3 | 1479.9 |
| elev_mean_m | 1269.4 | 1037.6 |
| relief_max_minus_min_m | 456.3 | 898.7 |
| slope_mean_clipped | 0.0203 | 0.3738 |
| slope_std_clipped | 0.0257 | 0.1723 |
| slope_low_lt_0.005_pct | 23.049 | 0.171 |
| slope_mean_raw | 0.0197 | 0.3738 |
| cond_changed_cells | 394884 | 66946 |
| cond_changed_pct | 13.91 | 2.09 |
| cond_change_gt_1e-3_pct | 13.835 | 2.089 |
| cond_change_max_m | 12.9274 | 31.1276 |
| cond_change_median_positive_m | 0.42382813 | 1.05963135 |
| n_target_cells | 33552 | 25867 |
| target_area_km2 | 30.2 | 23.28 |
| drainage_density_targetcell_km_per_km2 | 0.394 | 0.269 |
| mean_path_to_target_m | 2092.4 | 1470.1 |
| cross_block_edges_512 | 7496 | 7754 |
| cross_edge_share_512 | 0.0026 | 0.0024 |
| n_flow_edges | 2838801 | 3200780 |

## 数值对照（相对 M1）

| 域 | 方法 | 块宽 | A max | F_W max | F_S max | D_dn max | IC max | lost | gained |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Hailiutu | M0 | - |  |  |  | 3.26e-09 | 1.78e-15 | 0 | 0 |
| Hailiutu | M2_8threads | - | 0 | 0 | 2.33e-10 | 0 | 8.88e-16 | 0 | 0 |
| Hailiutu | M3 | 256 | 2.44e+09 | 2.44e+09 | 4.81e+07 | 0 | 2.72 | 716186 | 0 |
| Hailiutu | M4 | 256 | 0 | 0 | 1.49e-08 | 0 | 8.88e-16 | 0 | 0 |
| Hailiutu | M4opt | 256 | 0 | 0 | 1.49e-08 | 0 | 8.88e-16 | 0 | 0 |
| Hailiutu | M3 | 512 | 2.41e+09 | 2.41e+09 | 4.6e+07 | 0 | 2.45 | 405596 | 0 |
| Hailiutu | M4 | 512 | 0 | 0 | 1.49e-08 | 0 | 8.88e-16 | 0 | 0 |
| Hailiutu | M4opt | 512 | 0 | 0 | 1.49e-08 | 0 | 8.88e-16 | 0 | 0 |
| Hailiutu | M3 | 1024 | 2.03e+09 | 2.03e+09 | 3.68e+07 | 0 | 2.41 | 141588 | 0 |
| Hailiutu | M4 | 1024 | 0 | 0 | 9.31e-10 | 0 | 8.88e-16 | 0 | 0 |
| Hailiutu | M4opt | 1024 | 0 | 0 | 9.31e-10 | 0 | 8.88e-16 | 0 | 0 |
| DaliMiddle | M0 | - |  |  |  | 1.31e-10 | 8.88e-16 | 0 | 0 |
| DaliMiddle | M2_8threads | - | 0 | 0 | 3.73e-09 | 0 | 8.88e-16 | 0 | 0 |
| DaliMiddle | M3 | 256 | 2.58e+09 | 2.58e+09 | 9.69e+08 | 0 | 3.39 | 538934 | 0 |
| DaliMiddle | M4 | 256 | 0 | 0 | 3.58e-07 | 0 | 4.44e-16 | 0 | 0 |
| DaliMiddle | M4opt | 256 | 0 | 0 | 3.58e-07 | 0 | 4.44e-16 | 0 | 0 |
| DaliMiddle | M3 | 512 | 2.48e+09 | 2.48e+09 | 9.33e+08 | 0 | 3.13 | 321347 | 0 |
| DaliMiddle | M4 | 512 | 0 | 0 | 5.96e-08 | 0 | 4.44e-16 | 0 | 0 |
| DaliMiddle | M4opt | 512 | 0 | 0 | 5.96e-08 | 0 | 4.44e-16 | 0 | 0 |
| DaliMiddle | M3 | 1024 | 2.44e+09 | 2.44e+09 | 9.21e+08 | 0 | 3.13 | 116602 | 0 |
| DaliMiddle | M4 | 1024 | 0 | 0 | 5.96e-08 | 0 | 4.44e-16 | 0 | 0 |
| DaliMiddle | M4opt | 1024 | 0 | 0 | 5.96e-08 | 0 | 4.44e-16 | 0 | 0 |


## Baseline-weight Hailiutu 30 m

| method   | width   |   A_max_abs |   F_W_max_abs |   F_S_max_abs |   D_dn_max_abs |   IC_max_abs |   lost_reachable |   gained_reachable |
|:---------|:--------|------------:|--------------:|--------------:|---------------:|-------------:|-----------------:|-------------------:|
| M0       | -       | 0           |   0           |   0           |    2.79397e-08 |  1.77636e-15 |                0 |                  0 |
| M3       | 512     | 2.40659e+09 |   6.25727e+08 |   4.59619e+07 |    0           |  3.74151     |           401584 |                  0 |
| M4       | 512     | 0           |   2.38419e-07 |   1.49012e-08 |    0           |  1.77636e-15 |                0 |                  0 |
| M4opt    | 512     | 0           |   2.38419e-07 |   1.49012e-08 |    0           |  1.77636e-15 |                0 |                  0 |
| M3       | 1024    | 2.0321e+09  |   5.44148e+08 |   3.67652e+07 |    0           |  3.74151     |           141228 |                  0 |
| M4       | 1024    | 0           |   2.98023e-08 |   9.31323e-10 |    0           |  1.77636e-15 |                0 |                  0 |
| M4opt    | 1024    | 0           |   2.98023e-08 |   9.31323e-10 |    0           |  1.77636e-15 |                0 |                  0 |
