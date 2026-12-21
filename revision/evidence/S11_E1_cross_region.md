# Supplementary Table S11. Second-region (Hailiutu) and Dali-middle 30 m checks

- Hailiutu: HydroBASINS v1c level 8, HYBAS_ID 4080517140, Albers area 2,555.7 km2; Hanjiamao station (109.15E, 38.07N) is 1.47 km inside the boundary. FABDEM covers all 2,839,717 basin cells; the full 2022 YRCC\_LPLC product (the Dali working file is a clipped subset, pixelwise identical in the overlap) covers the basin, so unit-weight and baseline-weight checks are both reported. The station cell is one 30 m cell from a high-accumulation cell draining 2,450.8 km2 (96% of the basin); no outlet snapping or area adjustment was applied.
- Dali middle: preprocessed 30 m grid, 3,201,704 valid cells, 2,881.5 km2.

## Terrain
| domain     |   n_valid_cells |   area_km2 |   elev_min_m |   elev_max_m |   elev_mean_m |   relief_max_minus_min_m |   slope_mean_clipped |   slope_std_clipped |   slope_low_lt_0.005_pct |   slope_mean_raw |   cond_changed_cells |   cond_changed_pct |   cond_change_gt_1e-3_pct |   cond_change_max_m |   cond_change_median_positive_m |   n_target_cells |   target_area_km2 |   drainage_density_targetcell_km_per_km2 |   mean_path_to_target_m |   cross_block_edges_512 |   cross_edge_share_512 |   n_flow_edges |
|:-----------|----------------:|-----------:|-------------:|-------------:|--------------:|-------------------------:|---------------------:|--------------------:|-------------------------:|-----------------:|---------------------:|-------------------:|--------------------------:|--------------------:|--------------------------------:|-----------------:|------------------:|-----------------------------------------:|------------------------:|------------------------:|-----------------------:|---------------:|
| Hailiutu   |         2839717 |     2555.7 |       1022   |       1478.3 |        1269.4 |                    456.3 |               0.0203 |              0.0257 |                   23.049 |           0.0197 |               394884 |              13.91 |                    13.835 |             12.9274 |                        0.423828 |            33552 |             30.2  |                                    0.394 |                  2092.4 |                    7496 |                 0.0026 |        2838801 |
| DaliMiddle |         3201704 |     2881.5 |        581.3 |       1479.9 |        1037.6 |                    898.7 |               0.3738 |              0.1723 |                    0.171 |           0.3738 |                66946 |               2.09 |                     2.089 |             31.1276 |                        1.05963  |            25867 |             23.28 |                                    0.269 |                  1470.1 |                    7754 |                 0.0024 |        3200780 |

## Algorithm comparison (unit weights, 5 km2 area target)

| domain     | method      | width   |     A_max_abs |   F_W_max_abs |   F_S_max_abs |   D_dn_max_abs |     IC_rmse |   IC_max_abs |   lost_reachable |   gained_reachable |
|:-----------|:------------|:--------|--------------:|--------------:|--------------:|---------------:|------------:|-------------:|-----------------:|-------------------:|
| Hailiutu   | M0          | -       | nan           | nan           | nan           |    3.25963e-09 | 2.7009e-16  |  1.77636e-15 |                0 |                  0 |
| Hailiutu   | M2_8threads | -       |   0           |   0           |   2.32831e-10 |    0           | 2.92366e-17 |  8.88178e-16 |                0 |                  0 |
| Hailiutu   | M3          | 256     |   2.4447e+09  |   2.4447e+09  |   4.81225e+07 |    0           | 0.0878378   |  2.71636     |           716186 |                  0 |
| Hailiutu   | M4          | 256     |   0           |   0           |   1.49012e-08 |    0           | 1.12847e-17 |  8.88178e-16 |                0 |                  0 |
| Hailiutu   | M4opt       | 256     |   0           |   0           |   1.49012e-08 |    0           | 1.12847e-17 |  8.88178e-16 |                0 |                  0 |
| Hailiutu   | M3          | 512     |   2.40659e+09 |   2.40659e+09 |   4.59619e+07 |    0           | 0.0624208   |  2.45165     |           405596 |                  0 |
| Hailiutu   | M4          | 512     |   0           |   0           |   1.49012e-08 |    0           | 7.67948e-18 |  8.88178e-16 |                0 |                  0 |
| Hailiutu   | M4opt       | 512     |   0           |   0           |   1.49012e-08 |    0           | 7.67948e-18 |  8.88178e-16 |                0 |                  0 |
| Hailiutu   | M3          | 1024    |   2.0321e+09  |   2.0321e+09  |   3.67652e+07 |    0           | 0.0302117   |  2.41132     |           141588 |                  0 |
| Hailiutu   | M4          | 1024    |   0           |   0           |   9.31323e-10 |    0           | 4.68924e-18 |  8.88178e-16 |                0 |                  0 |
| Hailiutu   | M4opt       | 1024    |   0           |   0           |   9.31323e-10 |    0           | 4.68924e-18 |  8.88178e-16 |                0 |                  0 |
| DaliMiddle | M0          | -       | nan           | nan           | nan           |    1.30967e-10 | 1.88948e-16 |  8.88178e-16 |                0 |                  0 |
| DaliMiddle | M2_8threads | -       |   0           |   0           |   3.72529e-09 |    0           | 1.56232e-17 |  8.88178e-16 |                0 |                  0 |
| DaliMiddle | M3          | 256     |   2.57743e+09 |   2.57743e+09 |   9.689e+08   |    0           | 0.0423868   |  3.38669     |           538934 |                  0 |
| DaliMiddle | M4          | 256     |   0           |   0           |   3.57628e-07 |    0           | 5.98198e-18 |  4.44089e-16 |                0 |                  0 |
| DaliMiddle | M4opt       | 256     |   0           |   0           |   3.57628e-07 |    0           | 5.98198e-18 |  4.44089e-16 |                0 |                  0 |
| DaliMiddle | M3          | 512     |   2.47542e+09 |   2.47542e+09 |   9.33182e+08 |    0           | 0.0280753   |  3.13491     |           321347 |                  0 |
| DaliMiddle | M4          | 512     |   0           |   0           |   5.96046e-08 |    0           | 4.43501e-18 |  4.44089e-16 |                0 |                  0 |
| DaliMiddle | M4opt       | 512     |   0           |   0           |   5.96046e-08 |    0           | 4.43501e-18 |  4.44089e-16 |                0 |                  0 |
| DaliMiddle | M3          | 1024    |   2.44418e+09 |   2.44418e+09 |   9.20755e+08 |    0           | 0.0170167   |  3.13491     |           116602 |                  0 |
| DaliMiddle | M4          | 1024    |   0           |   0           |   5.96046e-08 |    0           | 2.78078e-18 |  4.44089e-16 |                0 |                  0 |
| DaliMiddle | M4opt       | 1024    |   0           |   0           |   5.96046e-08 |    0           | 2.78078e-18 |  4.44089e-16 |                0 |                  0 |

## Hailiutu 30 m to 90 m same-source aggregation (M1 reference)
| grid   | method   |   width |      A_rmse |    F_W_rmse |         F_S_rmse |   D_dn_rmse |     IC_rmse |   A_max_abs |   F_W_max_abs |   F_S_max_abs |   D_dn_max_abs |   IC_max_abs |   lost_reachable |   gained_reachable |
|:-------|:---------|--------:|------------:|------------:|-----------------:|------------:|------------:|------------:|--------------:|--------------:|---------------:|-------------:|-----------------:|-------------------:|
| 90m    | M3       |     512 | 7.17689e+07 | 7.17689e+07 | 906411           |           0 | 0.0375713   | 2.41736e+09 |   2.41736e+09 |   3.09636e+07 |              0 |  1.75133     |            14394 |                  0 |
| 90m    | M4       |     512 | 0           | 0           |      1.09041e-12 |           0 | 6.43542e-18 | 0           |   0           |   1.16415e-10 |              0 |  8.88178e-16 |                0 |                  0 |
| 90m    | M4opt    |     512 | 0           | 0           |      1.09041e-12 |           0 | 6.43542e-18 | 0           |   0           |   1.16415e-10 |              0 |  8.88178e-16 |                0 |                  0 |


## Baseline-weight Hailiutu 30 m check (5 km2 + water target)

| domain   | grid   | method   | width   |   A_max_abs |   F_W_max_abs |   F_S_max_abs |   D_dn_max_abs |     IC_rmse |   IC_max_abs |   lost_reachable |   gained_reachable |
|:---------|:-------|:---------|:--------|------------:|--------------:|--------------:|---------------:|------------:|-------------:|-----------------:|-------------------:|
| Hailiutu | 30m    | M0       | -       | 0           |   0           |   0           |    2.79397e-08 | 3.15789e-16 |  1.77636e-15 |                0 |                  0 |
| Hailiutu | 30m    | M3       | 512     | 2.40659e+09 |   6.25727e+08 |   4.59619e+07 |    0           | 0.105084    |  3.74151     |           401584 |                  0 |
| Hailiutu | 30m    | M4       | 512     | 0           |   2.38419e-07 |   1.49012e-08 |    0           | 2.37945e-17 |  1.77636e-15 |                0 |                  0 |
| Hailiutu | 30m    | M4opt    | 512     | 0           |   2.38419e-07 |   1.49012e-08 |    0           | 2.37945e-17 |  1.77636e-15 |                0 |                  0 |
| Hailiutu | 30m    | M3       | 1024    | 2.0321e+09  |   5.44148e+08 |   3.67652e+07 |    0           | 0.0635174   |  3.74151     |           141228 |                  0 |
| Hailiutu | 30m    | M4       | 1024    | 0           |   2.98023e-08 |   9.31323e-10 |    0           | 1.41347e-17 |  1.77636e-15 |                0 |                  0 |
| Hailiutu | 30m    | M4opt    | 1024    | 0           |   2.98023e-08 |   9.31323e-10 |    0           | 1.41347e-17 |  1.77636e-15 |                0 |                  0 |

Note: M0 uses the shared M1 forward state (A/F_W/F_S) and independent path tracing for D_dn/IC; M4 and M4-opt agree with M1 on all components within floating-point rounding. M3 is the independent-tiling control. The baseline-weight test has 36,177 target cells and 2,765 water cells.
