# Supplementary Table S12. PyGeoprocessing 2.4.12 component and SedInConnect 3.2 tool-level comparisons

- Same D8 graph and target; A/F_W/F_S via flow_accumulation_d8 (weight includes the cell itself); D_dn via distance_to_channel_d8 with weight = link_distance/max(W*S,eps) (with a weight raster the routine uses the weight as the step length, without an extra sqrt(2) for diagonal steps). IC is synthesized from the four external components.
- PyGeoprocessing 2.4.12 (Python 3.11.11; ArcGIS Pro GDAL 3.10.2e); no interior sinks were needed for the direction encoding; reachable sets are identical.

## Small hand-checked graphs
| case              | test                                                    | observed                                                      | expected                                                      |
|:------------------|:--------------------------------------------------------|:--------------------------------------------------------------|:--------------------------------------------------------------|
| orth_chain        | A_none_expected [1,2,3,4]                               | [1.0, 2.0, 3.0, 4.0]                                          | [1, 2, 3, 4]                                                  |
| orth_chain        | A_weight_expected [10,30,60,100]                        | [10.0, 30.0, 60.0, 100.0]                                     | [10, 30, 60, 100]                                             |
| orth_chain        | D_none_expected [3,2,1,0]                               | [3.0, 2.0, 1.0, 0.0]                                          | [3, 2, 1, 0]                                                  |
| orth_chain        | D_weight_expected [60,50,30,0] (channel weight ignored) | [60.0, 50.0, 30.0, 0.0]                                       | [60, 50, 30, 0]                                               |
| diag_chain        | D_none_diagonal n*sqrt2                                 | [9.8995, 8.4853, 7.0711, 5.6569, 4.2426, 2.8284, 1.4142, 0.0] | [9.8995, 8.4853, 7.0711, 5.6569, 4.2426, 2.8284, 1.4142, 0.0] |
| diag_chain        | D_weight2_diagonal sum weights=2n                       | [14.0, 12.0, 10.0, 8.0, 6.0, 4.0, 2.0, 0.0]                   | [14.0, 12.0, 10.0, 8.0, 6.0, 4.0, 2.0, 0.0]                   |
| y_confluence      | A at (1,2) inclusive sum=15                             | 15.0                                                          | 15.0                                                          |
| y_confluence      | A at (1,1) inclusive sum=10                             | 10.0                                                          | 10.0                                                          |
| y_confluence      | D at (1,1)=4                                            | 4.0                                                           | 4.0                                                           |
| y_confluence      | D at (1,0)=7                                            | 7.0                                                           | 7.0                                                           |
| y_confluence      | D at (0,1)=6                                            | 6.0                                                           | 6.0                                                           |
| y_confluence      | D at (0,0)=8                                            | 8.0                                                           | 8.0                                                           |
| target_absorption | D at (1,1) stops at first target (1,3)=9                | 9.0                                                           | 9.0                                                           |
| target_absorption | D at (1,2)=5                                            | 5.0                                                           | 5.0                                                           |
| flow_dir          | interior cell (1,1) points SE=7                         | 7                                                             | 7                                                             |

## Real-data component comparison
| case                | component   |    n_common |        rmse |         mae |         bias |     max_abs |    seconds |
|:--------------------|:------------|------------:|------------:|------------:|-------------:|------------:|-----------:|
| dali_small_30m_w1   | A           | 1.36264e+06 | 0           | 0           |  0           | 0           |   0.548815 |
| dali_small_30m_w1   | F_W         | 1.36264e+06 | 0           | 0           |  0           | 0           |   0.529217 |
| dali_small_30m_w1   | F_S         | 1.36264e+06 | 9.23167e-09 | 3.32362e-10 |  2.2612e-10  | 5.96046e-07 |   0.571518 |
| dali_small_30m_w1   | D_dn        | 1.34284e+06 | 0           | 0           |  0           | 0           |   0.419498 |
| dali_small_30m_w1   | IC          | 1.33186e+06 | 4.46431e-17 | 5.8128e-18  |  2.00009e-19 | 8.88178e-16 | nan        |
| dali_small_30m_base | A           | 1.36264e+06 | 0           | 0           |  0           | 0           |   0.530851 |
| dali_small_30m_base | F_W         | 1.36264e+06 | 0           | 0           |  0           | 0           |   0.542782 |
| dali_small_30m_base | F_S         | 1.36264e+06 | 9.23167e-09 | 3.32362e-10 |  2.2612e-10  | 5.96046e-07 |   0.571544 |
| dali_small_30m_base | D_dn        | 1.34284e+06 | 0           | 0           |  0           | 0           |   0.421584 |
| dali_small_30m_base | IC          | 1.33186e+06 | 6.09762e-17 | 5.85513e-18 |  1.50713e-19 | 8.88178e-16 | nan        |
| hailiutu_30m_w1     | A           | 2.83972e+06 | 0           | 0           |  0           | 0           |   1.14453  |
| hailiutu_30m_w1     | F_W         | 2.83972e+06 | 0           | 0           |  0           | 0           |   1.13778  |
| hailiutu_30m_w1     | F_S         | 2.83972e+06 | 2.28279e-09 | 4.88195e-11 |  3.50977e-11 | 1.93715e-07 |   1.22251  |
| hailiutu_30m_w1     | D_dn        | 2.76232e+06 | 0           | 0           |  0           | 0           |   0.896552 |
| hailiutu_30m_w1     | IC          | 2.72877e+06 | 8.14813e-17 | 8.47043e-18 | -2.87445e-19 | 8.88178e-16 | nan        |

- Reachability: Dali small 1,342,842 cells (M1 and PyGeoprocessing); Hailiutu 2,762,322 cells; lost/gained 0.
- F_S differs only at floating-point level (maximum 5.96e-7 m2); A, F_W and D_dn agree exactly; IC (synthesized) maximum 8.88e-16.


## SedInConnect 3.2.0 tool-level comparison (Dali small 30 m)

- Input: Dali small 30 m, fixed 5 km2 unit-weight scenario; same DTM, weight raster and target shapefile. The target mask matched the original raster exactly (10984 cells).
- SedInConnect uses D8 downslope routing, D-infinity upslope accumulation and a slope clamp of [0.005, 1.0]; our M1 uses D8 for both directions and a 10.0 slope limit. It is a tool-level comparison, not a same-rule equivalence test.
- Target mode: SedInConnect finite IC 252867; M1 1331775; common finite cells 252867; mean SedInConnect -1.426, mean M1 -1.886, bias 0.460, RMSE 0.866, MAE 0.557, Spearman 0.820; top-10% hotspot Jaccard 0.208; D_up Spearman 0.430; D_down Spearman 0.928.
- The PyGeoprocessing comparison above is the formal same-graph component check; the SedInConnect run is an independent tool-level check and does not claim exact equivalence.


### SedInConnect coverage and P90 definitions

- Coverage: common finite 252867 of M1 finite 1331775 (18.99%); this is 18.99% of M1's finite IC count, not 18.99% of the basin area.
- Target mask (10,984 cells) matched; target-mode IC and components were reproduced in an isolated run; the isolated IC is identical to the original target-mode IC (max absolute difference 0).
- D_up/D_down common finite counts: 1328285 / 252867. Equal counts do not imply identical locations; component comparisons are reported separately (D_up Spearman 0.430; D_down 0.928).
- P90 (own-domain): M1 hotspot 133178, Sed 25287, intersection 22438, union 107932, Jaccard 0.208.
- P90 (common-domain): M1 25287, Sed 25287, intersection 14283, union 36291, Jaccard 0.394, recall/precision 0.565. Both definitions are reported; the originally reported 0.208 is the own-domain definition.
