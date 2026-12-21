# E7 SedInConnect 3.2.0 tool-level check

Input: Dali small 30 m, fixed 5 km2 unit-weight scenario; SedInConnect 3.2.0; same DTM, weight raster and target shapefile. The target rasterization matched the original mask exactly (10,984 cells). The target-mode run was repeated in an isolated directory (`isolated_target/`) to confirm that IC and component files came from the same run; the isolated IC is identical to the original target-mode IC (max absolute difference 0).

SedInConnect uses D8 downslope path length and D-infinity upslope accumulation, with slope clamped to [0.005, 1.0]; our M1 uses D8 for both directions and slope clamped to 10.0. It is therefore a tool-level comparison, not a same-rule equivalence test.

Target mode: SedInConnect finite IC 252867; M1 finite 1331775; common finite non-target 252867 = 18.99% of the M1 finite count (not a percentage of basin area). On common finite cells: mean SedInConnect -1.426, mean M1 -1.886, bias 0.460, RMSE 0.866, MAE 0.557, Spearman 0.820. D_up Spearman 0.430; D_down Spearman 0.928; D_up common finite 1328285, D_down common finite 252867.

Hotspot statistics use two P90 definitions, both reported: (i) each tool's own finite non-target P90, then overlap on the common domain: M1 hotspot count 133178, SedInConnect 25287, intersection 22438, union 107932, Jaccard 0.208; (ii) P90 computed within the common finite domain: M1 25287, SedInConnect 25287, intersection 14283, union 36291, Jaccard 0.394, recall/precision 0.565. The originally reported 0.208 is definition (i); definition (ii) is not used to replace it.

Outlet mode: SedInConnect finite IC 1335260; M1 boundary-outlet finite 1355738; common 1329855; Spearman 0.188, bias 3.305, RMSE 3.428. This mode is not used as an equivalence test because outlet definitions and routing rules differ.

Conclusion: SedInConnect was run end-to-end, but its published routing/slope rules cannot reproduce the exact D8 protocol of this study. The PyGeoprocessing component check (S12) remains the formal same-graph component comparison. The SedInConnect run is an independent tool-level check, limited to the shared finite subset.
