# Analysis inputs for the 12-scene revision

The 12.5 m input comes from the 12 auxiliary rasters identified in [S10](../S10_ALOS_RTC_scenes.md). The delivery grid has 12.5 m spacing. The source elevation model has approximately 30 m spacing. This archive contains compact measurements and provenance, without elevation or land-cover rasters.

## Performance tables

The files with the historical prefix fair_timing_orig now combine 210 original 30/90 m measurements and 105 RT1 measurements for the three 12.5 m domains. Each group contains five observations. Figure 5 and table S1 use the median of the five sampled peaks. The standalone benchmark's default peak summary takes a maximum, so compute the median from the per-run CSV for the paper. Runtime ratios in Figure 4 divide the two medians. Table S8 and Figure R1-1 use the separate paired runs, with the median of the five within-repeat ratios.

From the repository root, pass masked projected DEMs for the three domains to the following commands.

    python experiments/fair_timing/fair_timing.py "small.tif|12.5m_Small" "medium.tif|12.5m_Middle" "large.tif|12.5m_Large" --methods M0,M1,M2,M3,M4 --repeats 5 --skip-heavy-warmup --out-dir results/rt1
    python experiments/RT1/paired.py small.tif --out results/paired

The E4 and E5 scripts take their data root from the working directory. E4 uses inputs/<domain>/dem_12.5m.tif. E5 uses the large-domain resolutions and the four IC layers under common_grid_new/大流域. Run e5_new.py before e5_bootstrap_new.py. See the scripts for the local raster layout. Derived data must be prepared separately from the licensed inputs. Full execution requires a local environment with matching dependencies and sufficient memory.
