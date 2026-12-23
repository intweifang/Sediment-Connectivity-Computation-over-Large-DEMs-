# Supplementary Table S10. ALOS PALSAR RTC_HI_RES (RT1) source scenes for the analysis mosaic

Twelve scenes cover the study area (10 FBS, 2 FBD; 6 ascending, 6 descending; acquired 2007-06-24 to 2009-01-18; processed 2015-08-08 to 2018-06-01).
Each RT1 product contains a 12.5 m auxiliary DEM (EPSG:32649, WGS 84 / UTM zone 49N, int16, NoData 0), derived from the SRTMGL1 30 m terrain-correction DEM with ASF corrections (June 2015, version 1.1) and processed with ASF_GEO_proc_ALOS_utm (per scene ISO metadata).
We merged the twelve auxiliary DEMs at 12.5 m spacing on their UTM grid in QGIS, reprojected the mosaic bilinearly to the Loess Plateau Albers grid and clipped it to the analysis domains. These are the actual source scenes for all analyses using the 12.5 m input. The mosaic uses −9999 for NoData.

| Granule | Sensor | Beam | Orbit | Path/Frame | Acquisition | Processing | Direction | URL |
|---|---|---|---|---|---|---|---|---|
| ALPSRP159080740 | PALSAR | FBS | 15908 | 463/740 | 2009-01-18 | 2018-06-01 | Ascending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_15908_FBS_F0740_RT1.zip |
| ALPSRP159080730 | PALSAR | FBS | 15908 | 463/730 | 2009-01-18 | 2015-08-26 | Ascending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_15908_FBS_F0730_RT1.zip |
| ALPSRP150692870 | PALSAR | FBS | 15069 | 116/2870 | 2008-11-22 | 2015-08-31 | Descending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_15069_FBS_F2870_RT1.zip |
| ALPSRP150692860 | PALSAR | FBS | 15069 | 116/2860 | 2008-11-22 | 2015-08-25 | Descending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_15069_FBS_F2860_RT1.zip |
| ALPSRP148212870 | PALSAR | FBS | 14821 | 115/2870 | 2008-11-05 | 2015-08-25 | Descending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_14821_FBS_F2870_RT1.zip |
| ALPSRP148212860 | PALSAR | FBS | 14821 | 115/2860 | 2008-11-05 | 2015-08-25 | Descending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_14821_FBS_F2860_RT1.zip |
| ALPSRP145732870 | PALSAR | FBS | 14573 | 114/2870 | 2008-10-19 | 2015-08-19 | Descending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_14573_FBS_F2870_RT1.zip |
| ALPSRP145732860 | PALSAR | FBS | 14573 | 114/2860 | 2008-10-19 | 2015-08-19 | Descending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_14573_FBS_F2860_RT1.zip |
| ALPSRP111380740 | PALSAR | FBS | 11138 | 460/740 | 2008-02-26 | 2015-08-14 | Ascending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_11138_FBS_F0740_RT1.zip |
| ALPSRP111380730 | PALSAR | FBS | 11138 | 460/730 | 2008-02-26 | 2015-08-14 | Ascending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_11138_FBS_F0730_RT1.zip |
| ALPSRP075350740 | PALSAR | FBD | 7535 | 459/740 | 2007-06-24 | 2015-08-08 | Ascending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_07535_FBD_F0740_RT1.zip |
| ALPSRP075350730 | PALSAR | FBD | 7535 | 459/730 | 2007-06-24 | 2015-08-08 | Ascending | https://datapool.asf.alaska.edu/RTC_HI_RES/A3/AP_07535_FBD_F0730_RT1.zip |
