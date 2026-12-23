# Supplementary Table S15

## Primary hotspot overlaps and uncertainty — Large Dali, common 500 m grid

We identified hotspots at the native 90th percentile and used a minimum coarse-cell fraction of 0.50. The 30 m result is the reference. Counts use common finite IC across the four grids within each scenario. The comparison mask contains 22,800 fixed and 20,878 adaptive cells.

### Overlap counts for the primary rule

| Scenario | Grid | Reference | Candidate | Reference set | Intersection | Union | Jaccard | Recall |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Fixed | 90m | 30m | 568 | 525 | 347 | 746 | 0.46515 | 0.66095 |
| Fixed | 500m | 30m | 2325 | 525 | 127 | 2723 | 0.04664 | 0.24190 |
| Adaptive | 90m | 30m | 659 | 1123 | 250 | 1532 | 0.16319 | 0.22262 |
| Adaptive | 500m | 30m | 1938 | 1123 | 698 | 2363 | 0.29539 | 0.62155 |

### Spatial bootstrap estimates and 95% percentile intervals

| Scenario | Grid | Blocks | Jaccard | Low | High | Precision | Low | High | Recall | Low | High |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Fixed | 90m | 98 | 0.4651 | 0.4282 | 0.5019 | 0.6109 | 0.5627 | 0.6579 | 0.6610 | 0.6123 | 0.7069 |
| Fixed | 500m | 98 | 0.0466 | 0.0350 | 0.0590 | 0.0546 | 0.0411 | 0.0691 | 0.2419 | 0.1816 | 0.3012 |
| Adaptive | 90m | 97 | 0.1632 | 0.1353 | 0.1930 | 0.3794 | 0.3013 | 0.4634 | 0.2226 | 0.1904 | 0.2584 |
| Adaptive | 500m | 97 | 0.2954 | 0.2653 | 0.3222 | 0.3602 | 0.3233 | 0.3956 | 0.6215 | 0.5696 | 0.6681 |

Each block covers 20 × 20 reporting cells (10 km × 10 km). We resampled blocks with replacement 2,000 times. These intervals describe block-sampling variability under the specified mask and rule.

### Block-level Jaccard distribution for blocks with hotspots

| Scenario | Grid | Blocks | Median | Q1 | Q3 | Min. | Max. |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Fixed | 90m | 74 | 0.44949 | 0.33333 | 0.59286 | 0.00000 | 1.00000 |
| Fixed | 500m | 80 | 0.01402 | 0.00000 | 0.05637 | 0.00000 | 0.33333 |
| Adaptive | 90m | 69 | 0.09524 | 0.00000 | 0.21154 | 0.00000 | 0.66667 |
| Adaptive | 500m | 57 | 0.26087 | 0.20000 | 0.37500 | 0.00000 | 0.50000 |

## Hotspot sensitivity to the classification rule — Fixed scenario

Each native percentile is paired with a minimum fraction in the 500 m cell. Candidate and reference sets use the same rule. Set sizes, intersections and unions are counts on the common finite mask. Precision divides the intersection by candidate size. Recall divides it by reference size.

### Candidate grids compared with 30 m

| Grid | Percentile | Fraction | Candidate | Reference | Intersection | Union | Jaccard | Precision | Recall |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 90m | 85 | 0.25 | 3285 | 2900 | 2600 | 3585 | 0.7252 | 0.7915 | 0.8966 |
| 90m | 85 | 0.50 | 1441 | 1175 | 968 | 1648 | 0.5874 | 0.6718 | 0.8238 |
| 90m | 85 | 0.75 | 223 | 273 | 117 | 379 | 0.3087 | 0.5247 | 0.4286 |
| 90m | 90 | 0.25 | 2089 | 1727 | 1520 | 2296 | 0.6620 | 0.7276 | 0.8801 |
| 90m | 90 | 0.50 | 568 | 525 | 347 | 746 | 0.4651 | 0.6109 | 0.6610 |
| 90m | 90 | 0.75 | 30 | 45 | 10 | 65 | 0.1538 | 0.3333 | 0.2222 |
| 90m | 95 | 0.25 | 741 | 675 | 460 | 956 | 0.4812 | 0.6208 | 0.6815 |
| 90m | 95 | 0.50 | 58 | 40 | 20 | 78 | 0.2564 | 0.3448 | 0.5000 |
| 90m | 95 | 0.75 | 0 | 0 | 0 | 0 | — | — | — |
| 500m | 85 | 0.25 | 3482 | 2900 | 1083 | 5299 | 0.2044 | 0.3110 | 0.3734 |
| 500m | 85 | 0.50 | 3482 | 1175 | 414 | 4243 | 0.0976 | 0.1189 | 0.3523 |
| 500m | 85 | 0.75 | 3482 | 273 | 85 | 3670 | 0.0232 | 0.0244 | 0.3114 |
| 500m | 90 | 0.25 | 2325 | 1727 | 447 | 3605 | 0.1240 | 0.1923 | 0.2588 |
| 500m | 90 | 0.50 | 2325 | 525 | 127 | 2723 | 0.0466 | 0.0546 | 0.2419 |
| 500m | 90 | 0.75 | 2325 | 45 | 10 | 2360 | 0.0042 | 0.0043 | 0.2222 |
| 500m | 95 | 0.25 | 1170 | 675 | 91 | 1754 | 0.0519 | 0.0778 | 0.1348 |
| 500m | 95 | 0.50 | 1170 | 40 | 4 | 1206 | 0.0033 | 0.0034 | 0.1000 |
| 500m | 95 | 0.75 | 1170 | 0 | 0 | 1170 | 0.0000 | 0.0000 | — |

A dash indicates an undefined ratio. An empty reference with a nonempty candidate yields zero Jaccard. Both sets must be nonempty for the ranges reported in the text. Zero overlap of two nonempty sets remains in the range.

## Native retention before the overlap mask — Fixed scenario

We recomputed hotspot fractions on the 500 m grid. Retention counts native hotspots mapping to a qualifying coarse cell before imposing the common finite mask. The last two columns count coarse hotspots before and after that mask. Table S7 uses the archived fraction rasters.

### Three native percentiles and three coarse fractions

| Grid | Percentile | Fraction | Native hotspots | Retained | Retained (%) | Coarse before | Coarse after |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 30m | 85 | 0.25 | 1115198 | 866999 | 77.74 | 5785 | 2900 |
| 30m | 85 | 0.50 | 1115198 | 598843 | 53.7 | 3169 | 1175 |
| 30m | 85 | 0.75 | 1115198 | 213506 | 19.15 | 944 | 273 |
| 30m | 90 | 0.25 | 743466 | 553094 | 74.39 | 4216 | 1727 |
| 30m | 90 | 0.50 | 743466 | 302477 | 40.68 | 1761 | 525 |
| 30m | 90 | 0.75 | 743466 | 28796 | 3.87 | 132 | 45 |
| 30m | 95 | 0.25 | 371733 | 220892 | 59.42 | 2190 | 675 |
| 30m | 95 | 0.50 | 371733 | 20953 | 5.64 | 138 | 40 |
| 30m | 95 | 0.75 | 371733 | 0 | 0.0 | 0 | 0 |
| 90m | 85 | 0.25 | 122119 | 102363 | 83.82 | 6330 | 3285 |
| 90m | 85 | 0.50 | 122119 | 68475 | 56.07 | 3417 | 1441 |
| 90m | 85 | 0.75 | 122119 | 13342 | 10.93 | 545 | 223 |
| 90m | 90 | 0.25 | 81413 | 64611 | 79.36 | 4667 | 2089 |
| 90m | 90 | 0.50 | 81413 | 28979 | 35.6 | 1550 | 568 |
| 90m | 90 | 0.75 | 81413 | 1709 | 2.1 | 70 | 30 |
| 90m | 95 | 0.25 | 40707 | 22262 | 54.69 | 2018 | 741 |
| 90m | 95 | 0.50 | 40707 | 2639 | 6.48 | 152 | 58 |
| 90m | 95 | 0.75 | 40707 | 0 | 0.0 | 0 | 0 |
| 500m | 85 | 0.25 | 3543 | 3543 | 100.0 | 3543 | 3482 |
| 500m | 85 | 0.50 | 3543 | 3543 | 100.0 | 3543 | 3482 |
| 500m | 85 | 0.75 | 3543 | 3543 | 100.0 | 3543 | 3482 |
| 500m | 90 | 0.25 | 2362 | 2362 | 100.0 | 2362 | 2325 |
| 500m | 90 | 0.50 | 2362 | 2362 | 100.0 | 2362 | 2325 |
| 500m | 90 | 0.75 | 2362 | 2362 | 100.0 | 2362 | 2325 |
| 500m | 95 | 0.25 | 1181 | 1181 | 100.0 | 1181 | 1170 |
| 500m | 95 | 0.50 | 1181 | 1181 | 100.0 | 1181 | 1170 |
| 500m | 95 | 0.75 | 1181 | 1181 | 100.0 | 1181 | 1170 |

## Hotspot sensitivity to the classification rule — Adaptive scenario

Each native percentile is paired with a minimum fraction in the 500 m cell. Candidate and reference sets use the same rule. Set sizes, intersections and unions are counts on the common finite mask. Precision divides the intersection by candidate size. Recall divides it by reference size.

### Candidate grids compared with 30 m

| Grid | Percentile | Fraction | Candidate | Reference | Intersection | Union | Jaccard | Precision | Recall |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 90m | 85 | 0.25 | 3114 | 3376 | 1338 | 5152 | 0.2597 | 0.4297 | 0.3963 |
| 90m | 85 | 0.50 | 1487 | 2005 | 584 | 2908 | 0.2008 | 0.3927 | 0.2913 |
| 90m | 85 | 0.75 | 308 | 1029 | 100 | 1237 | 0.0808 | 0.3247 | 0.0972 |
| 90m | 90 | 0.25 | 1923 | 2054 | 777 | 3200 | 0.2428 | 0.4041 | 0.3783 |
| 90m | 90 | 0.50 | 659 | 1123 | 250 | 1532 | 0.1632 | 0.3794 | 0.2226 |
| 90m | 90 | 0.75 | 47 | 462 | 12 | 497 | 0.0241 | 0.2553 | 0.0260 |
| 90m | 95 | 0.25 | 789 | 936 | 307 | 1418 | 0.2165 | 0.3891 | 0.3280 |
| 90m | 95 | 0.50 | 81 | 357 | 27 | 411 | 0.0657 | 0.3333 | 0.0756 |
| 90m | 95 | 0.75 | 1 | 63 | 0 | 64 | 0.0000 | 0.0000 | 0.0000 |
| 500m | 85 | 0.25 | 2926 | 3376 | 2047 | 4255 | 0.4811 | 0.6996 | 0.6063 |
| 500m | 85 | 0.50 | 2926 | 2005 | 1445 | 3486 | 0.4145 | 0.4938 | 0.7207 |
| 500m | 85 | 0.75 | 2926 | 1029 | 788 | 3167 | 0.2488 | 0.2693 | 0.7658 |
| 500m | 90 | 0.25 | 1938 | 2054 | 1142 | 2850 | 0.4007 | 0.5893 | 0.5560 |
| 500m | 90 | 0.50 | 1938 | 1123 | 698 | 2363 | 0.2954 | 0.3602 | 0.6215 |
| 500m | 90 | 0.75 | 1938 | 462 | 309 | 2091 | 0.1478 | 0.1594 | 0.6688 |
| 500m | 95 | 0.25 | 932 | 936 | 352 | 1516 | 0.2322 | 0.3777 | 0.3761 |
| 500m | 95 | 0.50 | 932 | 357 | 147 | 1142 | 0.1287 | 0.1577 | 0.4118 |
| 500m | 95 | 0.75 | 932 | 63 | 23 | 972 | 0.0237 | 0.0247 | 0.3651 |

A dash indicates an undefined ratio. An empty reference with a nonempty candidate yields zero Jaccard. Both sets must be nonempty for the ranges reported in the text. Zero overlap of two nonempty sets remains in the range.

## Native retention before the overlap mask — Adaptive scenario

We recomputed hotspot fractions on the 500 m grid. Retention counts native hotspots mapping to a qualifying coarse cell before imposing the common finite mask. The last two columns count coarse hotspots before and after that mask. Table S7 uses the archived fraction rasters.

### Three native percentiles and three coarse fractions

| Grid | Percentile | Fraction | Native hotspots | Retained | Retained (%) | Coarse before | Coarse after |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 30m | 85 | 0.25 | 1114335 | 808198 | 72.53 | 4675 | 3376 |
| 30m | 85 | 0.50 | 1114335 | 641811 | 57.6 | 3021 | 2005 |
| 30m | 85 | 0.75 | 1114335 | 417636 | 37.48 | 1728 | 1029 |
| 30m | 90 | 0.25 | 742890 | 517147 | 69.61 | 3156 | 2054 |
| 30m | 90 | 0.50 | 742890 | 392683 | 52.86 | 1932 | 1123 |
| 30m | 90 | 0.75 | 742890 | 218646 | 29.43 | 932 | 462 |
| 30m | 95 | 0.25 | 371446 | 247878 | 66.73 | 1773 | 936 |
| 30m | 95 | 0.50 | 371446 | 152680 | 41.1 | 839 | 357 |
| 30m | 95 | 0.75 | 371446 | 40175 | 10.82 | 179 | 63 |
| 90m | 85 | 0.25 | 122817 | 102543 | 83.49 | 6089 | 3114 |
| 90m | 85 | 0.50 | 122817 | 74217 | 60.43 | 3595 | 1487 |
| 90m | 85 | 0.75 | 122817 | 19998 | 16.28 | 811 | 308 |
| 90m | 90 | 0.25 | 81878 | 66089 | 80.72 | 4503 | 1923 |
| 90m | 90 | 0.50 | 81878 | 35704 | 43.61 | 1871 | 659 |
| 90m | 90 | 0.75 | 81878 | 3111 | 3.8 | 129 | 47 |
| 90m | 95 | 0.25 | 40939 | 25526 | 62.35 | 2246 | 789 |
| 90m | 95 | 0.50 | 40939 | 3984 | 9.73 | 228 | 81 |
| 90m | 95 | 0.75 | 40939 | 52 | 0.13 | 2 | 1 |
| 500m | 85 | 0.25 | 3930 | 3930 | 100.0 | 3930 | 2926 |
| 500m | 85 | 0.50 | 3930 | 3930 | 100.0 | 3930 | 2926 |
| 500m | 85 | 0.75 | 3930 | 3930 | 100.0 | 3930 | 2926 |
| 500m | 90 | 0.25 | 2620 | 2620 | 100.0 | 2620 | 1938 |
| 500m | 90 | 0.50 | 2620 | 2620 | 100.0 | 2620 | 1938 |
| 500m | 90 | 0.75 | 2620 | 2620 | 100.0 | 2620 | 1938 |
| 500m | 95 | 0.25 | 1310 | 1310 | 100.0 | 1310 | 932 |
| 500m | 95 | 0.50 | 1310 | 1310 | 100.0 | 1310 | 932 |
| 500m | 95 | 0.75 | 1310 | 1310 | 100.0 | 1310 | 932 |

## Block-level variation in precision and recall — P90 and 0.50 fraction

The summaries below describe the distributions of block-specific metrics for the primary hotspot rule. They differ from the bootstrap intervals for the study-wide statistics. A ratio with zero denominator is undefined.

### Precision across spatial blocks

| Scenario | Grid | Blocks with hotspots | Median | Q1 | Q3 | Min. | Max. |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Fixed | 90m | 74 | 0.66667 | 0.50000 | 0.83333 | 0.00000 | 1.00000 |
| Fixed | 500m | 80 | 0.01654 | 0.00000 | 0.07186 | 0.00000 | 0.40000 |
| Adaptive | 90m | 69 | 0.26667 | 0.00000 | 0.65152 | 0.00000 | 1.00000 |
| Adaptive | 500m | 57 | 0.33333 | 0.25966 | 0.44861 | 0.00000 | 0.64516 |

### Recall across spatial blocks

| Scenario | Grid | Blocks with hotspots | Median | Q1 | Q3 | Min. | Max. |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Fixed | 90m | 74 | 0.63636 | 0.50000 | 0.80000 | 0.00000 | 1.00000 |
| Fixed | 500m | 80 | 0.12500 | 0.00000 | 0.36364 | 0.00000 | 1.00000 |
| Adaptive | 90m | 69 | 0.17787 | 0.11111 | 0.26173 | 0.00000 | 1.00000 |
| Adaptive | 500m | 57 | 0.61290 | 0.41518 | 0.72125 | 0.00000 | 1.00000 |
