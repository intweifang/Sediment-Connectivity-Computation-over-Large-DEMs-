# Supplementary Table S14. Tolerance audit of the 36 M4-M1 and 36 M3 configurations

- Original limits: A 1e-6 m2, F_W/F_S 1e-9 m2, D_dn 1e-12 m, IC 1e-9. Revised: A/F_W/F_S 1e-5 m2 (retrospective), D_dn 1e-12 m, IC 1e-9. Counts are cells exceeding the stated limit among common finite cells.

| method   | component   |   configurations |     max_abs |   configs_over_original |   cells_over_original |   configs_over_revised |   cells_over_revised |    max_relative |
|:---------|:------------|-----------------:|------------:|------------------------:|----------------------:|-----------------------:|---------------------:|----------------:|
| M3       | A           |               36 | 6.66373e+09 |                      27 |               5890976 |                     27 |              5890976 |     1           |
| M3       | D_dn        |               36 | 0           |                       0 |                     0 |                      0 |                    0 |     0           |
| M3       | F_S         |               36 | 2.48321e+09 |                      27 |               5890976 |                     27 |              5890976 |     1           |
| M3       | F_W         |               36 | 6.66373e+09 |                      27 |               5890976 |                     27 |              5890976 |     1           |
| M3       | IC          |               36 | 4.10025     |                      27 |               3165265 |                     27 |              3165265 | 14428.4         |
| M4       | A           |               36 | 2.86102e-06 |                       5 |                  3184 |                      0 |                    0 |     1.76924e-15 |
| M4       | D_dn        |               36 | 0           |                       0 |                     0 |                      0 |                    0 |     0           |
| M4       | F_S         |               36 | 5.96046e-07 |                      27 |                164100 |                      0 |                    0 |     8.88765e-16 |
| M4       | F_W         |               36 | 2.86102e-06 |                      26 |                224634 |                      0 |                    0 |     1.76924e-15 |
| M4       | IC          |               36 | 8.88178e-16 |                       0 |                     0 |                      0 |                    0 |     1.25727e-12 |

## Weighted M0-M1 (S4) counts

| basin   | resolution   | width   | method   | component   |   n_common |     max_abs |     max_rel |   n_zero_reference |   n_exceed_original |   n_exceed_revised |   tol_original |   tol_revised |   lost_reachable |   gained_reachable |
|:--------|:-------------|:--------|:---------|:------------|-----------:|------------:|------------:|-------------------:|--------------------:|-------------------:|---------------:|--------------:|-----------------:|-------------------:|
| Small   | 30m          | -       | M0_vs_M1 | A           |    1362639 | 0           | 0           |                  0 |                   0 |                  0 |          1e-06 |         1e-05 |                0 |                  0 |
| Small   | 30m          | -       | M0_vs_M1 | F_W         |    1362639 | 0           | 0           |                  0 |                   0 |                  0 |          1e-09 |         1e-05 |                0 |                  0 |
| Small   | 30m          | -       | M0_vs_M1 | F_S         |    1362639 | 0           | 0           |                  0 |                   0 |                  0 |          1e-09 |         1e-05 |                0 |                  0 |
| Small   | 30m          | -       | M0_vs_M1 | D_dn        |    1342842 | 9.31323e-10 | 1.55235e-15 |              10984 |              875311 |             875311 |          1e-12 |         1e-12 |                0 |                  0 |
| Small   | 30m          | -       | M0_vs_M1 | IC          |    1331858 | 8.88178e-16 | 2.24137e-16 |                  0 |                   0 |                  0 |          1e-09 |         1e-09 |                0 |                  0 |
| Middle  | 30m          | -       | M0_vs_M1 | A           |    3201704 | 0           | 0           |                  0 |                   0 |                  0 |          1e-06 |         1e-05 |                0 |                  0 |
| Middle  | 30m          | -       | M0_vs_M1 | F_W         |    3201704 | 0           | 0           |                  0 |                   0 |                  0 |          1e-09 |         1e-05 |                0 |                  0 |
| Middle  | 30m          | -       | M0_vs_M1 | F_S         |    3201704 | 0           | 0           |                  0 |                   0 |                  0 |          1e-09 |         1e-05 |                0 |                  0 |
| Middle  | 30m          | -       | M0_vs_M1 | D_dn        |    3116909 | 9.31323e-10 | 1.55152e-15 |              28113 |             2040420 |            2040420 |          1e-12 |         1e-12 |                0 |                  0 |
| Middle  | 30m          | -       | M0_vs_M1 | IC          |    3088796 | 1.77636e-15 | 2.47192e-16 |                  0 |                   0 |                  0 |          1e-09 |         1e-09 |                0 |                  0 |

Note: M4 loses/gains no reachable cells in all 36 configurations. M3 loses up to 18,570,409 reachable cells; on cells with finite values in both runs, its maximum absolute D_dn difference was 0 m; cells that lost reachability are excluded from that paired comparison. The M0-M1 D_dn maximum is 9.31e-10 m; 875,311 cells (small) and 2,040,420 (middle) exceed 1e-12 m.
Note: M4 counts use the compiled M4-opt implementation; it is bitwise identical to M4 in the tested configurations and its maxima match the archived M4 component table.
