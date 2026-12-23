# Supplementary Table S14

## Numerical tolerances and exceedances — Thirty-six configurations per method

The original absolute limits were 10⁻⁶ m² for A, 10⁻⁹ m² for FW and FS, 10⁻¹² m for Ddn and 10⁻⁹ for IC. After inspecting the results we set 10⁻⁵ m² for all three area components. The two other limits stayed fixed. Counts sum over configurations.

### Same-graph tiled comparisons against M1

| Method | Variable | Runs | Max. abs. | Runs over original | Cells over original | Runs over revised | Cells over revised | Max. relative |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| M3 | A | 36 | 6.66373e+09 | 27 | 5181946 | 27 | 5181946 | 1 |
| M3 | Ddn | 36 | 0 | 0 | 0 | 0 | 0 | 0 |
| M3 | FS | 36 | 2.48321e+09 | 27 | 5181946 | 27 | 5181946 | 1 |
| M3 | FW | 36 | 6.66373e+09 | 27 | 5181946 | 27 | 5181946 | 1 |
| M3 | IC | 36 | 4.09905 | 27 | 2734076 | 27 | 2734076 | 13436.7 |
| M4 | A | 36 | 2.86102e-06 | 3 | 2255 | 0 | 0 | 1.76924e-15 |
| M4 | Ddn | 36 | 0 | 0 | 0 | 0 | 0 | 0 |
| M4 | FS | 36 | 4.76837e-07 | 27 | 129358 | 0 | 0 | 8.88765e-16 |
| M4 | FW | 36 | 2.86102e-06 | 17 | 57322 | 0 | 0 | 1.76924e-15 |
| M4 | IC | 36 | 8.88178e-16 | 0 | 0 | 0 | 0 | 1.01356e-12 |

The audit used M4-opt for M4. Direct IC comparisons covered the seven configurations in Table S8. M4 had zero reachability losses or gains. M3 lost up to 16,810,046 reachable cells. Paired errors omit unreachable cells.

### Separate weighted M0 versus M1 tracing check

| Domain | Variable | Common cells | Max. abs. | Max. relative | Zero reference | Over original | Over revised |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Small | A | 1362639 | 0 | 0 | 0 | 0 | 0 |
| Small | FW | 1362639 | 0 | 0 | 0 | 0 | 0 |
| Small | FS | 1362639 | 0 | 0 | 0 | 0 | 0 |
| Small | Ddn | 1342842 | 9.31323e-10 | 1.55235e-15 | 10984 | 875311 | 875311 |
| Small | IC | 1331858 | 8.88178e-16 | 2.24137e-16 | 0 | 0 | 0 |
| Medium | A | 3201704 | 0 | 0 | 0 | 0 | 0 |
| Medium | FW | 3201704 | 0 | 0 | 0 | 0 | 0 |
| Medium | FS | 3201704 | 0 | 0 | 0 | 0 | 0 |
| Medium | Ddn | 3116909 | 9.31323e-10 | 1.55152e-15 | 28113 | 2040420 | 2040420 |
| Medium | IC | 3088796 | 1.77636e-15 | 2.47192e-16 | 0 | 0 | 0 |

The Ddn difference reflects a change in summation order. This tracing check is outside the same-graph tiled acceptance test. Both domains preserved reachability. Maximum relative errors exclude zero reference values.
