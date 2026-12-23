## Agreement on the joint finite domain — Paired mask comparison

For each domain, the joint mask is the intersection of finite IC across four grids and two scenarios after aggregation to 500 m. Each candidate is compared with its scenario’s 30 m reference. The retained share is relative to the original scenario mask.

### Metrics on joint and original evaluation masks

| Domain | Scenario | Grid (m) | Joint cells | Share | RMSE joint | RMSE orig. | ρ joint | ρ orig. | Jaccard joint | Jaccard orig. | Recall joint | Recall orig. |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Small | Fixed | 12.5 | 3,936 | 0.9759 | 0.8582 | 0.8582 | 0.8940 | 0.8922 | 0.3596 | 0.3626 | 0.6531 | 0.6471 |
| Small | Fixed | 90 | 3,936 | 0.9759 | 0.2056 | 0.2047 | 0.9266 | 0.9267 | 0.4648 | 0.4658 | 0.6735 | 0.6667 |
| Small | Fixed | 500 | 3,936 | 0.9759 | 0.5274 | 0.5262 | 0.6562 | 0.6577 | 0.0271 | 0.0267 | 0.2449 | 0.2353 |
| Small | Adaptive | 12.5 | 3,936 | 1.0000 | 0.9850 | 0.9850 | 0.8119 | 0.8119 | 0.2119 | 0.2119 | 0.5435 | 0.5435 |
| Small | Adaptive | 90 | 3,936 | 1.0000 | 0.2338 | 0.2338 | 0.8896 | 0.8896 | 0.3069 | 0.3069 | 0.6739 | 0.6739 |
| Small | Adaptive | 500 | 3,936 | 1.0000 | 0.7351 | 0.7351 | 0.6368 | 0.6368 | 0.0351 | 0.0351 | 0.3043 | 0.3043 |
| Medium | Fixed | 12.5 | 8,748 | 0.9022 | 0.8231 | 0.8217 | 0.8817 | 0.8824 | 0.3688 | 0.3636 | 0.6510 | 0.6460 |
| Medium | Fixed | 90 | 8,748 | 0.9022 | 0.2236 | 0.2229 | 0.9075 | 0.9074 | 0.4405 | 0.4339 | 0.6711 | 0.6522 |
| Medium | Fixed | 500 | 8,748 | 0.9022 | 0.5575 | 0.5505 | 0.6268 | 0.6278 | 0.0511 | 0.0485 | 0.3423 | 0.3292 |
| Medium | Adaptive | 12.5 | 8,748 | 1.0000 | 0.7767 | 0.7767 | 0.8821 | 0.8821 | 0.4904 | 0.4904 | 0.6967 | 0.6967 |
| Medium | Adaptive | 90 | 8,748 | 1.0000 | 0.6882 | 0.6882 | 0.5525 | 0.5525 | 0.2363 | 0.2363 | 0.2951 | 0.2951 |
| Medium | Adaptive | 500 | 8,748 | 1.0000 | 0.5893 | 0.5893 | 0.5500 | 0.5500 | 0.1322 | 0.1322 | 0.3907 | 0.3907 |
| Large | Fixed | 12.5 | 20,878 | 0.9157 | 0.8589 | 0.8567 | 0.8803 | 0.8826 | 0.4355 | 0.4420 | 0.6294 | 0.6381 |
| Large | Fixed | 90 | 20,878 | 0.9157 | 0.2339 | 0.2338 | 0.8907 | 0.8906 | 0.4600 | 0.4651 | 0.6542 | 0.6610 |
| Large | Fixed | 500 | 20,878 | 0.9157 | 0.5741 | 0.5726 | 0.5809 | 0.5827 | 0.0462 | 0.0466 | 0.2443 | 0.2419 |
| Large | Adaptive | 12.5 | 20,878 | 1.0000 | 0.8253 | 0.8253 | 0.8132 | 0.8132 | 0.4805 | 0.4805 | 0.6251 | 0.6251 |
| Large | Adaptive | 90 | 20,878 | 1.0000 | 0.8724 | 0.8724 | 0.4139 | 0.4139 | 0.1632 | 0.1632 | 0.2226 | 0.2226 |
| Large | Adaptive | 500 | 20,878 | 1.0000 | 0.5189 | 0.5189 | 0.7555 | 0.7555 | 0.2954 | 0.2954 | 0.6215 | 0.6215 |

ρ denotes Spearman rank correlation. Jaccard measures the intersection divided by the union of the two hotspot sets. Recall uses the reference hotspot count as its denominator.