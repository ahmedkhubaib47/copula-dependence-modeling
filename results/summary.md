# Results summary

## Case study 1: AAPL / MSFT

**Data provenance:** Historical market data: Yahoo Finance monthly adjusted close, AAPL and MSFT, 2007-02 to 2026-12 (239 monthly returns).

Monthly percentage log returns. Empirical dependence: Pearson 0.503, Spearman 0.558, Kendall tau 0.382.

### Marginal fits

| Asset | Family | Parameters | AIC | |
|---|---|---|---:|---|
| AAPL | normal | mu=2.036, sd=8.609 | 1711.3 | |
| AAPL | student_t | mu=2.411, scale=7.300, df=7.71 | 1698.3 | **selected** |
| AAPL | skew_normal | xi=2.238, omega=8.611, alpha=-0.030 | 1713.3 | |
| MSFT | normal | mu=1.249, sd=6.888 | 1604.7 | |
| MSFT | student_t | mu=1.305, scale=6.312, df=12.28 | 1604.6 | **selected** |
| MSFT | skew_normal | xi=0.724, omega=6.908, alpha=0.095 | 1606.7 | |

### Copula fits (PIT under selected marginals), sorted by AIC

| Copula | Parameters | Log-likelihood | AIC | Implied tau | Lower tail dep. | Upper tail dep. |
|---|---|---:|---:|---:|---:|---:|
| frank | theta=3.9633 | 43.79 | -85.6 | 0.385 | 0.000 | 0.000 |
| gaussian | rho=0.5300 | 39.41 | -76.8 | 0.356 | 0.000 | 0.000 |
| student_t | rho=0.5330, nu=64.43 | 39.45 | -74.9 | 0.358 | 0.000 | 0.000 |
| gumbel | theta=1.5375 | 36.38 | -70.8 | 0.350 | 0.000 | 0.430 |
| clayton | theta=0.6521 | 27.48 | -53.0 | 0.246 | 0.345 | 0.000 |

Selected copula by AIC: **frank**.

### Joint exceedances: empirical vs simulated

Simulated from the selected copula and selected marginals
(100,000 draws).

| Event | Empirical | Simulated |
|---|---:|---:|
| Both below own 5th percentile | 0.0084 | 0.0085 |
| Both above own 95th percentile | 0.0084 | 0.0138 |
| Both negative | 0.2762 | 0.2570 |

## Case study 2: CTAS / FAST

**Data provenance:** Historical market data: Yahoo Finance monthly adjusted close, CTAS and FAST, 2007-02 to 2026-12 (239 monthly returns).

Monthly percentage log returns. Empirical dependence: Pearson 0.541, Spearman 0.521, Kendall tau 0.367.

### Marginal fits

| Asset | Family | Parameters | AIC | |
|---|---|---|---:|---|
| CTAS | normal | mu=1.398, sd=6.976 | 1610.8 | |
| CTAS | student_t | mu=1.745, scale=4.967, df=4.11 | 1572.5 | **selected** |
| CTAS | skew_normal | xi=7.775, omega=9.452, alpha=-1.705 | 1597.6 | |
| FAST | normal | mu=1.207, sd=7.274 | 1630.7 | **selected** |
| FAST | student_t | mu=1.210, scale=7.269, df=1594.74 | 1632.7 | |
| FAST | skew_normal | xi=0.766, omega=7.287, alpha=0.076 | 1632.7 | |

### Copula fits (PIT under selected marginals), sorted by AIC

| Copula | Parameters | Log-likelihood | AIC | Implied tau | Lower tail dep. | Upper tail dep. |
|---|---|---:|---:|---:|---:|---:|
| gaussian | rho=0.5571 | 44.41 | -86.8 | 0.376 | 0.000 | 0.000 |
| student_t | rho=0.5554, nu=12.61 | 44.95 | -85.9 | 0.375 | 0.069 | 0.069 |
| clayton | theta=0.8473 | 39.96 | -77.9 | 0.298 | 0.441 | 0.000 |
| frank | theta=3.8258 | 39.59 | -77.2 | 0.375 | 0.000 | 0.000 |
| gumbel | theta=1.5382 | 37.86 | -73.7 | 0.350 | 0.000 | 0.431 |

Selected copula by AIC: **gaussian**.

### Joint exceedances: empirical vs simulated

Simulated from the selected copula and selected marginals
(100,000 draws).

| Event | Empirical | Simulated |
|---|---:|---:|
| Both below own 5th percentile | 0.0251 | 0.0086 |
| Both above own 95th percentile | 0.0126 | 0.0176 |
| Both negative | 0.2469 | 0.2479 |

Generated 2026-12-14 with R version 4.3.3 (2024-02-29).
