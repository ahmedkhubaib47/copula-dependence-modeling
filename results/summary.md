# Results summary

## Case study 1: AAPL / MSFT

**Data provenance:** Historical market data: Yahoo Finance monthly adjusted close, AAPL, MSFT, 2007-02 to 2026-12 (239 monthly returns).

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

### Rolling dependence dynamics (60-month windows)

Rolling Kendall tau ranges from 0.238 (window ending 2015-09) to 0.532 (window ending 2022-09); first window 0.460, last window 0.381, full-sample tau 0.382. Empirical chi(0.10) averages 0.308 in the lower tail (range 0.000-0.833) and 0.283 in the upper tail (range 0.000-0.500), against 0.10 under independence. Each 60-month window contains only about 6 observations beyond the 10th percentile, so chi moves in steps of roughly 1/6 and is a noisy diagnostic, not a precise tail-dependence estimate. Episode markers in the figure show when a crisis month enters the window; it then remains in the window for 60 months. The first window (2007-02 to 2012-01) already contains the 2008-09 financial crisis and the 2011 euro-area debt crisis, which therefore have no separate marker.

Figure: `results/aapl_msft_rolling_dependence.png` (SVG alongside).

### Conditional exceedance probabilities (joint-crash risk)

P(MSFT below its q-quantile | AAPL below its q-quantile). Model values are C(q, q)/q under each fitted copula; empirical values condition on the AAPL tail. Under independence the value equals q; under comonotonicity it equals 1.

| q | Empirical | frank | gaussian | student_t | gumbel | clayton | Independence |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.167 (2/12 months) | 0.169 | 0.262 | 0.271 | 0.182 | 0.387 | 0.05 |
| 0.10 | 0.292 (7/24 months) | 0.292 | 0.343 | 0.349 | 0.269 | 0.414 | 0.10 |

At q = 0.05 the empirical conditional probability is 0.167, i.e. 3.3x the independence benchmark; the AIC-selected frank copula implies 0.169. Empirical values rest on 12 conditioning months at q = 0.05, so they carry wide binomial uncertainty and should be read as orders of magnitude.

Figure: `results/aapl_msft_conditional_exceedance.png` (SVG alongside).

### Regime split: pre-2020 vs post-2020

Rank-based pseudo-observations recomputed within each regime; all five families refitted. Pre-2020: 155 months (2007-02 to 2019-12), empirical tau 0.365, best by AIC: frank. Post-2020: 84 months (2020-01 to 2026-12), empirical tau 0.433, best by AIC: frank. AIC is comparable across families within a regime only (sample sizes differ). The post-2020 regime has 84 monthly observations, so its parameters -- tail-dependence parameters especially -- are imprecise; differences are descriptive, not tested.

| Copula | Pre-2020 params | Pre AIC | Pre implied tau | Post-2020 params | Post AIC | Post implied tau |
|---|---|---:|---:|---|---:|---:|
| gaussian | rho=0.5282 | -45.0 | 0.354 | rho=0.6226 | -35.1 | 0.428 |
| student_t | rho=0.5291, nu=105.12 | -43.0 | 0.355 | rho=0.6227, nu=8628.26 | -33.1 | 0.428 |
| clayton | theta=0.7991 | -37.0 | 0.285 | theta=1.0135 | -29.0 | 0.336 |
| gumbel | theta=1.4782 | -38.6 | 0.324 | theta=1.6441 | -29.6 | 0.392 |
| frank | theta=3.7194 | -48.0 | 0.367 | theta=4.5806 | -35.4 | 0.429 |

### Bootstrap confidence intervals (frank copula)

Pairs bootstrap over PIT rows, B = 500 replicates, 0 failures, 95% percentile intervals. Marginal estimation uncertainty is not propagated and months are treated as exchangeable. Tail-dependence intervals of [0, 0] are structural (the selected family imposes zero tail dependence), not evidence that tail dependence is absent.

| Quantity | Estimate | 95% CI | Bootstrap SE |
|---|---:|---:|---:|
| theta | 3.9633 | [3.1969, 4.7775] | 0.4159 |
| Implied Kendall tau | 0.3854 | [0.3242, 0.4425] | 0.0311 |
| Lower tail dependence | 0.0000 | [0.0000, 0.0000] | 0.0000 |
| Upper tail dependence | 0.0000 | [0.0000, 0.0000] | 0.0000 |
| Cond. exceedance q=0.05 | 0.1690 | [0.1440, 0.1951] | 0.0134 |
| Cond. exceedance q=0.10 | 0.2916 | [0.2542, 0.3291] | 0.0197 |

Figure: `results/aapl_msft_bootstrap.png` (SVG alongside).

## Case study 2: CTAS / FAST

**Data provenance:** Historical market data: Yahoo Finance monthly adjusted close, CTAS, FAST, 2007-02 to 2026-12 (239 monthly returns).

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
| Both below own 5th percentile | 0.0251 | 0.0092 |
| Both above own 95th percentile | 0.0126 | 0.0170 |
| Both negative | 0.2469 | 0.2509 |

### Rolling dependence dynamics (60-month windows)

Rolling Kendall tau ranges from 0.177 (window ending 2017-02) to 0.575 (window ending 2025-01); first window 0.405, last window 0.394, full-sample tau 0.367. Empirical chi(0.10) averages 0.383 in the lower tail (range 0.000-0.833) and 0.345 in the upper tail (range 0.000-0.833), against 0.10 under independence. Each 60-month window contains only about 6 observations beyond the 10th percentile, so chi moves in steps of roughly 1/6 and is a noisy diagnostic, not a precise tail-dependence estimate. Episode markers in the figure show when a crisis month enters the window; it then remains in the window for 60 months. The first window (2007-02 to 2012-01) already contains the 2008-09 financial crisis and the 2011 euro-area debt crisis, which therefore have no separate marker.

Figure: `results/ctas_fast_rolling_dependence.png` (SVG alongside).

### Conditional exceedance probabilities (joint-crash risk)

P(FAST below its q-quantile | CTAS below its q-quantile). Model values are C(q, q)/q under each fitted copula; empirical values condition on the CTAS tail. Under independence the value equals q; under comonotonicity it equals 1.

| q | Empirical | gaussian | student_t | clayton | frank | gumbel | Independence |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.500 (6/12 months) | 0.280 | 0.311 | 0.463 | 0.165 | 0.182 | 0.05 |
| 0.10 | 0.500 (12/24 months) | 0.361 | 0.379 | 0.481 | 0.285 | 0.270 | 0.10 |

At q = 0.05 the empirical conditional probability is 0.500, i.e. 10.0x the independence benchmark; the AIC-selected gaussian copula implies 0.280. Empirical values rest on 12 conditioning months at q = 0.05, so they carry wide binomial uncertainty and should be read as orders of magnitude.

Figure: `results/ctas_fast_conditional_exceedance.png` (SVG alongside).

### Regime split: pre-2020 vs post-2020

Rank-based pseudo-observations recomputed within each regime; all five families refitted. Pre-2020: 155 months (2007-02 to 2019-12), empirical tau 0.317, best by AIC: clayton. Post-2020: 84 months (2020-01 to 2026-12), empirical tau 0.468, best by AIC: student_t. AIC is comparable across families within a regime only (sample sizes differ). The post-2020 regime has 84 monthly observations, so its parameters -- tail-dependence parameters especially -- are imprecise; differences are descriptive, not tested.

| Copula | Pre-2020 params | Pre AIC | Pre implied tau | Post-2020 params | Post AIC | Post implied tau |
|---|---|---:|---:|---|---:|---:|
| gaussian | rho=0.4962 | -38.4 | 0.331 | rho=0.7025 | -50.3 | 0.496 |
| student_t | rho=0.4946, nu=29.80 | -36.5 | 0.329 | rho=0.6845, nu=3.31 | -51.8 | 0.480 |
| clayton | theta=0.8289 | -39.1 | 0.293 | theta=1.4760 | -46.3 | 0.425 |
| gumbel | theta=1.4011 | -29.2 | 0.286 | theta=1.9136 | -49.2 | 0.477 |
| frank | theta=3.1166 | -33.8 | 0.317 | theta=5.2839 | -43.3 | 0.474 |

### Bootstrap confidence intervals (gaussian copula)

Pairs bootstrap over PIT rows, B = 500 replicates, 0 failures, 95% percentile intervals. Marginal estimation uncertainty is not propagated and months are treated as exchangeable. Tail-dependence intervals of [0, 0] are structural (the selected family imposes zero tail dependence), not evidence that tail dependence is absent.

| Quantity | Estimate | 95% CI | Bootstrap SE |
|---|---:|---:|---:|
| rho | 0.5571 | [0.4778, 0.6453] | 0.0424 |
| Implied Kendall tau | 0.3762 | [0.3171, 0.4465] | 0.0326 |
| Lower tail dependence | 0.0000 | [0.0000, 0.0000] | 0.0000 |
| Upper tail dependence | 0.0000 | [0.0000, 0.0000] | 0.0000 |
| Cond. exceedance q=0.05 | 0.2803 | [0.2306, 0.3452] | 0.0288 |
| Cond. exceedance q=0.10 | 0.3606 | [0.3106, 0.4236] | 0.0285 |

Figure: `results/ctas_fast_bootstrap.png` (SVG alongside).

## Three-asset extension: AAPL / MSFT / NVDA

**Data provenance:** Historical market data: Yahoo Finance monthly adjusted close, AAPL, MSFT, NVDA, 2007-02 to 2026-12 (239 monthly returns). NVDA downloaded via the Yahoo Finance pipeline in R/data.R.

### Selected marginals

| Asset | Family | Parameters |
|---|---|---|
| AAPL | student_t | mu=2.411, scale=7.300, df=7.71 |
| MSFT | student_t | mu=1.305, scale=6.312, df=12.28 |
| NVDA | student_t | mu=2.937, scale=10.950, df=5.71 |

### Pairwise copula fits (best of five families by AIC, per pair)

| Pair | Empirical tau | Best copula | Parameters | AIC | Implied tau |
|---|---:|---|---|---:|---:|
| AAPL / MSFT | 0.382 | frank | theta=3.9633 | -85.6 | 0.385 |
| AAPL / NVDA | 0.329 | gaussian | rho=0.4860 | -62.4 | 0.323 |
| MSFT / NVDA | 0.381 | frank | theta=3.9770 | -82.3 | 0.386 |

### Simplified Gaussian C-vine (root: AAPL)

Tree 1: rho(AAPL,MSFT) = 0.5300, rho(AAPL,NVDA) = 0.4860. Tree 2 conditional pair: rho(MSFT,NVDA | AAPL) = 0.3657, estimated on Rosenblatt transforms u2|1 = C(u2|u1), u3|1 = C(u3|u1) under the simplified-vine assumption. Implied unconditional rho(MSFT,NVDA) = 0.5286. Vine log-likelihood 88.78, AIC -171.6 (k = 3). With Gaussian pair copulas the vine is equivalent to a trivariate Gaussian copula and has zero tail dependence; the joint-exceedance check below shows what that costs in the lower tail.

| Pair | Empirical tau | Vine-implied tau |
|---|---:|---:|
| AAPL / MSFT | 0.382 | 0.356 |
| AAPL / NVDA | 0.329 | 0.323 |
| MSFT / NVDA | 0.381 | 0.355 |

### Joint exceedances: empirical vs vine-simulated

Simulated from the fitted C-vine (100,000 draws) on the PIT scale;
empirical counts in parentheses.

| Event | Empirical | Vine simulated |
|---|---:|---:|
| All three below 5th percentile | 0.0042 (1 month(s)) | 0.0050 |
| At least two below 5th percentile | 0.0460 (11 month(s)) | 0.0270 |
| All three below 10th percentile | 0.0293 (7 month(s)) | 0.0160 |
| At least two below 10th percentile | 0.0837 (20 month(s)) | 0.0660 |

Figure: `results/three_asset_nvda_vine.png` (SVG alongside).

Generated 2026-12-16 with R version 4.3.3 (2024-02-29). Script runtime 96.5 seconds.
