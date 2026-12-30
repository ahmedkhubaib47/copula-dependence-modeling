# Copula Dependence Modeling

Ahmed Khubaib — MS in Quantitative Risk Analysis and Management, Georgia State University (expected May 2027); BSc (Hons) Management Science, LUMS

## Abstract

This repository presents case studies in copula-based dependence modeling for monthly financial returns (Yahoo Finance monthly adjusted close, February 2007 to December 2026, 239 monthly percentage log returns), comparing marginal distributions and five copula families under a common maximum-likelihood and AIC framework, extended with rolling dependence dynamics, conditional joint lower-tail probabilities, a pre/post-2020 regime split, bootstrap confidence intervals, and a three-asset Gaussian C-vine. For AAPL/MSFT, the tail-independent Frank copula fits best (AIC -85.6) and its implied conditional lower-tail probability at q = 0.05 (16.9%) matches the empirical 16.7%. For CTAS/FAST, the Gaussian copula wins on AIC (-86.8, rho = 0.557) yet implies a conditional lower-tail probability of only 28.0% against an empirical 50.0%, so global fit and tail adequacy point to different families — a tension reported rather than resolved by assertion. The Gaussian C-vine for AAPL/MSFT/NVDA similarly understates multi-asset joint tail events (all three below their 10th percentile: 2.93% empirical against 1.60% simulated).

Case studies in copula-based dependence modeling for monthly financial
returns, comparing marginal distributions and copula families under a
consistent maximum-likelihood and AIC selection framework — extended with
rolling dependence dynamics, conditional joint lower-tail probabilities, a
pre/post-2020 regime split, bootstrap confidence intervals, and a
three-asset C-vine.

## Research question and contribution

Correlation summarizes average co-movement but says little about joint
extremes, and nothing about whether dependence itself changes over time.
Copulas separate marginal behavior from dependence structure, allowing a
direct comparison of how different dependence models describe the same
returns — including the question that matters for risk: given that one
asset is in its lower tail, how likely is the other to be there too?

The contribution is comparative and diagnostic: the same pipeline is applied across pairs and a triple, and AIC selection is checked against empirical joint-tail frequencies, rolling dependence, regime splits, and bootstrap intervals, showing where the AIC-preferred family is and is not adequate for tail-risk questions. Copula densities, CDFs, conditional exceedance probabilities, and the vine machinery are implemented directly in base R.

## Case Studies

- **AAPL / MSFT** (large-cap technology pair)
- **CTAS / FAST** (industrial services / distribution pair)
- **AAPL / MSFT / NVDA** (three-asset extension: pairwise fits plus a
  simplified Gaussian C-vine with AAPL as root)

Each pair is run through the same pipeline in
`scripts/run_case_studies.R`; full generated output is in
`results/summary.md`, figures in `results/` (PNG + SVG).

## Data

**Historical market data** for all results below: Yahoo Finance monthly
adjusted close, February 2007 to December 2026, 239 monthly percentage
log returns per pair/triple. Downloaded prices are cached under
`data/raw/` (git-ignored); NVDA was downloaded through the same pipeline
(`R/data.R`). Series are aligned by calendar month, because the final
in-progress monthly bar carries the download date, which differs across
symbols fetched on different days. That final month (December 2026) is
therefore a partial month at download time — a stated caveat on the last
observation. If a pair download is unavailable, that case study falls
back to a documented Student-t-copula simulation (`R/data.R`) and its
results are labeled as simulated; if NVDA specifically is unavailable,
the third asset falls back to CTAS (already cached) and the summary
says so. Neither fallback was used for the results below.

**Access and licensing.** Prices are retrieved from Yahoo Finance by `R/data.R` and cached under `data/raw/` (git-ignored); the downloaded price history is not redistributed in this repository and remains subject to Yahoo's terms of use. Simulation fallbacks exist for unavailable downloads and are labeled as simulated wherever used; neither fallback was used for the results reported here.

## Methodology

- Monthly adjusted prices and percentage log returns.
- Marginal fits per asset: normal, scaled Student-t, and Azzalini
  skew-normal (density, CDF via Owen's T, and quantiles implemented in
  `R/marginals.R`), compared by AIC.
- Probability integral transformation under each asset's selected
  marginal.
- Copula MLE for five families — Gaussian, Student-t, Clayton, Gumbel,
  Frank — implemented directly in base R (`R/copulas.R`), compared by
  AIC, with implied Kendall's tau and lower/upper tail-dependence
  coefficients per family. Copula CDFs are also implemented (closed form
  for Archimedean families; one-dimensional conditional integrals for
  Gaussian/Student-t), giving conditional exceedance probabilities
  `P(V <= q | U <= q) = C(q, q) / q`.
- Joint simulation (100,000 draws) from the selected copula and
  marginals, checked against empirical joint exceedances.
- **Rolling dynamics** (`R/dynamics.R`): 60-month rolling Kendall tau
  and empirical tail dependence `chi(q) = P(V <= q | U <= q)` at
  q = 0.10 (and its upper-tail analog), from within-window ranks,
  annotated with market episodes (2008-09 financial crisis, 2011
  euro-area debt crisis, 2020-03 COVID crash, 2022 inflation bear
  market).
- **Conditional exceedance**: empirical
  `P(Y below its q-quantile | X below its q-quantile)` at q = 0.05 and
  0.10 against the value implied by each fitted copula. Independence
  implies the value q; comonotonicity implies 1.
- **Regime split**: pre-2020 (155 months) vs post-2020 (84 months)
  copula refits on within-regime rank pseudo-observations. AIC is
  comparable across families within a regime only.
- **Bootstrap** (`R/bootstrap.R`): pairs bootstrap over PIT rows,
  500 replicates, 95% percentile intervals for the selected copula's
  parameter, implied tau, tail dependence, and conditional exceedance
  probabilities. Marginal estimation uncertainty is not propagated.
- **C-vine** (`R/vine.R`): three-asset simplified C-vine with Gaussian
  pair copulas — tree 1 pairs against the root, tree 2 conditional pair
  estimated on Rosenblatt (h-function) transforms, sequential MLE,
  inverse-Rosenblatt simulation. With Gaussian pairs the vine is
  equivalent to a trivariate Gaussian copula; the explicit vine
  machinery is the same construction a tail-dependent (e.g.
  Student-t/Clayton pair) vine would use, and the Gaussian case's zero
  tail dependence is checked against empirical joint exceedances.

## Results

From `results/summary.md` (generated by the case-study script):

### AAPL / MSFT

- Empirical dependence: Pearson 0.503, Spearman 0.558, Kendall tau 0.382.
- Marginals: scaled Student-t selected for both (AAPL df 7.71; MSFT df
  12.28). Skew-normal adds nothing (alpha near 0 for both).
- Copula AIC ranking: **Frank** (-85.6, theta 3.96) < Gaussian (-76.8) <
  Student-t (-74.9, nu 64 — effectively Gaussian) < Gumbel (-70.8) <
  Clayton (-53.0). At monthly frequency there is no evidence of tail
  dependence for this pair; the symmetric, tail-independent Frank copula
  fits best.
- Joint exceedances: simulated both-below-5th-percentile rate 0.85% vs
  empirical 0.84% — a close match. Simulated both-above-95th rate
  (1.38%) overshoots the empirical 0.84%, so the fit is better in the
  lower tail than the upper.
- **Rolling dynamics:** 60-month Kendall tau ranges from 0.238 (window
  ending 2015-09) to 0.532 (ending 2022-09); first window 0.460, last
  0.381. Dependence weakened through the mid-2010s and strengthened
  into the COVID/2022 period before easing. Empirical chi(0.10)
  averages 0.308 (lower) and 0.283 (upper) vs 0.10 under independence,
  but each window has only ~6 tail observations, so chi is a noisy,
  step-wise diagnostic (range 0.000–0.833 lower).
- **Conditional exceedance:** given AAPL in its bottom 5% of months,
  MSFT was also in its bottom 5% in 16.7% of cases (2/12 months) —
  3.3x independence, and almost exactly the Frank model's 16.9%.
  Clayton would imply 38.7%, far above what occurred. At q = 0.10,
  empirical 29.2% vs Frank 29.2%. For this pair the AIC winner also
  matches the empirical joint lower-tail frequency closely.
- **Regime split:** empirical tau rises from 0.365 pre-2020 to 0.433
  post-2020; Frank is AIC-best in both regimes (theta 3.72 → 4.58).
  Student-t nu diverges in both regimes (105, then ~8600), i.e. no tail
  dependence detected in either.
- **Bootstrap (Frank, B = 500):** theta 3.96, 95% CI [3.20, 4.78];
  implied tau 0.385 [0.324, 0.443]; conditional exceedance at q = 0.05
  is 0.169 [0.144, 0.195]. The [0, 0] tail-dependence interval is
  structural (Frank imposes it), not evidence of absence.

### CTAS / FAST

- Empirical dependence: Pearson 0.541, Spearman 0.521, Kendall tau 0.367.
- Marginals: scaled Student-t selected for CTAS (df 4.11, heavy tails);
  normal selected for FAST (t df estimate diverges, i.e. no fat tails
  detected).
- Copula AIC ranking: **Gaussian** (-86.8, rho 0.557) < Student-t
  (-85.9, rho 0.555, nu 12.6, tail dependence 0.069) < Clayton (-77.9) <
  Frank (-77.2) < Gumbel (-73.7). Gaussian and Student-t are within 1
  AIC point, so the data do not clearly distinguish zero from modest
  tail dependence.
- Joint exceedances expose the cost of the Gaussian choice: both stocks
  fell below their own 5th percentile in 2.51% of months empirically,
  but the fitted Gaussian model simulates only 0.92% — roughly a
  threefold understatement of joint lower-tail frequency. AIC prefers
  Gaussian overall, yet for tail-risk purposes the near-tied Student-t
  copula is the safer description. This tension is reported rather than
  resolved by assertion.
- **Rolling dynamics:** 60-month tau ranges from 0.177 (ending 2017-02)
  to 0.575 (ending 2025-01); first window 0.405, last 0.394. Empirical
  chi(0.10) averages 0.383 (lower) and 0.345 (upper) — persistently far
  above the 0.10 independence level, consistent with the joint lower-tail
  evidence above, subject to the same small-tail-sample noise.
- **Conditional exceedance:** given CTAS in its bottom 5%, FAST was also
  in its bottom 5% in 50.0% of cases (6/12 months) — 10x independence.
  The AIC-selected Gaussian implies only 28.0%, Student-t 31.1%, while
  Clayton (AIC-worse overall) implies 46.3%, closest to empirical. At
  q = 0.10: empirical 50.0% (12/24) vs Gaussian 36.1%, Clayton 48.1%.
  Model choice by global AIC materially understates joint lower-tail risk
  for this pair; a tail-focused criterion would choose differently.
- **Regime split:** empirical tau rises from 0.317 pre-2020 to 0.468
  post-2020. Clayton is AIC-best pre-2020 (theta 0.83); post-2020
  Student-t is best with nu = 3.31 (strong tail dependence) and
  Gaussian rho rises 0.496 → 0.703. With only 84 post-2020 months the
  nu estimate is imprecise, but both regimes point to lower-tail
  dependence that the full-sample Gaussian selection hides.
- **Bootstrap (Gaussian, B = 500):** rho 0.557, 95% CI [0.478, 0.645];
  implied tau 0.376 [0.317, 0.447]; conditional exceedance at q = 0.05
  is 0.280 [0.231, 0.345] — the entire interval lies well below the
  empirical 0.500, so parameter uncertainty within the Gaussian family
  does not explain the joint lower-tail gap; it is a family-choice
  (tail-dependence) issue, not a parameter issue.

### AAPL / MSFT / NVDA: pairwise fits and C-vine

- NVDA marginal: scaled Student-t (df 5.71). Pairwise best copulas:
  AAPL/MSFT Frank (AIC -85.6), AAPL/NVDA Gaussian (rho 0.486, AIC
  -62.4), MSFT/NVDA Frank (theta 3.98, AIC -82.3). Empirical taus:
  0.382, 0.329, 0.381.
- Gaussian C-vine (root AAPL): rho(AAPL,MSFT) = 0.530,
  rho(AAPL,NVDA) = 0.486, conditional rho(MSFT,NVDA | AAPL) = 0.366,
  implying unconditional rho(MSFT,NVDA) = 0.529. Log-likelihood 88.78,
  AIC -171.6 (k = 3). Vine-implied taus (0.356, 0.323, 0.355) sit
  slightly below empirical taus, as Gaussian-implied tau does for these
  pairs generally.
- Joint exceedances (PIT scale, 100,000 vine draws): all three below
  their 10th percentile occurred in 2.93% of months (7 months) vs
  1.60% simulated; at least two below the 5th percentile 4.60%
  (11 months) vs 2.70% simulated; at least two below the 10th 8.37%
  (20 months) vs 6.60%. All three below the 5th percentile is 0.42%
  (a single month) vs 0.50% simulated — too rare to judge. The
  Gaussian vine's zero tail dependence understates multi-asset joint
  tail events by roughly a third to a half at the 10% level; a
  Student-t pair-copula vine is the natural next step.

![Rolling 60-month dependence, AAPL/MSFT](results/aapl_msft_rolling_dependence.png)

![Conditional lower-tail exceedance, CTAS/FAST](results/ctas_fast_conditional_exceedance.png)

## Repository structure

| Path | Contents |
|---|---|
| `R/copulas.R` | Five copula families: log-densities, MLE, simulation, tail dependence, CDFs, conditional exceedance |
| `R/marginals.R` | Normal / scaled-t / skew-normal marginals, PIT, quantiles |
| `R/data.R` | Yahoo Finance monthly download + cache, month alignment, simulation fallback |
| `R/dynamics.R` | Rolling tau/chi, empirical conditional exceedance, regime split |
| `R/vine.R` | Gaussian C-vine: h-functions, Rosenblatt transform, sequential fit, simulation |
| `R/bootstrap.R` | Pairs-bootstrap CIs for copula parameters and derived quantities |
| `scripts/run_case_studies.R` | Full pipeline -> `results/summary.md` + figures |
| `tests/test_copulas.R` | Estimator recovery tests (21 checks) |
| `tests/test_extensions.R` | CDF/exceedance closed forms, rolling/regime, vine recovery, bootstrap coverage sanity (43 checks) |
| `results/` | Generated summary and figures (PNG + SVG, each SVG < 400 KB) |

## Reproducibility

```sh
Rscript tests/test_copulas.R          # estimator recovery tests (21 checks)
Rscript tests/test_extensions.R       # extension tests (43 checks)
Rscript scripts/run_case_studies.R    # all case studies -> results/summary.md + figures
```

Requires R (results generated with R 4.3.3) and the `jsonlite` package for parsing the
Yahoo Finance response. All estimators are base R; figures use base
graphics. Random seeds are fixed. The case-study script took about
1.5 minutes for the run reported here (96.5 seconds; see
`results/summary.md`); the
extension tests take well under a minute of CPU time, dominated by the
bootstrap coverage check.

Environment and seeds: results were generated with R 4.3.3; the only package dependency is `jsonlite` for parsing the Yahoo Finance response (see `DESCRIPTION`), and all estimators are base R. Seeds are fixed in `scripts/run_case_studies.R` (20261214 overall; bootstrap seeds 20261215 and 20261216 for the two pair case studies), so rerunning the commands above from the repository root regenerates `results/summary.md` and the figures, subject to the cached price data in `data/raw/`.

## Status

Reconstructed implementation, built from the documented methodology of
the original project and run on historical monthly data as described
above. The original AAPL/MSFT and CTAS/FAST analyses are still being
recovered; numbers here are from this reconstruction and have not yet
been verified against the originals. Estimators are validated by
parameter-recovery tests on simulated data (`tests/`), including AIC
model selection recovering the generating family for Clayton and Gumbel
data, vine simulation/fitting recovering known pair parameters and
pairwise taus, conditional-exceedance closed forms under independence
and comonotonicity, and bootstrap interval coverage sanity on simulated
data (20/24 nominal-90% intervals covered in the test loop).

## Limitations

- Monthly frequency limits tail sample size (239 observations; about 12
  months beyond each 5th percentile), so tail-dependence and empirical
  conditional-exceedance estimates carry wide uncertainty and AIC
  differences of ~1 point should not be over-interpreted. Empirical
  conditional exceedances at q = 0.05 condition on 12 months.
- Rolling chi(0.10) windows contain ~6 tail observations; values move
  in steps of roughly 1/6 and adjacent windows overlap by 59 months,
  so the series is smooth by construction and episode markers show
  when a crisis enters the window, not an isolated crisis effect. The
  first window (2007-02 to 2012-01) already contains the financial
  crisis and euro-area debt crisis.
- The regime split is a single fixed 2020 cut with 84 post-2020 months;
  parameter differences are descriptive and untested, and post-2020
  tail parameters (e.g. Student-t nu) are especially imprecise.
- Static copulas assume constant dependence within each estimation
  sample; the rolling results show that assumption is approximate at
  best over 20 years.
- The C-vine uses Gaussian pair copulas under the simplified-vine
  assumption, so it has zero tail dependence by construction and, as
  shown, understates joint tail events. Root choice (AAPL) is fixed,
  not selected by fit.
- Bootstrap intervals are pairs-bootstrap percentile intervals
  conditional on the PIT values: first-stage marginal estimation
  uncertainty is not propagated, and months are treated as exchangeable
  (no block structure for serial dependence or volatility clustering).
- Two-step estimation (marginals, then copula) ignores first-stage
  estimation uncertainty throughout; returns are not volatility-filtered
  (no GARCH stage), so some measured tail dependence may reflect common
  volatility regimes rather than pure copula tail dependence.
- Archimedean fits assume positive dependence, appropriate for these
  equity pairs but not general.
- The final monthly bar (December 2026) was partial at download time.

## Future improvements

- Student-t / Clayton pair-copula vine (tail-dependent pairs) and
  root/structure selection by AIC
- Time-varying copula parameters (e.g. GAS score-driven dynamics)
  instead of rolling windows and a fixed regime cut
- GARCH-filtered returns before the copula stage
- Goodness-of-fit testing beyond AIC comparison, including tail-focused
  criteria for model choice
- Block bootstrap and full two-stage (marginal + copula) bootstrap

## References

- Aas, K., Czado, C., Frigessi, A., and Bakken, H. (2009). Pair-copula constructions of multiple dependence. *Insurance: Mathematics and Economics*, 44(2), 182–198.
- Azzalini, A. (1985). A class of distributions which includes the normal ones. *Scandinavian Journal of Statistics*, 12(2), 171–178.
- Bedford, T., and Cooke, R. M. (2002). Vines: A new graphical model for dependent random variables. *Annals of Statistics*, 30(4), 1031–1068.
- Coles, S., Heffernan, J., and Tawn, J. (1999). Dependence measures for extreme value analyses. *Extremes*, 2(4), 339–365.
- Joe, H. (2014). *Dependence Modeling with Copulas*. CRC Press.
- Nelsen, R. B. (2006). *An Introduction to Copulas* (2nd ed.). Springer.
- Sklar, A. (1959). Fonctions de répartition à n dimensions et leurs marges. *Publications de l'Institut de Statistique de l'Université de Paris*, 8, 229–231.

## Citation

If you use this work, please cite it as:

> Khubaib, A. (2026). *Copula Dependence Modeling* (Version 0.1.0) [Software]. Reconstructed implementation; see the status and limitations sections above for data provenance and scope.

```bibtex
@misc{khubaib2026copuladependence,
  author  = {Khubaib, Ahmed},
  title   = {Copula Dependence Modeling},
  year    = {2026},
  version = {0.1.0},
  note    = {Reconstructed implementation; see README for data provenance and scope}
}
```

Machine-readable citation metadata are in [`CITATION.cff`](CITATION.cff).

## Author

Ahmed Khubaib — MS in Quantitative Risk Analysis and Management, Georgia State University (expected May 2027); BSc (Hons) Management Science, LUMS

## License

Code: MIT — see `LICENSE`. The Yahoo Finance price history cached under `data/raw/` is not redistributed in this repository and remains subject to Yahoo's terms of use; it is not licensed here.
