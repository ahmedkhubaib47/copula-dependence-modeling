# Copula Dependence Modeling

Case studies in copula-based dependence modeling for pairs of monthly financial returns, comparing marginal distributions and copula families under a consistent maximum-likelihood and AIC selection framework.

## Problem

Correlation summarizes average co-movement but says little about joint extremes. Copulas separate marginal behavior from dependence structure, allowing a direct comparison of how different dependence models describe the same return pair.

## Case Studies

- AAPL / MSFT
- CTAS / FAST

Each pair is organized as a separate case study within this repository.

## Methodology

- Financial data acquisition and monthly adjusted prices
- Logarithmic returns
- Normal, Student's t and skewed marginal distributions
- Probability integral transformations
- Maximum likelihood estimation
- Copula model comparison with AIC-based selection
- Joint return simulation

## Status

Repository reconstruction in progress. Original analyses are being recovered; where original code cannot be recovered, the implementation will be reconstructed from the documented methodology and labeled as a reconstructed implementation. Verified results will be published once checked against the originals.

## Limitations

- Monthly frequency limits tail sample size; tail-dependence estimates carry wide uncertainty.
- Static copulas assume constant dependence over the sample.

## Future Improvements

- Time-varying copula parameters
- Goodness-of-fit testing beyond AIC comparison
