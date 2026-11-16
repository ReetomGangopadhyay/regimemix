# regimemix

regimemix fits temporal mixture models and hidden Markov models to financial time series. Reetom Gangopadhyay developed regimemix as part of his senior statistics honors thesis at Boston University, *Bayesian Nonparametric and Markovian Frameworks for Regime Identification in Financial Time Series*, which he defended in May 2026.

## Installation

From the directory containing the release archive, run

```r
install.packages("regimemix_1.0.0.tar.gz", repos = NULL, type = "source")
library(regimemix)
```

To install from a checkout, run `R CMD INSTALL regimemix` in the parent directory.

## Fit mixture and regime models

```r
library(regimemix)
set.seed(42)
y <- c(rnorm(30, -1, 0.5), rnorm(30, 1, 1))

mixture <- tdpm_gibbs(y, its = 100, burn_in = 50, thin = 5)
head(summarize_durations(mixture$Z_samples))

hmm <- fit_gaussian_hmm_em(y, K = 2, verbose = FALSE)
hmm$A
head(hmm$gamma)

# Short demonstration chain; use longer chains and convergence diagnostics
# for substantive analysis.
sv <- sv_ihmm_mcmc(y, K_trunc = 6, n_burnin = 10, n_draws = 20,
                   verbose_every = 0)
dim(sv$state)
```

For a return HMM, `high_vol_state` identifies the state with the largest return standard deviation. When modeling a log-volatility proxy, use `which.max(hmm$mu)` to identify the state with the highest mean proxy level.

## Documentation and citation

- [Model guide](inst/doc/model-guide.md) for priors, temporal weights and interpretation of fitted states.
- [Example analysis](inst/examples/model-workflow.R) for a rolling volatility proxy, mixture durations and independently seeded SV chains.
- [Bibliography](inst/doc/references.bib) for the thesis, software and research references.

Run `citation("regimemix")` to cite the software. Use `help(package = "regimemix")` for the function reference. The empirical SPY analyses, including model scoring and posterior clustering summaries, are in the thesis research scripts.

## Development

```sh
R CMD build regimemix
R CMD check --no-manual --no-vignettes regimemix_1.0.0.tar.gz
```
