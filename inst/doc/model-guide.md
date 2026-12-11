# Model guide

Reetom Gangopadhyay developed regimemix as part of his senior statistics honors thesis at Boston University, *Bayesian Nonparametric and Markovian Frameworks for Regime Identification in Financial Time Series*, which he defended in May 2026.

## Methods and sources

| Package functions | Implementation and source relationship |
| --- | --- |
| `dpm_gibbs()` | Collapsed Gaussian DPM with a normal-inverse-gamma prior and count-based allocation weights. |
| `tdpm_gibbs()`, `make_time_kernel()` | Adaptation of time-sensitive mixtures [Zhu et al., 2005], with row-normalized weights and an optional predecessor boost. |
| `tdpm_gibbs_future()` | Uses the future allocation factors in Figure 3 of Zhu et al. (2005), with normalized history weights and a cap on the log adjustment. |
| `hmm_forward_backward()`, `fit_gaussian_hmm_em()` | Gaussian HMM inference and EM [Rabiner, 1989], evaluated in log space. |
| `run_hmm_demo_3state_proxy()` | Simulated log squared returns without rolling smoothing. |
| `sv_ihmm_mcmc()` | Fixed-truncation FFBS with latent SV, inspired by Li et al. (2024); not their full inference and prediction implementation. |
| Duration helpers | Consecutive observation counts; no calendar durations, co-clustering matrices, HAC partitions, or VI scores. |
| GARCH simulators and plotting demos | GARCH simulations with fixed switch dates and random returns. |

Fox et al. (2011) model persistence through self-transition probabilities. Here, stickiness increases the weight of the preceding observation in a temporal mixture.

## Mixture model and prior convention

For a cluster, the implemented hierarchy is

```
y_i | z_i = k, mu_k, sigma2_k ~ Normal(mu_k, sigma2_k)
sigma2_k ~ InverseGamma(alpha0, beta0)
mu_k | sigma2_k ~ Normal(mu0, sigma2_k / lambda0)
```

Here inverse-gamma shape `a` and scale `b` mean a density proportional to
`v^(-a-1) * exp(-b/v)` for variance `v > 0`. The mixture concentration `alpha`
is distinct from the emission-prior shape `alpha0`.

With `n` observations in a cluster, mean `ybar`, and within-cluster squared
residual sum `S`, the posterior parameters are

```
lambda_n = lambda0 + n
mu_n     = (lambda0 * mu0 + n * ybar) / lambda_n
alpha_n  = alpha0 + n / 2
beta_n   = beta0 + S / 2 + lambda0 * n * (ybar - mu0)^2 / (2 * lambda_n)
```

The predictive distribution is Student-t with `2 * alpha_n` degrees of freedom,
location `mu_n`, and squared scale
`beta_n * (lambda_n + 1) / (alpha_n * lambda_n)`. These formulas describe the
current code. Predictive log densities are evaluated directly; the internal
centering of observations translates `mu0` as well and does not change the prior.

For the DPM, an existing cluster's weight is its membership count after removing
the current observation, multiplied by its predictive density. A new cluster's
weight is `alpha` times the prior predictive density. The sampler stores every
iteration: discard burn-in and thin explicitly if needed. The temporal samplers
instead apply `burn_in` and `thin` inside the call.

## Temporal weights, stickiness, and zero-support rules

The implemented kernel for `j < i` is

```
a_ij = -(t_idx[i] - t_idx[j]) / tau + sticky * I(j == i - 1)
U_ij = exp(a_ij) / sum_{l < i} exp(a_il)
```

Entries with `j >= i` are zero. The first row is all zero and every later row
sums to one. The code evaluates an algebraically shifted version in log space
for stability. `tau` is a time scale in the units of `t_idx`: it is
the reciprocal of an exponential decay rate `lambda`. A larger `tau` spreads support farther back. Positive `sticky`
favors the immediately preceding observation; zero removes that boost; negative
values, which the API permits, penalize the predecessor.

An additive cluster mass and a multiplicative kernel boost express a similar
persistence goal, but they are not generally numerically equivalent with the
same parameter, especially after normalization. The package implements the
normalized multiplicative version above. Renormalizing raw history changes
its mass relative to `alpha`, so concentration settings from an unnormalized
model do not transfer unchanged. Apart from the empty first row, total
historical mass is one; before using the emission likelihood, the history-only
allocation has new-cluster probability `alpha / (1 + alpha)`.

For `tdpm_gibbs()`, the support for cluster `k` is the sum of `U_ij` over earlier
members of that cluster. A cluster with **zero** support receives zero assignment
probability. There is no fallback mass for unsupported existing clusters in
this sampler. This rule is distinct from the future-aware sampler below.

The name “history-only” describes its allocation weights. Cluster predictive
densities still use other observations in the current full-data partition,
including later observations. It is not an online filtering algorithm.

## Future adjustment

`tdpm_gibbs_future()` uses the same backward kernel and asks how moving the
current observation would change the historical support of later observations
in each candidate cluster. It sums changes in log support and clips the result
to `[-future_cap, future_cap]`. For later support below `1e-12`, the helper uses
`log(alpha)`. For an existing candidate with zero historical support, this
sampler also uses `log(alpha)` as its historical term.

This differs from `tdpm_gibbs()`, which excludes zero-support candidates.
Consequently, setting `future_cap = 0` does **not** generally make the two
samplers identical. Symmetric or hybrid two-sided kernels are not implemented. A future term shared by every candidate cancels during normalization.

Capping and fallback rules are substantive parts of this research update;
clipping is not merely an alternative exact numerical evaluation of an
uncapped posterior. The package makes no general claim of exact Gibbs sampling
for the conceptual two-sided prior.

## HMM interpretation and the volatility proxy

The finite model has Gaussian emissions with means `mu[k]`, standard deviations
`sigma[k]`, and row-stochastic transition matrix `A`. Filtered probabilities
condition on observations through that time, with model parameters held fixed;
smoothed probabilities condition on the full series. If parameters were fitted
on the full series, even the filtered output is not an out-of-sample evaluation.
The package computes these recursions in log space rather than multiplying raw
densities in ordinary probability space. Ordinary-scale outputs can
underflow; the returned log fields preserve their log-scale representations.

`fit$state` is the per-time maximum smoothed probability. It is **not** a Viterbi
path and is not necessarily a valid joint path when transitions contain zeros.
`converged` reports the EM stopping criterion, not Bayesian chain convergence or
attainment of a global likelihood maximum. `loglik_trace` includes the initial
fit and each accepted update. Multiple initializations can lead to different
local optima.

By default, fitted states are sorted by emission **standard deviation**, and
`high_vol_state`, `filtered_prob`, and `smoothed_prob` refer to the largest
`sigma`. For a log-volatility proxy, `sigma` measures dispersion of the proxy
within a state; its largest value need not identify the state with the highest
mean proxy level. If the intended definition is highest mean log proxy, use
`k_high <- which.max(fit$mu)` and `fit$gamma[, k_high]`. This is a different
interpretation, not a relabeling that the package silently applies.

A smoothed proxy is `log(RV10 + eps)`, where `RV10` is a trailing
10-observation mean of squared returns. Construct it
explicitly and remove the initial missing values together with their dates:

```r
rv10 <- as.numeric(stats::filter(r^2, rep(1 / 10, 10), sides = 1))
keep <- is.finite(rv10)
x <- log(rv10[keep] + 1e-8)
fit <- fit_gaussian_hmm_em(x, K = 3)
k_high <- which.max(fit$mu)
high_mean_proxy_probability <- fit$gamma[, k_high]
# If dates are available, align them with dates[keep].
```

`run_hmm_demo_3state_proxy()` instead uses `log(r^2 + eps)` with simulated
returns. Its plot shows the smoothed probability of the state with the highest mean log proxy.

## SV model, priors, retention, and predictive limitations

The package uses the following high-level emission and volatility structure:

```
r_t | state_t, h_t ~ Normal(mu[state_t], omega2[state_t] * exp(h_t))
h_t = phi * h_(t-1) + v_t,  v_t ~ Normal(0, sigma2_v)
```

The sampler uses a fixed `K_trunc`; `K_active` is the number of occupied labels
in each draw, not a learned truncation level. The concentration hyperparameters
`a_eta`, `b_eta`, `a_alp`, `b_alp` use **shape/rate** gamma conventions and default
to 2 and 8. The innovation-variance prior uses inverse-gamma shape `sv_a = 5`
and scale `sv_b = 0.25`. The implementation accepts
`phi` proposals only when `abs(phi) < 0.9999`. These are package defaults.

`n_burnin` is discarded internally; `n_draws` is the number subsequently stored.
There is no SV `thin` argument. Thinning, if desired, is performed afterward.
Compare separate chains when assessing mixing. The package does not
calculate ESS or Gelman–Rubin statistics itself. Use distinct seeds for separate
chains: call `set.seed()` before each sampler call to reproduce a run. The sampler itself uses the caller's RNG stream. Inspect traces and effective sample sizes for `phi` and the innovation variance before summarizing the chains.

Matrices have draws in rows and time in columns. `mu_st` and `omega2_st` are
parameters selected along each sampled state path; they are not draws-by-states
parameter tables. Raw labels are not aligned across draws or chains. Use
label-invariant summaries or an explicit alignment procedure before comparing
state-specific posterior summaries.

`predictive_lpl()` propagates volatility one step while retaining the emission
parameters of the state at `t0`. It does not simulate or integrate a transition
into another state. It is therefore a conditional same-state diagnostic, not
the full IHMM predictive density of Li et al. (2024). A fit using observations
beyond `t0` also contains future information.

## Reproducing the thesis analysis

The empirical scripts construct the rolling proxy before selecting the 200 SPY observations. They also set the priors, select tuning parameters and summarize the resulting partitions. To reproduce a run, record the data, script version, seed, burn-in and thinning interval. The packaged samplers differ from those scripts in their numerical calculations and random draws.

## References

- **Zhu, X., Ghahramani, Z., and Lafferty, J. (2005).** *Time-Sensitive Dirichlet
  Process Mixture Models*. CMU-CALD-05-104, Carnegie Mellon University, May.
  [Author-hosted report](https://pages.cs.wisc.edu/~jerryzhu/pub/tdpmTR.pdf).
- **Fox, E. B., Sudderth, E. B., Jordan, M. I., and Willsky, A. S. (2011).**
  *A Sticky HDP-HMM with Application to Speaker Diarization*. The Annals of
  Applied Statistics, 5(2A), 1020–1056.
  [DOI: 10.1214/10-AOAS395](https://doi.org/10.1214/10-AOAS395).
- **Rabiner, L. R. (1989).** *A Tutorial on Hidden Markov Models and Selected
  Applications in Speech Recognition*. Proceedings of the IEEE, 77(2), 257–286.
  [Author-hosted article](https://web.ece.ucsb.edu/Faculty/Rabiner/ece259/Reprints/tutorial%20on%20hmm%20and%20applications.pdf).
- **Li, C., Maheu, J. M., and Yang, Q. (2024).** *An Infinite Hidden Markov Model
  with Stochastic Volatility*. Journal of Forecasting, 43(6), 2187–2211.
  [DOI: 10.1002/for.3123](https://doi.org/10.1002/for.3123).
