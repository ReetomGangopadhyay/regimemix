library(regimemix)
set.seed(42)
r <- c(rnorm(40, 0, 0.01), rnorm(40, 0, 0.04), rnorm(40, 0, 0.02))

# The empirical proxy uses a trailing 10-observation mean
rv10 <- as.numeric(stats::filter(r^2, rep(1 / 10, 10), sides = 1))
keep <- is.finite(rv10)
x <- log(rv10[keep] + 1e-8)
stopifnot(length(x) == length(r) - 9L)

proxy_hmm <- fit_gaussian_hmm_em(x, K = 3, n_iter = 100)
# Choose largest MEAN proxy explicitly; high_vol_state chooses largest sigma.
k_high <- which.max(proxy_hmm$mu)
high_mean_proxy_probability <- proxy_hmm$gamma[, k_high]
stopifnot(all(is.finite(high_mean_proxy_probability)))

# the package NEVER standardizes data implicitly.
y <- as.numeric(scale(x))
mixture <- tdpm_gibbs(y, alpha = 0.1, tau = 10, sticky = 1,
                      its = 40, burn_in = 20, thin = 2)
durations <- summarize_durations(mixture$Z_samples)
stopifnot(nrow(mixture$Z_samples) == 10L, all(durations$duration > 0))

chains <- lapply(c(101, 202), function(seed) {
  set.seed(seed)
  sv_ihmm_mcmc(r, K_trunc = 6, n_burnin = 10, n_draws = 20)
})
indices <- seq.int(1L, nrow(chains[[1]]$h), by = 2L)
phi_draws <- lapply(chains, function(fit) fit$phi[indices])
stopifnot(length(phi_draws[[1]]) == 10L)
