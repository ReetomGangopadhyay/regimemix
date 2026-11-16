library(regimemix)

# Packaging preserves stochastic mixture outputs on ordinary input.
set.seed(42)
y <- c(rnorm(15, -1), rnorm(15, 1))
for (sampler in list(dpm_gibbs, tdpm_gibbs, tdpm_gibbs_future)) {
  args <- list(y = y, its = 12)
  if (!identical(sampler, dpm_gibbs)) args <- c(args, list(burn_in = 4, thin = 2))
  if (identical(sampler, tdpm_gibbs_future)) args$verbose <- FALSE
  fit <- do.call(sampler, args)
  stopifnot(ncol(fit$Z_samples) == length(y), all(fit$Z_samples >= 1),
            length(unique(fit$final_assignments)) == fit$K,
            identical(sort(unlist(fit$clusters, use.names = FALSE)), seq_along(y)))
}
U <- make_time_kernel(1:10)
stopifnot(all(U[upper.tri(U, diag = TRUE)] == 0),
          max(abs(rowSums(U)[-1] - 1)) < 1e-12,
          identical(dim(make_time_kernel(1)), c(1L, 1L)))
for (sampler in list(tdpm_gibbs, tdpm_gibbs_future)) {
  args <- list(y = 0, its = 4, burn_in = 2, thin = 1)
  if (identical(sampler, tdpm_gibbs_future)) args$verbose <- FALSE
  stopifnot(all(do.call(sampler, args)$Z_samples == 1))
}
stopifnot(identical(run_lengths(c(1,1,2))$duration, c(2L,1L)),
          count_runs(integer(0)) == 0L,
          short_run_fraction(c(1,1,2), 2) == 1/3,
          nrow(summarize_durations(matrix(c(1,1,2), 1))) == 2)

# Compare forward-backward likelihood with exhaustive state enumeration.
A <- matrix(c(.9,.1,.2,.8), 2, byrow = TRUE)
mu <- c(-1,1); sigma <- c(.5,1); pi0 <- c(.7,.3); obs <- c(-.5,.2,1)
fb <- hmm_forward_backward(obs, A, mu, sigma, pi0)
paths <- as.matrix(expand.grid(rep(list(1:2), length(obs))))
prob <- apply(paths, 1, function(s) pi0[s[1]] *
  prod(dnorm(obs, mu[s], sigma[s])) * prod(A[cbind(s[-length(s)], s[-1])]))
stopifnot(abs(fb$loglik - log(sum(prob))) < 1e-10,
          max(abs(rowSums(fb$gamma) - 1)) < 1e-12)
for (t in seq_along(obs)) for (k in 1:2) {
  stopifnot(abs(fb$gamma[t,k] - sum(prob[paths[,t] == k])/sum(prob)) < 1e-10)
}
fit <- fit_gaussian_hmm_em(y, init_sigma = c(2,.3), init_prob = c(.8,.2),
                           n_iter = 4, verbose = FALSE)
recomputed <- hmm_forward_backward(y, fit$A, fit$mu, fit$sigma, fit$init_prob)
stopifnot(is.finite(fit$loglik), max(abs(fit$gamma - recomputed$gamma)) < 1e-10)
for (a in c(.1,.4,.9)) {
  A <- matrix(c(a,1-a,.2,.8),2,byrow=TRUE)
  pi0 <- regimemix:::stationary_dist(A)
  stopifnot(max(abs(pi0 %*% A - pi0)) < 1e-10)
}
for (k in c(2,6)) {
  fit <- sv_ihmm_mcmc(y, K_trunc = k, n_burnin = 2, n_draws = 3, verbose_every = 0)
  stopifnot(identical(dim(fit$state), c(3L,30L)), all(is.finite(fit$h)),
            all(fit$state >= 1 & fit$state <= k), all(fit$sigma2_v > 0),
            is.finite(predictive_lpl(y, fit, 10)))
}
