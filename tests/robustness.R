library(regimemix)
expect_error <- function(expr, pattern) {
  result <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(result, "error"), grepl(pattern, conditionMessage(result)))
}
for (bad in list(numeric(0), NA_real_, Inf, "1", factor(1), matrix(1))) {
  expect_error(dpm_gibbs(bad, its = 2), "y")
  expect_error(hmm_forward_backward(bad, matrix(1), 0, 1), "y")
}
for (sampler in list(dpm_gibbs, tdpm_gibbs, tdpm_gibbs_future)) {
  expect_error(sampler(1:5, alpha = 0), "alpha")
  expect_error(sampler(1:5, its = 1.5), "its")
  expect_error(sampler(1:5, lambda0 = -1), "lambda0")
}
expect_error(tdpm_gibbs(1:5, its = 3, burn_in = 3), "retain")
expect_error(tdpm_gibbs(1:5, thin = 0), "thin")
expect_error(tdpm_gibbs(1:5, t_idx = 1:4), "t_idx")
expect_error(tdpm_gibbs_future(1:5, verbose_every = 0), "verbose_every")
expect_error(make_time_kernel(c(1,1)), "increasing")
expect_error(make_time_kernel(2:1), "increasing")
expect_error(make_time_kernel(1:3, tau = 0), "tau")
U <- make_time_kernel(c(0, 1e100, 2e100), tau = 1e-100, sticky = 1000)
stopifnot(all(is.finite(U)), all(rowSums(U)[-1] == 1))
for (sampler in list(dpm_gibbs, tdpm_gibbs, tdpm_gibbs_future)) {
  args <- list(y = 1e12 + c(-2,-1,0,1,2), mu0 = 1e12, its = 6)
  if (!identical(sampler, dpm_gibbs)) args <- c(args, list(burn_in = 2, thin = 2))
  fit <- do.call(sampler, args)
  stopifnot(all(is.finite(fit$Z_samples)))
  set.seed(15); shifted <- do.call(sampler, args)
  args$y <- args$y - 1e12; args$mu0 <- 0
  set.seed(15); centered <- do.call(sampler, args)
  stopifnot(identical(shifted, centered))
}
expect_error(run_lengths(c(1, 1.5)), "labels")
expect_error(short_run_fraction(1:3, min_run = 0), "min_run")
expect_error(summarize_durations(1:3), "matrix")
stopifnot(nrow(summarize_durations(matrix(NA_real_, 2, 3))) == 0L)

# One-state likelihood has an analytic reference even deep in the tails.
y <- c(1000, -1000, 1500)
fb <- hmm_forward_backward(y, matrix(1), 0, 1)
stopifnot(abs(fb$loglik - sum(dnorm(y, log = TRUE))) < 1e-8,
          all(fb$gamma == 1), all(is.finite(fb$log_cscale)))
# Structural zero transitions must stay impossible.
fb <- hmm_forward_backward(c(-1,1), diag(2), c(-1,1), c(1,1), c(.5,.5))
stopifnot(fb$xi[1,1,2] == 0, fb$xi[1,2,1] == 0)
one <- hmm_forward_backward(0, diag(2), c(-1,1), c(1,1))
stopifnot(all(is.finite(one$gamma)), sum(one$gamma) == 1)
expect_error(hmm_forward_backward(1, 1:4, 1:2, c(1,1)), "matrix")
expect_error(hmm_forward_backward(1, matrix(0,2,2), 1:2, c(1,1)), "positive row")
expect_error(hmm_forward_backward(1, diag(2), 1:2, c(1,-1)), "sigma")
expect_error(hmm_forward_backward(1, diag(2), 1:2, c(1,1), 1), "init_prob")
expect_error(fit_gaussian_hmm_em(1:5, n_iter = 0), "n_iter")
expect_error(fit_gaussian_hmm_em(1:5, K = 1.5), "K")
expect_error(fit_gaussian_hmm_em(1:5, init_mu = 1), "length K")
fit <- fit_gaussian_hmm_em(c(-3,-2,-1,1,2,3), n_iter = 25)
stopifnot(length(fit$loglik_trace) == fit$iterations + 1,
          tail(fit$loglik_trace, 1) == fit$loglik,
          all(diff(fit$loglik_trace) >= -1e-7), is.logical(fit$converged))
fit <- fit_gaussian_hmm_em(rep(0, 6), n_iter = 5)
stopifnot(is.finite(fit$loglik), all(is.finite(fit$gamma)))

# Check the proposal covariance against known bridge entries and definiteness.
V <- regimemix:::bridge_covariance(3, 2)
stopifnot(max(abs(V - matrix(c(1.5,1,.5,1,2,1,.5,1,1.5),3))) < 1e-12,
          min(eigen(V, symmetric = TRUE)$values) > 0)
expect_error(sv_ihmm_mcmc(1:5, n_draws = 0), "n_draws")
expect_error(sv_ihmm_mcmc(1:5, K_trunc = 2.5), "K_trunc")
expect_error(sv_ihmm_mcmc(1:5, sv_a = 0), "sv_a")
for (r in list(rep(0,5), c(0,0,0,0,10), 1:5)) {
  fit <- sv_ihmm_mcmc(r, K_trunc = 6, n_burnin = 2, n_draws = 3)
  stopifnot(all(is.finite(fit$h)), all(is.finite(fit$omega2_st)),
            all(fit$omega2_st > 0))
  expect_error(predictive_lpl(r, fit, 0), "t0")
  expect_error(predictive_lpl(r[-1], fit, 1), "matching r")
}
set.seed(1234); rng <- .Random.seed
fit1 <- sv_ihmm_mcmc(1:6, n_burnin = 1, n_draws = 2, seed = 20)
stopifnot(identical(rng, .Random.seed))
fit2 <- sv_ihmm_mcmc(1:6, n_burnin = 1, n_draws = 2, seed = 20)
stopifnot(identical(fit1, fit2))
invisible(sv_ihmm_mcmc(1:6, n_burnin = 1, n_draws = 2, seed = NULL))
stopifnot(!identical(rng, .Random.seed))
p <- list(mu = 0, omega = .01, alpha = .1, beta = .8)
expect_error(rs_garch_2(10, 5, p, modifyList(p, list(beta = 1))), "alpha.*beta")
expect_error(rs_garch_3(10, 2.5, 5, p, p, p), "switch1")
# Local seeding also restores an absent RNG state and restores on errors.
saved <- .Random.seed
rm(list = ".Random.seed", envir = .GlobalEnv)
invisible(run_hmm_demo_2state_returns(n = 10, switch = 5, seed = 1))
stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
assign(".Random.seed", saved, envir = .GlobalEnv)
expect_error(run_hmm_demo_2state_returns(n = 2, switch = 1, seed = 1), "n must")
stopifnot(identical(.Random.seed, saved))

# Small-concentration Dirichlet sampling must remain finite and normalized.
p <- regimemix:::safe_dirichlet(rep(1e-10, 5))
stopifnot(all(is.finite(p)), all(p > 0), abs(sum(p) - 1) < 1e-12)
