library(regimemix)

# Compare each actual draw distribution with direct recalculation from the
# partition with observation i removed. Only sample.int is intercepted.
check_future <- tdpm_gibbs_future
test_env <- new.env(parent = environment(check_future))
environment(check_future) <- test_env
test_env$sample.int <- function(n, size, prob) {
  f <- parent.frame()
  with(f, {
    support <- function(j, label) sum(U[j, z == label])
    future_term <- function(w) if (w < 1e-12) log(alpha) else log(w)
    candidate <- function(label) {
      members <- which(z == label)
      count <- length(members)
      lambda <- lambda0 + count
      location <- (lambda0 * mu0 + sum(y[members])) / lambda
      shape <- alpha0 + count / 2
      scale <- beta0 + (sum((y[members] - location)^2) + lambda0 * (location - mu0)^2) / 2
      sd_t <- sqrt(scale * (1 + 1 / lambda) / shape)
      pred <- dt((y[i] - location) / sd_t, df = 2 * shape, log = TRUE) - log(sd_t)
      mass <- support(i, label)
      later <- members[members > i]
      delta <- sum(vapply(later, function(j) {
        base <- support(j, label)
        future_term(base + U[j, i]) - future_term(base)
      }, numeric(1)))
      log(if (mass > 0) mass else alpha) + pred + max(-future_cap, min(delta, future_cap))
    }
    lp <- vapply(seq_len(K + 1L), candidate, numeric(1))
    expected <- exp(lp - max(lp))
    stopifnot(max(abs(expected / sum(expected) - p)) < 1e-10)
  })
  base::sample.int(n, size, prob = prob)
}
for (seed in 1:3) {
  set.seed(seed)
  invisible(check_future(1:6, its = 30, burn_in = 0, thin = 1))
}

# Rows without outgoing transitions contribute no auxiliary variables.
set.seed(42)
a <- regimemix:::sample_concentration(.4, c(5, 0, 7, 0), 4, 2, 8)
set.seed(42)
b <- regimemix:::sample_concentration(.4, c(5, 7), 4, 2, 8)
stopifnot(identical(a, b))

fb <- hmm_forward_backward(rep(1e10, 3), diag(2), c(0, 0), c(1, 1), c(.9, .1))
stopifnot(max(abs(fb$alpha[, 1] - .9)) < 1e-12, max(abs(fb$gamma[, 1] - .9)) < 1e-12)

# Inspect the final plotted series without depending on the graphics device.
plot_demo <- plot_hmm_demo_3state
plot_env <- new.env(parent = environment(plot_demo))
environment(plot_demo) <- plot_env
plot_env$plot <- function(x, ...) plot_env$last <- x
plot_env$abline <- function(...) NULL
plot_env$par <- function(...) list()
obj <- list(sim = list(r = 1:3), x = 1:3, switch1 = 1, switch2 = 2,
            fit = list(mu = c(3, 1), gamma = cbind(c(.8,.9,.7), c(.2,.1,.3)),
                       smoothed_prob = c(.2,.1,.3)))
plot_demo(obj)
stopifnot(identical(plot_env$last, obj$fit$gamma[, 1]))

# With all customers assigned to one category, compare the finite symmetric
# Dirichlet concentration update to its analytic conditional density.
counts <- c(6L, 0L, 0L)
density <- function(eta) {
  exp(dgamma(eta, 2, rate = 8, log = TRUE) +
        lbeta(eta, 6) - lbeta(eta / 3, 6))
}
mass <- integrate(density, 0, Inf)$value
target <- integrate(function(x) x * density(x), 0, Inf)$value / mass
set.seed(52)
eta <- .25
samples <- numeric(8000)
for (i in seq_along(samples)) {
  tables <- vapply(counts, regimemix:::table_count, integer(1), mass = eta / 3)
  eta <- regimemix:::sample_concentration(eta, sum(counts), sum(tables), 2, 8)
  samples[i] <- eta
}
stopifnot(abs(mean(samples[-(1:500)]) - target) < .012)

# Conditional on h0 = 0, h1 contributes one innovation to both IG parameters.
sv_step <- sv_ihmm_mcmc
sv_env <- new.env(parent = environment(sv_step))
environment(sv_step) <- sv_env
sv_env$rgamma <- function(n, shape, rate = 1) {
  f <- parent.frame()
  if (exists("resid", f, inherits = FALSE) &&
      identical(substitute(shape), quote(T_len / 2 + sv_a))) {
    innovations <- f$h - f$phi * c(0, head(f$h, -1))
    stopifnot(shape == f$sv_a + length(innovations) / 2,
              abs(rate - f$sv_b - sum(innovations^2) / 2) < 1e-12)
    sv_env$checked_variance <- TRUE
  }
  stats::rgamma(n, shape, rate = rate)
}
sv_env$safe_dirichlet <- function(a) {
  f <- parent.frame()
  if (identical(substitute(a), quote(c_k + eta/K))) {
    # Each occupied transition cell contributes at least one table.
    # For a length-five path with four distinct edges each contributes one.
    stopifnot(sum(f$c_k) >= sum(f$n_jk > 0) + 1,
              f$c_k[f$s[1]] >= sum(f$n_jk[, f$s[1]] > 0) + 1)
    sv_env$checked_initial <- TRUE
  }
  regimemix:::safe_dirichlet(a)
}
invisible(sv_step(1:5, n_burnin = 0, n_draws = 3, K_trunc = 3))
stopifnot(isTRUE(sv_env$checked_variance), isTRUE(sv_env$checked_initial))
