# =========================================================
# hmm.r
# Gaussian HMM utilities + demo simulators + SV-IHMM sampler
#
# Contents
#   1) Two- and three-regime RS-GARCH simulators
#   2) Scaled forward-backward for Gaussian HMMs
#   3) Baum-Welch / EM for Gaussian HMMs
#   4) Convenience wrappers for 2-state returns and 3-state
#      volatility-proxy demos
#   5) Truncated SV-IHMM sampler with standard log-scale FFBS
# =========================================================

# 0. Small helpers
log_sum_exp <- function(x) {
  if (anyNA(x)) stop("Log weights contain missing values.", call. = FALSE)
  if (!length(x) || all(x == -Inf)) return(-Inf)
  if (any(x == Inf)) return(Inf)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

safe_dirichlet <- function(a) {
  if (any(!is.finite(a)) || any(a <= 0))
    stop("Dirichlet parameters must be finite and positive.", call. = FALSE)
  # Shape augmentation avoids all-zero gamma draws at small concentration.
  log_z <- log(rgamma(length(a), shape = a + 1)) + log(runif(length(a))) / a
  p <- pmax(normalize_log_probs(log_z), 1e-300)
  p / sum(p)
}

stationary_dist <- function(A) {
  K <- nrow(A)
  ev <- eigen(t(A))
  idx <- which.min(abs(ev$values - 1))
  v <- Re(ev$vectors[, idx])
  if (sum(v) < 0) v <- -v
  v <- pmax(v, 0)
  if (sum(v) <= 0) v <- rep(1, K)
  v / sum(v)
}

order_states_by_sigma <- function(mu, sigma, A, gamma = NULL, alpha = NULL) {
  ord <- order(sigma)
  list(
    mu = mu[ord],
    sigma = sigma[ord],
    A = A[ord, ord, drop = FALSE],
    gamma = if (!is.null(gamma)) gamma[, ord, drop = FALSE] else NULL,
    alpha = if (!is.null(alpha)) alpha[, ord, drop = FALSE] else NULL,
    order = ord
  )
}


# 1. RS-GARCH simulators
rs_garch_2 <- function(n, switch, params1, params2) {
  check_scalar(n, "n", 3, integer = TRUE)
  check_scalar(switch, "switch", 1, integer = TRUE)
  if (switch >= n) stop("switch must be less than n.", call. = FALSE)
  check_garch(params1, "params1")
  check_garch(params2, "params2")
  r <- numeric(n)
  sigma2 <- numeric(n)
  
  denom1 <- 1 - params1$alpha - params1$beta
  if (denom1 <= 0) stop("params1 must satisfy alpha + beta < 1.")
  sigma2[1] <- max(params1$omega / denom1, 1e-16)
  r[1] <- rnorm(1, params1$mu, sqrt(sigma2[1]))
  
  previous_mu <- params1$mu
  for (t in 2:n) {
    p <- if (t <= switch) params1 else params2
    sigma2[t] <- p$omega + p$alpha * (r[t - 1] - previous_mu)^2 + p$beta * sigma2[t - 1]
    sigma2[t] <- max(sigma2[t], 1e-16)
    r[t] <- rnorm(1, p$mu, sqrt(sigma2[t]))
    previous_mu <- p$mu
  }
  
  if (any(!is.finite(r)) || any(!is.finite(sigma2)))
    stop("Simulation exceeded numeric range; rescale parameters.", call. = FALSE)
  list(r = r, sigma = sqrt(sigma2), sigma2 = sigma2)
}

rs_garch_3 <- function(n, switch1, switch2, params1, params2, params3) {
  check_scalar(n, "n", 4, integer = TRUE)
  check_scalar(switch1, "switch1", 2, integer = TRUE)
  check_scalar(switch2, "switch2", 3, integer = TRUE)
  check_garch(params1, "params1")
  check_garch(params2, "params2")
  check_garch(params3, "params3")
  if (!(1 < switch1 && switch1 < switch2 && switch2 < n)) {
    stop("Need 1 < switch1 < switch2 < n.")
  }
  
  r <- numeric(n)
  sigma2 <- numeric(n)
  
  denom1 <- 1 - params1$alpha - params1$beta
  if (denom1 <= 0) stop("params1 must satisfy alpha + beta < 1.")
  sigma2[1] <- max(params1$omega / denom1, 1e-16)
  r[1] <- rnorm(1, params1$mu, sqrt(sigma2[1]))
  
  previous_mu <- params1$mu
  for (t in 2:n) {
    p <- if (t <= switch1) {
      params1
    } else if (t <= switch2) {
      params2
    } else {
      params3
    }
    sigma2[t] <- p$omega + p$alpha * (r[t - 1] - previous_mu)^2 + p$beta * sigma2[t - 1]
    sigma2[t] <- max(sigma2[t], 1e-16)
    r[t] <- rnorm(1, p$mu, sqrt(sigma2[t]))
    previous_mu <- p$mu
  }
  
  if (any(!is.finite(r)) || any(!is.finite(sigma2)))
    stop("Simulation exceeded numeric range; rescale parameters.", call. = FALSE)
  list(r = r, sigma = sqrt(sigma2), sigma2 = sigma2)
}

# 2. Gaussian HMM forward-backward
hmm_forward_backward <- function(y, A, mu, sigma, init_prob = NULL) {
  check_numeric(y, "y")
  check_numeric(mu, "mu")
  check_numeric(sigma, "sigma")
  K <- length(mu)
  T_len <- length(y)
  if (length(sigma) != K || any(sigma <= 0))
    stop("sigma must contain K positive standard deviations.", call. = FALSE)
  A <- normalize_transition(A, K)
  init_prob <- if (is.null(init_prob)) stationary_dist(A) else normalize_initial(init_prob, K)
  log_A <- log(A)
  log_B <- matrix(0, T_len, K)
  for (k in seq_len(K)) log_B[, k] <- dnorm(y, mu[k], sigma[k], log = TRUE)
  # Factor out the common emission scale before adding log prior odds.
  offsets <- apply(log_B, 1L, max)
  if (any(!is.finite(offsets))) stop("Observation likelihood exceeds numeric range; rescale y.", call. = FALSE)
  relative_B <- log_B - offsets
  log_alpha <- log_beta <- matrix(0, T_len, K)
  log_cscale <- numeric(T_len)
  lp <- log(init_prob) + relative_B[1, ]
  log_cscale[1] <- log_sum_exp(lp)
  if (!is.finite(log_cscale[1])) stop("Observation likelihood exceeds numeric range; rescale y.", call. = FALSE)
  log_alpha[1, ] <- lp - log_cscale[1]
  if (T_len > 1L) for (t in 2:T_len) {
    for (k in seq_len(K)) lp[k] <- log_sum_exp(log_alpha[t - 1L, ] + log_A[, k]) + relative_B[t, k]
    log_cscale[t] <- log_sum_exp(lp)
    if (!is.finite(log_cscale[t])) stop("Observation likelihood exceeds numeric range; rescale y.", call. = FALSE)
    log_alpha[t, ] <- lp - log_cscale[t]
  }
  if (T_len > 1L) for (t in seq.int(T_len - 1L, 1L)) {
    for (k in seq_len(K))
      log_beta[t, k] <- log_sum_exp(log_A[k, ] + relative_B[t + 1L, ] + log_beta[t + 1L, ]) - log_cscale[t + 1L]
  }
  gamma <- matrix(0, T_len, K)
  for (t in seq_len(T_len)) gamma[t, ] <- normalize_log_probs(log_alpha[t, ] + log_beta[t, ])
  xi <- array(0, c(max(T_len - 1L, 1L), K, K))
  if (T_len > 1L) for (t in seq_len(T_len - 1L)) {
    lp <- outer(log_alpha[t, ], relative_B[t + 1L, ] + log_beta[t + 1L, ], "+") + log_A
    xi[t, , ] <- matrix(normalize_log_probs(as.vector(lp)), K, K)
  }
  log_cscale <- log_cscale + offsets
  list(alpha = exp(log_alpha), beta = exp(log_beta), gamma = gamma,
       xi = xi, B = exp(log_B), cscale = exp(log_cscale),
       loglik = sum(log_cscale), init_prob = init_prob, A = A, mu = mu,
       sigma = sigma, log_alpha = log_alpha, log_beta = log_beta,
       log_B = log_B, log_cscale = log_cscale)
}

# 3. Gaussian HMM EM / Baum-Welch
fit_gaussian_hmm_em <- function(
    y, K = 2, n_iter = 200, tol = 1e-8, init_mu = NULL,
    init_sigma = NULL, init_A = NULL, init_prob = NULL,
    reorder_by_sigma = TRUE, verbose = FALSE
) {
  check_numeric(y, "y", 2)
  check_scalar(K, "K", 2, integer = TRUE)
  check_scalar(n_iter, "n_iter", 1, integer = TRUE)
  check_scalar(tol, "tol", 0)
  check_flag(reorder_by_sigma, "reorder_by_sigma")
  check_flag(verbose, "verbose")
  if (K > length(y)) stop("K must not exceed the number of observations.", call. = FALSE)
  if (is.null(init_mu)) init_mu <- as.numeric(stats::quantile(y, seq(.2, .8, length.out = K)))
  if (is.null(init_sigma)) init_sigma <- rep(max(stats::sd(y), 1e-4), K)
  if (is.null(init_A)) {
    init_A <- matrix(.05 / (K - 1), K, K)
    diag(init_A) <- .95
  }
  if (length(init_mu) != K || length(init_sigma) != K)
    stop("init_mu and init_sigma must have length K.", call. = FALSE)
  fb <- hmm_forward_backward(y, init_A, init_mu, init_sigma, init_prob)
  mu <- fb$mu; sigma <- fb$sigma; A <- fb$A; init_prob <- fb$init_prob
  trace <- numeric(n_iter + 1L)
  trace[1] <- fb$loglik
  converged <- FALSE
  for (iter in seq_len(n_iter)) {
    gamma <- fb$gamma
    Nk <- colSums(gamma)
    mu_new <- mu; sigma_new <- sigma; A_new <- A
    for (k in seq_len(K)) {
      if (Nk[k] > 1e-12) {
        w <- gamma[, k] / Nk[k]
        # Center weighted moments to avoid cancellation for offset data.
        center <- y[which.max(w)]
        mu_new[k] <- center + sum(w * (y - center))
        variance <- sum(w * (y - mu_new[k])^2)
        if (!is.finite(variance)) stop("Variance exceeds numeric range; rescale y.", call. = FALSE)
        sigma_new[k] <- sqrt(max(variance, 1e-8))
      }
      counts <- vapply(seq_len(K), function(j) sum(fb$xi[, k, j]), numeric(1))
      if (sum(counts) > 1e-12) A_new[k, ] <- counts / sum(counts)
    }
    next_fb <- hmm_forward_backward(y, A_new, mu_new, sigma_new, gamma[1, ])
    delta <- next_fb$loglik - fb$loglik
    if (delta < -1e-7 * (1 + abs(fb$loglik))) {
      warning("EM likelihood decreased; returning the last accepted fit.", call. = FALSE)
      iter <- iter - 1L
      break
    }
    fb <- next_fb
    mu <- fb$mu; sigma <- fb$sigma; A <- fb$A; init_prob <- fb$init_prob
    trace[iter + 1L] <- fb$loglik
    if (verbose) message(sprintf("Iteration %d: log likelihood %.8g", iter, fb$loglik))
    if (abs(delta) <= tol * (1 + abs(trace[iter]))) {
      converged <- TRUE
      break
    }
  }
  if (reorder_by_sigma) {
    ord <- order_states_by_sigma(mu, sigma, A, fb$gamma, fb$alpha)
    mu <- ord$mu; sigma <- ord$sigma; A <- ord$A
    init_prob <- init_prob[ord$order]
    fb$gamma <- ord$gamma; fb$alpha <- ord$alpha
  }
  high <- which.max(sigma)
  list(mu = mu, sigma = sigma, A = A, init_prob = init_prob,
       filtered_prob = fb$alpha[, high], smoothed_prob = fb$gamma[, high],
       alpha = fb$alpha, gamma = fb$gamma,
       state = max.col(fb$gamma, ties.method = "first"), high_vol_state = high,
       loglik = fb$loglik, loglik_trace = trace[seq_len(iter + 1L)],
       y = y, K = K, converged = converged, iterations = iter)
}

# 4. Demo wrappers
run_hmm_demo_2state_returns <- function(seed = 123, n = 200, switch = 100) {
  restore_rng <- local_seed(seed)
  on.exit(restore_rng(), add = TRUE)
  sim <- rs_garch_2(
    n = n,
    switch = switch,
    params1 = list(mu = 0, omega = 1e-6, alpha = 0.05, beta = 0.90),
    params2 = list(mu = 0, omega = 8e-6, alpha = 0.12, beta = 0.85)
  )
  fit <- fit_gaussian_hmm_em(sim$r, K = 2, n_iter = 200, tol = 1e-8, verbose = FALSE)
  list(sim = sim, fit = fit, switch = switch)
}

run_hmm_demo_3state_proxy <- function(seed = 123, n = 300, switch1 = 100, switch2 = 200, eps = 1e-10) {
  restore_rng <- local_seed(seed)
  on.exit(restore_rng(), add = TRUE)
  sim <- rs_garch_3(
    n = n,
    switch1 = switch1,
    switch2 = switch2,
    params1 = list(mu = 0, omega = 1e-6, alpha = 0.05, beta = 0.90),
    params2 = list(mu = 0, omega = 4e-6, alpha = 0.08, beta = 0.88),
    params3 = list(mu = 0, omega = 1.2e-5, alpha = 0.14, beta = 0.80)
  )
  check_scalar(eps, "eps", 0, strict = TRUE)
  x <- log(sim$r^2 + eps)
  fit <- fit_gaussian_hmm_em(x, K = 3, n_iter = 300, tol = 1e-8, verbose = FALSE)
  list(sim = sim, x = x, fit = fit, switch1 = switch1, switch2 = switch2, eps = eps)
}

# 5. Plot helpers for the demos
plot_hmm_demo_2state <- function(obj) {
  stopifnot(is.list(obj), !is.null(obj$sim), !is.null(obj$fit))
  r <- obj$sim$r
  fit <- obj$fit
  switch <- obj$switch
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  par(mfrow = c(3, 1), mar = c(3, 4, 2, 1))
  
  plot(r, type = "l", col = "darkgrey", main = "1. Observed Returns", ylab = "r_t")
  abline(v = switch, col = "black", lty = 2, lwd = 2)
  
  plot(fit$filtered_prob, type = "l", col = "blue", lwd = 1.5, ylim = c(0, 1),
       main = "2. Forward Filter: high-vol state probability", ylab = "Probability")
  abline(v = switch, col = "black", lty = 2, lwd = 2)
  abline(h = 0.5, col = "gray", lty = 3)
  
  plot(fit$smoothed_prob, type = "l", col = "red", lwd = 2, ylim = c(0, 1),
       main = "3. Smoother: high-vol state probability", ylab = "Probability")
  abline(v = switch, col = "black", lty = 2, lwd = 2)
  abline(h = 0.5, col = "gray", lty = 3)
}

plot_hmm_demo_3state <- function(obj) {
  stopifnot(is.list(obj), !is.null(obj$sim), !is.null(obj$fit), !is.null(obj$x))
  r <- obj$sim$r
  x <- obj$x
  fit <- obj$fit
  switch1 <- obj$switch1
  switch2 <- obj$switch2
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  par(mfrow = c(3, 1), mar = c(3, 4, 2, 1))
  
  plot(r, type = "l", col = "darkgrey", main = "1. Simulated Returns", ylab = "r_t")
  abline(v = c(switch1, switch2), col = "black", lty = 2, lwd = 2)
  
  plot(x, type = "l", col = "purple", main = "2. Volatility Proxy x_t = log(r_t^2 + eps)", ylab = "x_t")
  abline(v = c(switch1, switch2), col = "black", lty = 2, lwd = 2)
  
  plot(fit$gamma[, which.max(fit$mu)], type = "l", col = "red", lwd = 2, ylim = c(0, 1),
       main = "3. Probability of the highest mean log-volatility proxy state", ylab = "Probability")
  abline(v = c(switch1, switch2), col = "black", lty = 2, lwd = 2)
  abline(h = 0.5, col = "gray", lty = 3)
}

# 6. SV-IHMM components
sv_forward_filter <- function(r, mu_k, omega2_k, h, Pi, Gamma, K) {
  T_len <- length(r)
  log_Pi <- log(Pi + 1e-300)
  
  log_lk <- matrix(0, nrow = T_len, ncol = K)
  for (k in seq_len(K)) {
    sd_k <- sqrt(omega2_k[k]) * exp(h / 2)
    log_lk[, k] <- dnorm(r, mean = mu_k[k], sd = sd_k, log = TRUE)
  }
  
  log_a <- matrix(-Inf, nrow = T_len, ncol = K)
  log_a[1, ] <- log(Gamma + 1e-300) + log_lk[1, ]
  log_a[1, ] <- log_a[1, ] - log_sum_exp(log_a[1, ])
  
  if (T_len >= 2) {
    for (t in 2:T_len) {
      log_trans <- apply(log_Pi + log_a[t - 1, ], 2, log_sum_exp)
      log_a[t, ] <- log_trans + log_lk[t, ]
      log_a[t, ] <- log_a[t, ] - log_sum_exp(log_a[t, ])
    }
  }
  
  log_a
}

sv_backward_sample <- function(log_a, log_Pi, K) {
  T_len <- nrow(log_a)
  s <- integer(T_len)
  
  draw_softmax <- function(lp) {
    lp <- lp - log_sum_exp(lp)
    p <- normalize_log_probs(lp)
    sample.int(K, size = 1, prob = p)
  }
  
  s[T_len] <- draw_softmax(log_a[T_len, ])
  if (T_len >= 2) {
    for (t in (T_len - 1):1) {
      s[t] <- draw_softmax(log_a[t, ] + log_Pi[, s[t + 1]])
    }
  }
  s
}

sample_h <- function(r, s, mu_k, omega2_k, h, phi, sigma2_v, lambda_h = 5) {
  T_len <- length(r)
  t_cur <- 1L
  
  while (t_cur <= T_len) {
    blk <- rpois(1, lambda_h) + 1L
    t_end <- min(t_cur + blk - 1L, T_len)
    blk <- t_end - t_cur + 1L
    idx <- t_cur:t_end
    
    h_prev <- if (t_cur == 1L) 0 else h[t_cur - 1L]
    h_next <- if (t_end == T_len) NA_real_ else h[t_end + 1L]
    h_tau1 <- if (is.na(h_next)) h_prev else h_next
    
    iv <- seq_len(blk)
    M_h <- ((blk + 1 - iv) * h_prev + iv * h_tau1) / (blk + 1)
    
    V_h <- bridge_covariance(blk, sigma2_v)
    diag(V_h) <- diag(V_h) + 1e-8
    
    y_t <- (r[idx] - mu_k[s[idx]])^2 / (omega2_k[s[idx]] * exp(M_h))
    prop_mean <- M_h + 0.5 * as.numeric(V_h %*% (y_t - 1))
    
    Ch <- tryCatch(chol(V_h), error = function(e) NULL)
    h_prop <- if (!is.null(Ch)) {
      as.numeric(prop_mean + t(Ch) %*% rnorm(blk))
    } else {
      rnorm(blk, mean = prop_mean, sd = sqrt(pmax(diag(V_h), 1e-16)))
    }
    h_cur <- h[idx]
    
    ll <- function(hv) {
      sum(dnorm(r[idx], mean = mu_k[s[idx]], sd = sqrt(omega2_k[s[idx]]) * exp(hv / 2), log = TRUE))
    }
    
    lp <- function(hv) {
      hp <- h_prev
      out <- 0
      for (i in seq_len(blk)) {
        out <- out + dnorm(hv[i], mean = phi * hp, sd = sqrt(sigma2_v), log = TRUE)
        hp <- hv[i]
      }
      if (!is.na(h_next)) {
        out <- out + dnorm(h_next, mean = phi * hv[blk], sd = sqrt(sigma2_v), log = TRUE)
      }
      out
    }
    
    lq <- function(hv) {
      d <- hv - prop_mean
      if (!is.null(Ch)) {
        -0.5 * sum(backsolve(Ch, d, transpose = TRUE)^2) - sum(log(diag(Ch))) - blk / 2 * log(2 * pi)
      } else {
        sum(dnorm(hv, mean = prop_mean, sd = sqrt(pmax(diag(V_h), 1e-16)), log = TRUE))
      }
    }
    
    log_acc <- (ll(h_prop) + lp(h_prop) - lq(h_prop)) - (ll(h_cur) + lp(h_cur) - lq(h_cur))
    if (is.finite(log_acc) && log(runif(1)) < log_acc) {
      h[idx] <- h_prop
    }
    t_cur <- t_end + 1L
  }
  
  h
}

# Li et al. default is IG(11, 0.01); softened default here is IG(5, 0.25), change as needed
# Auxiliary table counts for finite Dirichlet-multinomial updates.
table_count <- function(n, mass) {
  if (n == 0L) return(0L)
  1L + sum(runif(n - 1L) < mass / (seq_len(n - 1L) + mass))
}

sample_concentration <- function(current, totals, tables, shape, rate) {
  totals <- totals[totals > 0]
  groups <- length(totals)
  indicators <- rbinom(groups, 1, totals / (totals + current))
  weights <- rbeta(groups, current + 1, totals)
  rgamma(1, shape + tables - sum(indicators), rate = rate - sum(log(weights)))
}

sv_ihmm_mcmc <- function(
    r,
    K_trunc    = 20,
    n_burnin   = 2000,
    n_draws    = 2000,
    lambda_h   = 5,
    a_eta      = 2,  b_eta  = 8,   
    a_alp      = 2,  b_alp  = 8,   
    sv_a       = 5,                 
    sv_b       = 0.25,              
    seed       = 123,
    verbose_every = 0
) {
  check_numeric(r, "r", 5)
  check_scalar(K_trunc, "K_trunc", 2, integer = TRUE)
  check_scalar(n_burnin, "n_burnin", 0, integer = TRUE)
  check_scalar(n_draws, "n_draws", 1, integer = TRUE)
  check_scalar(n_burnin + n_draws, "total iterations", 1, integer = TRUE)
  check_scalar(lambda_h, "lambda_h", 0)
  for (nm in c("a_eta", "b_eta", "a_alp", "b_alp", "sv_a", "sv_b"))
    check_scalar(get(nm), nm, 0, strict = TRUE)
  if (!is.null(verbose_every)) check_scalar(verbose_every, "verbose_every", 0, integer = TRUE)
  if (!is.finite(stats::var(r))) stop("Return variance exceeds numeric range; rescale r.", call. = FALSE)
  restore_rng <- local_seed(seed)
  on.exit(restore_rng(), add = TRUE)
  r <- as.numeric(r)
  T_len <- length(r)
  if (T_len < 5) stop("Need at least 5 observations.")
  K <- as.integer(K_trunc)
  n_iter <- n_burnin + n_draws
  
  K_init <- min(K, 5L, length(unique(r)), length(r) - 1L)
  if (K_init == 1L) {
    s <- rep(1L, T_len)
  } else {
    km <- kmeans(r, centers = K_init, nstart = 20, iter.max = 100)
    if (!is.null(km$ifault) && km$ifault != 0L)
      stop("k-means initialization failed; rescale returns or change the seed.", call. = FALSE)
    s <- km$cluster
  }
  
  mu_k <- numeric(K)
  omega2_k <- numeric(K)
  for (k in seq_len(K_init)) {
    obs_k <- r[s == k]
    mu_k[k] <- mean(obs_k)
    omega2_k[k] <- if (length(obs_k) > 1L) max(stats::var(obs_k), 0.01) else 0.01
  }
  r_sd <- stats::sd(r)
  r_mn <- mean(r)
  for (k in if (K_init < K) seq.int(K_init + 1L, K) else integer(0)) {
    mu_k[k] <- rnorm(1, r_mn, r_sd)
    omega2_k[k] <- max(stats::var(r) * runif(1, 0.5, 2), 1e-6)
  }
  
  phi <- 0.95
  sigma2_v <- 0.01
  h <- rep(0, T_len)
  
  eta <- 1.0
  alp <- 1.0
  
  freq <- pmax(tabulate(s, nbins = K) / T_len, 1 / K^2)
  Gamma <- freq / sum(freq)
  
  n0 <- matrix(0L, K, K)
  for (t in 2:T_len) n0[s[t - 1], s[t]] <- n0[s[t - 1], s[t]] + 1L
  Pi <- t(vapply(seq_len(K), function(j) safe_dirichlet(alp * Gamma + n0[j, ]), numeric(K)))
  
  b0 <- mean(mu_k[seq_len(K_init)])
  B0 <- if (K_init > 1L) max(stats::var(mu_k[seq_len(K_init)]), 0.1) else 0.1
  v0 <- 3.0
  s0 <- stats::median(omega2_k[seq_len(K_init)])
  
  st_phi   <- numeric(n_draws)
  st_sv    <- numeric(n_draws)
  st_K     <- integer(n_draws)
  st_alp   <- numeric(n_draws)
  st_eta   <- numeric(n_draws)
  st_h     <- matrix(0, n_draws, T_len)
  st_mu    <- matrix(0, n_draws, T_len)
  st_om2   <- matrix(0, n_draws, T_len)
  st_state <- matrix(0L, n_draws, T_len)
  
  log_Pi <- log(Pi + 1e-300)
  
  for (iter in seq_len(n_iter)) {
    log_a <- sv_forward_filter(r, mu_k, omega2_k, h, Pi, Gamma, K)
    s <- sv_backward_sample(log_a, log_Pi, K)
    
    n_jk <- matrix(0L, K, K)
    for (t in 2:T_len) n_jk[s[t - 1], s[t]] <- n_jk[s[t - 1], s[t]] + 1L
    
    c_k <- integer(K)
    for (j in seq_len(K)) {
      for (k in seq_len(K)) {
        njk <- n_jk[j, k]
        c_k[k] <- c_k[k] + table_count(njk, alp * Gamma[k])
      }
    }
    # Integrate transition rows while updating their concentration and base.
    alp <- sample_concentration(alp, rowSums(n_jk), sum(c_k), a_alp, b_alp)
    # The initial state is drawn directly from Gamma.
    c_k[s[1]] <- c_k[s[1]] + 1L
    # Gamma ~ Dirichlet(eta/K, ..., eta/K). Augment its counts with tables
    # at the global level before drawing eta and then Gamma conditional on eta.
    global_tables <- vapply(c_k, table_count, integer(1), mass = eta / K)
    eta <- sample_concentration(eta, sum(c_k), sum(global_tables), a_eta, b_eta)
    Gamma <- safe_dirichlet(c_k + eta / K)
    for (j in seq_len(K)) Pi[j, ] <- safe_dirichlet(alp * Gamma + n_jk[j, ])
    log_Pi <- log(Pi + 1e-300)
    
    for (k in seq_len(K)) {
      idx_k <- which(s == k)
      Tk <- length(idx_k)
      if (Tk == 0L) next
      eh <- exp(h[idx_k])
      prec_k <- sum(1 / (omega2_k[k] * eh))
      Vmu_inv <- prec_k + 1 / B0
      Mmu <- (sum(r[idx_k] / (omega2_k[k] * eh)) + b0 / B0) / Vmu_inv
      mu_k[k] <- rnorm(1, mean = Mmu, sd = sqrt(1 / Vmu_inv))
      
      v_bar <- Tk / 2 + v0
      s_bar <- 0.5 * sum((r[idx_k] - mu_k[k])^2 / eh) + s0
      omega2_k[k] <- 1 / rgamma(1, shape = v_bar, rate = s_bar)
    }
    
    K_act <- length(unique(s))
    act <- unique(s)
    n_act <- length(act)
    Vb_inv <- n_act / B0 + 1
    Mb <- sum(mu_k[act]) / (B0 * Vb_inv)
    b0 <- rnorm(1, mean = Mb, sd = sqrt(1 / Vb_inv))
    B0 <- 1 / rgamma(1, shape = (n_act + 3) / 2, rate = (sum((mu_k[act] - b0)^2) + 1) / 2)
    
    c_s <- n_act * v0 + 5
    d_s <- sum(1 / omega2_k[act]) + 1
    s0 <- rgamma(1, shape = c_s, rate = d_s)
    
    tau <- 5
    v0p <- rgamma(1, shape = tau, rate = tau / v0)
    log_av0 <- sum(dgamma(1 / omega2_k[act], shape = v0p, rate = s0, log = TRUE)) -
      sum(dgamma(1 / omega2_k[act], shape = v0, rate = s0, log = TRUE)) +
      dexp(v0p, rate = 1, log = TRUE) - dexp(v0, rate = 1, log = TRUE) +
      dgamma(v0, shape = tau, rate = tau / v0p, log = TRUE) -
      dgamma(v0p, shape = tau, rate = tau / v0, log = TRUE)
    if (is.finite(log_av0) && log(runif(1)) < log_av0) v0 <- v0p
    # Empty components were integrated out of the hyperparameter updates.
    for (k in setdiff(seq_len(K), act)) {
      mu_k[k] <- rnorm(1, b0, sqrt(B0))
      omega2_k[k] <- 1 / rgamma(1, shape = v0, rate = s0)
    }
    
    h <- sample_h(r, s, mu_k, omega2_k, h, phi, sigma2_v, lambda_h)
    
    V_phi <- 1 / (sum(h[1:(T_len - 1)]^2) / sigma2_v + 1)
    M_phi <- V_phi * sum(h[1:(T_len - 1)] * h[2:T_len]) / sigma2_v
    phi_c <- rnorm(1, mean = M_phi, sd = sqrt(V_phi))
    if (abs(phi_c) < 0.9999) phi <- phi_c
    
    resid <- h - phi * c(0, h[-T_len])
    sigma2_v <- 1 / rgamma(1, shape = T_len / 2 + sv_a, rate = sum(resid^2) / 2 + sv_b)
    
    if (any(!is.finite(c(mu_k, omega2_k, h, phi, sigma2_v, eta, alp))))
      stop("Non-finite SV state at iteration ", iter, "; rescale returns or revise priors.", call. = FALSE)
    if (iter > n_burnin) {
      i <- iter - n_burnin
      st_phi[i]      <- phi
      st_sv[i]       <- sigma2_v
      st_K[i]        <- K_act
      st_alp[i]      <- alp
      st_eta[i]      <- eta
      st_h[i, ]      <- h
      st_mu[i, ]     <- mu_k[s]
      st_om2[i, ]    <- omega2_k[s]
      st_state[i, ]  <- s
    }
    
    if (!is.null(verbose_every) && verbose_every > 0 && iter %% verbose_every == 0) {
      cat(sprintf("iter %4d/%d | K=%2d | phi=%6.4f | sv=%.5f | eta=%5.3f | alpha=%5.3f\n",
                  iter, n_iter, K_act, phi, sigma2_v, eta, alp))
    }
  }
  
  list(
    phi      = st_phi,
    sigma2_v = st_sv,
    K_active = st_K,
    h        = st_h,
    mu_st    = st_mu,
    omega2_st = st_om2,
    alpha    = st_alp,
    eta      = st_eta,
    state    = st_state,
    K_trunc  = K
  )
}

predictive_lpl <- function(r, fit, t0) {
  check_numeric(r, "r", 2)
  check_scalar(t0, "t0", 1, integer = TRUE)
  if (!is.list(fit) || !is.matrix(fit$h) || !is.numeric(fit$h) ||
      nrow(fit$h) < 1L || ncol(fit$h) != length(r) || any(!is.finite(fit$h)))
    stop("fit must contain a finite nonempty h matrix matching r.", call. = FALSE)
  for (nm in c("mu_st", "omega2_st")) {
    x <- fit[[nm]]
    if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), dim(fit$h)) || any(!is.finite(x)))
      stop("fit$", nm, " must be a finite matrix matching h.", call. = FALSE)
  }
  for (nm in c("phi", "sigma2_v")) {
    check_numeric(fit[[nm]], paste0("fit$", nm))
    if (length(fit[[nm]]) != nrow(fit$h)) stop("Fit draw dimensions do not match.", call. = FALSE)
  }
  if (any(fit$omega2_st <= 0) || any(fit$sigma2_v <= 0) || any(abs(fit$phi) >= 1))
    stop("Fit variances must be positive and abs(phi) less than one.", call. = FALSE)
  if (t0 >= ncol(fit$h)) stop("t0 must be less than the sample length.")
  N <- nrow(fit$h)
  lp <- vapply(seq_len(N), function(i) {
    h_next <- rnorm(1, mean = fit$phi[i] * fit$h[i, t0], sd = sqrt(fit$sigma2_v[i]))
    dnorm(r[t0 + 1], mean = fit$mu_st[i, t0],
          sd = sqrt(fit$omega2_st[i, t0]) * exp(h_next / 2), log = TRUE)
  }, numeric(1))
  log_sum_exp(lp) - log(N)
}
# Covariance of an equally spaced Brownian bridge proposal.
bridge_covariance <- function(n, variance) {
  i <- seq_len(n)
  variance * (outer(i, i, pmin) - outer(i, i) / (n + 1))
}
