# ============================================================
# tdpm.R
# Helper functions and DPM / tDPM samplers
# ============================================================

# Predictive density helper
student_t_logpdf <- function(x, mu, lambda, alpha, beta) {
  log_scale <- 0.5 * (log(beta) + log1p(1 / lambda) - log(alpha))
  dt((x - mu) * exp(-log_scale), df = 2 * alpha, log = TRUE) - log_scale
}

# Stable log-weight helper
safe_log_weight <- function(x, log_alpha, eps = 1e-12) {
  x_clean <- x
  x_clean[!is.finite(x_clean)] <- NA_real_
  x_clean[x_clean < eps]       <- NA_real_
  out  <- rep(log_alpha, length(x_clean))
  good <- !is.na(x_clean)
  out[good] <- log(x_clean[good])
  out
}

# run-of-the-mill normalizer
normalize_log_probs <- function(logp) {
  if (!length(logp) || anyNA(logp)) stop("Invalid log-probabilities.", call. = FALSE)
  if (any(logp == Inf)) return(as.numeric(logp == Inf) / sum(logp == Inf))
  m <- max(logp)
  if (!is.finite(m)) stop("All log-probabilities are non-finite.", call. = FALSE)
  p <- exp(logp - m)
  p / sum(p)
}

# Posterior hyperparameters
# from sufficient statistics
post_hypers_stats <- function(nk, sy, sy2, mu0, lambda0, alpha0, beta0) {
  if (nk == 0L) {
    return(list(mu = mu0, lambda = lambda0, alpha = alpha0, beta = beta0))
  }
  
  ybar <- sy / nk
  ss   <- sy2 - nk * ybar^2
  tolerance <- 100 * .Machine$double.eps * max(1, abs(sy2), abs(nk * ybar^2))
  if (!is.finite(ss) || ss < -tolerance)
    stop("Unstable cluster variance; rescale observations.", call. = FALSE)
  ss <- max(ss, 0)
  
  lambda_n <- lambda0 + nk
  mu_n     <- (lambda0 * mu0 + sy) / lambda_n
  alpha_n  <- alpha0 + nk / 2
  beta_n   <- beta0 + 0.5 * ss +
    (lambda0 * nk * (ybar - mu0)^2) / (2 * lambda_n)
  
  list(mu = mu_n, lambda = lambda_n, alpha = alpha_n, beta = beta_n)
}

# Backward-compatible helper
post_hypers <- function(y, idx, mu0, lambda0, alpha0, beta0) {
  nk <- length(idx)
  if (nk == 0L) {
    return(list(mu = mu0, lambda = lambda0, alpha = alpha0, beta = beta0))
  }
  sy  <- sum(y[idx])
  sy2 <- sum(y[idx]^2)
  post_hypers_stats(nk, sy, sy2, mu0, lambda0, alpha0, beta0)
}

# Remove one member from a cluster vector
remove_member <- function(vec, value) {
  pos <- match(value, vec)
  if (is.na(pos)) return(vec)
  if (length(vec) == 1L) return(integer(0))
  vec[-pos]
}

# Time kernel — ROW-NORMALIZED
make_time_kernel <- function(t_idx, tau = 10, sticky = 0) {
  check_numeric(t_idx, "t_idx")
  check_scalar(tau, "tau", 0, strict = TRUE)
  check_scalar(sticky, "sticky")
  if (any(diff(t_idx) <= 0) || any(!is.finite(diff(t_idx))))
    stop("t_idx must be strictly increasing with finite gaps.", call. = FALSE)
  n <- length(t_idx)
  U <- matrix(0, n, n)
  if (n < 2L) return(U)
  for (i in 2:n) {
    logw <- (t_idx[seq_len(i - 1L)] - t_idx[i - 1L]) / tau
    logw[i - 1L] <- logw[i - 1L] + sticky
    U[i, seq_len(i - 1L)] <- normalize_log_probs(logw)
  }

  U
}

# 1) DPM Gibbs sampler
dpm_gibbs <- function(y, alpha = 1, its = 1000,
                      mu0 = 0, lambda0 = 1, alpha0 = 1, beta0 = 1) {
  check_mixture(y, alpha, its, mu0, lambda0, alpha0, beta0)
  center <- mean(y)
  y <- y - center
  mu0 <- mu0 - center
  n <- length(y)
  
  z <- rep(1L, n)
  K <- 1L
  clusters <- list(seq_len(n))
  
  nk  <- n
  sy  <- sum(y)
  sy2 <- sum(y^2)
  
  Z_store   <- matrix(NA_integer_, nrow = its, ncol = n)
  log_alpha <- log(alpha)
  
  for (iter in seq_len(its)) {
    for (i in seq_len(n)) {
      z_old <- z[i]
      
      clusters[[z_old]] <- remove_member(clusters[[z_old]], i)
      nk[z_old]  <- nk[z_old]  - 1L
      sy[z_old]  <- sy[z_old]  - y[i]
      sy2[z_old] <- sy2[z_old] - y[i]^2
      
      if (nk[z_old] == 0L) {
        clusters[[z_old]] <- NULL
        nk  <- nk[-z_old]
        sy  <- sy[-z_old]
        sy2 <- sy2[-z_old]
        
        relabel <- z > z_old
        z[relabel] <- z[relabel] - 1L
        K <- K - 1L
      }
      
      z[i] <- 0L
      logp <- rep(-Inf, K + 1L)
      
      if (K > 0L) {
        for (k in seq_len(K)) {
          ph <- post_hypers_stats(nk[k], sy[k], sy2[k], mu0, lambda0, alpha0, beta0)
          log_dens <- student_t_logpdf(y[i], ph$mu, ph$lambda, ph$alpha, ph$beta)
          logp[k] <- log(nk[k]) + log_dens
        }
      }
      
      logp[K + 1L] <- log_alpha + student_t_logpdf(y[i], mu0, lambda0, alpha0, beta0)
      
      p <- normalize_log_probs(logp)
      k_new <- sample.int(K + 1L, size = 1L, prob = p)
      
      if (k_new == K + 1L) {
        clusters[[K + 1L]] <- i
        nk  <- c(nk, 1L)
        sy  <- c(sy, y[i])
        sy2 <- c(sy2, y[i]^2)
        z[i] <- K + 1L
        K <- K + 1L
      } else {
        clusters[[k_new]] <- c(clusters[[k_new]], i)
        nk[k_new]  <- nk[k_new]  + 1L
        sy[k_new]  <- sy[k_new]  + y[i]
        sy2[k_new] <- sy2[k_new] + y[i]^2
        z[i] <- k_new
      }
    }
    
    Z_store[iter, ] <- z
  }
  
  list(
    Z_samples = Z_store,
    final_assignments = z,
    clusters = clusters,
    K = K
  )
}

# 2) History-only tDPM Gibbs sampler
tdpm_gibbs <- function(y, t_idx = seq_along(y),
                       alpha = 0.1, its = 3000, burn_in = 1000, thin = 5,
                       mu0 = 0, lambda0 = 1, alpha0 = 1, beta0 = 1,
                       tau = 10, sticky = 0) {
  check_mixture(y, alpha, its, mu0, lambda0, alpha0, beta0)
  check_retention(its, burn_in, thin)
  center <- mean(y)
  y <- y - center
  mu0 <- mu0 - center
  n <- length(y)
  if (length(t_idx) != n) stop("t_idx must have the same length as y.", call. = FALSE)
  
  U <- make_time_kernel(t_idx, tau = tau, sticky = sticky)
  log_alpha <- log(alpha)
  
  z <- rep(1L, n)
  K <- 1L
  clusters <- list(seq_len(n))
  
  nk  <- n
  sy  <- sum(y)
  sy2 <- sum(y^2)
  
  kept    <- max(0L, floor((its - burn_in) / thin))
  Z_store <- if (kept > 0L) matrix(NA_integer_, nrow = kept, ncol = n) else NULL
  keep_i  <- 0L
  
  for (iter in seq_len(its)) {
    for (i in seq_len(n)) {
      z_old <- z[i]
      
      clusters[[z_old]] <- remove_member(clusters[[z_old]], i)
      nk[z_old]  <- nk[z_old]  - 1L
      sy[z_old]  <- sy[z_old]  - y[i]
      sy2[z_old] <- sy2[z_old] - y[i]^2
      
      if (nk[z_old] == 0L) {
        clusters[[z_old]] <- NULL
        nk  <- nk[-z_old]
        sy  <- sy[-z_old]
        sy2 <- sy2[-z_old]
        
        relabel <- z > z_old
        z[relabel] <- z[relabel] - 1L
        K <- K - 1L
      }
      
      z[i] <- 0L
      logp <- rep(-Inf, K + 1L)
      
      hist_w <- numeric(K)
      if (i > 1L && K > 0L) {
        for (l in seq_len(i - 1L)) {
          zl <- z[l]
          if (zl > 0L) hist_w[zl] <- hist_w[zl] + U[i, l]
        }
      }
      
      if (K > 0L) {
        for (k in seq_len(K)) {
          w_ik <- hist_w[k]
          if (w_ik <= 0) next
          
          ph <- post_hypers_stats(nk[k], sy[k], sy2[k], mu0, lambda0, alpha0, beta0)
          log_dens <- student_t_logpdf(y[i], ph$mu, ph$lambda, ph$alpha, ph$beta)
          logp[k] <- log(w_ik) + log_dens
        }
      }
      
      logp[K + 1L] <- log_alpha + student_t_logpdf(y[i], mu0, lambda0, alpha0, beta0)
      
      p <- normalize_log_probs(logp)
      k_new <- sample.int(K + 1L, size = 1L, prob = p)
      
      if (k_new == K + 1L) {
        clusters[[K + 1L]] <- i
        nk  <- c(nk, 1L)
        sy  <- c(sy, y[i])
        sy2 <- c(sy2, y[i]^2)
        z[i] <- K + 1L
        K <- K + 1L
      } else {
        clusters[[k_new]] <- c(clusters[[k_new]], i)
        nk[k_new]  <- nk[k_new]  + 1L
        sy[k_new]  <- sy[k_new]  + y[i]
        sy2[k_new] <- sy2[k_new] + y[i]^2
        z[i] <- k_new
      }
    }
    
    if (iter > burn_in && ((iter - burn_in) %% thin == 0L)) {
      keep_i <- keep_i + 1L
      Z_store[keep_i, ] <- z
    }
  }
  
  list(
    Z_samples = Z_store,
    final_assignments = z,
    clusters = clusters,
    K = K,
    tau = tau,
    sticky = sticky,
    alpha = alpha
  )
}

# 3) Full future-aware tDPM Gibbs sampler
tdpm_gibbs_future <- function(y, t_idx = seq_along(y),
                              alpha = 0.1, its = 3000, burn_in = 1000, thin = 5,
                              mu0 = 0, lambda0 = 1, alpha0 = 1, beta0 = 1,
                              tau = 10, sticky = 0,
                              verbose = FALSE, verbose_every = 200L,
                              future_cap = 3.0) {
  check_mixture(y, alpha, its, mu0, lambda0, alpha0, beta0)
  check_retention(its, burn_in, thin)
  check_flag(verbose, "verbose")
  check_scalar(verbose_every, "verbose_every", 1, integer = TRUE)
  check_scalar(future_cap, "future_cap", 0)
  center <- mean(y)
  y <- y - center
  mu0 <- mu0 - center
  n <- length(y)
  if (length(t_idx) != n) stop("t_idx must have the same length as y.", call. = FALSE)
  
  U <- make_time_kernel(t_idx, tau = tau, sticky = sticky)
  log_alpha <- log(alpha)
  
  z <- rep(1L, n)
  K <- 1L
  clusters <- list(seq_len(n))
  
  nk  <- n
  sy  <- sum(y)
  sy2 <- sum(y^2)
  
  kept    <- max(0L, floor((its - burn_in) / thin))
  Z_store <- if (kept > 0L) matrix(NA_integer_, nrow = kept, ncol = n) else NULL
  keep_i  <- 0L
  
  w_fwd <- numeric(n)
  if (n >= 2L) {
    for (j in 2:n) {
      w_fwd[j] <- sum(U[j, seq_len(j - 1L)])
    }
  }
  
  for (iter in seq_len(its)) {
    if (verbose && (iter %% verbose_every == 0L)) {
      cat(sprintf("  iter %d / %d   K = %d\n", iter, its, K))
    }
    
    for (i in seq_len(n)) {
      z_old <- z[i]
      
      clusters[[z_old]] <- remove_member(clusters[[z_old]], i)
      nk[z_old]  <- nk[z_old]  - 1L
      sy[z_old]  <- sy[z_old]  - y[i]
      sy2[z_old] <- sy2[z_old] - y[i]^2
      
      if (i < n) {
        fi <- seq.int(i + 1L, n)
        fut_old <- fi[z[fi] == z_old]
        if (length(fut_old) > 0L) {
          w_fwd[fut_old] <- w_fwd[fut_old] - U[fut_old, i]
          w_fwd[w_fwd < 0 & w_fwd > -1e-12] <- 0
        }
      }
      
      if (nk[z_old] == 0L) {
        clusters[[z_old]] <- NULL
        nk  <- nk[-z_old]
        sy  <- sy[-z_old]
        sy2 <- sy2[-z_old]
        
        relabel <- z > z_old
        z[relabel] <- z[relabel] - 1L
        K <- K - 1L
      }
      
      z[i] <- 0L
      
      hist_w <- numeric(K)
      if (i > 1L && K > 0L) {
        for (l in seq_len(i - 1L)) {
          zl <- z[l]
          if (zl > 0L) hist_w[zl] <- hist_w[zl] + U[i, l]
        }
      }
      
      future_by_cluster <- if (K > 0L) vector("list", K) else list()
      
      if (i < n) {
        fi <- seq.int(i + 1L, n)
        zf <- z[fi]
        
        
        for (jj in seq_along(fi)) {
          cl <- zf[jj]
          if (cl > 0L) {
            future_by_cluster[[cl]] <- c(future_by_cluster[[cl]], fi[jj])
          }
        }
      }
      
      logp <- rep(-Inf, K + 1L)
      
      if (K > 0L) {
        for (c in seq_len(K)) {
          lp_hist <- if (hist_w[c] > 0) log(hist_w[c]) else log_alpha
          
          future_adj <- 0.0
          fc <- future_by_cluster[[c]]
          
          if (!is.null(fc) && length(fc) > 0L) {
            w_base <- w_fwd[fc]
            w_new  <- w_base + U[fc, i]
            
            w_base[w_base < 0 & w_base > -1e-12] <- 0
            w_new[w_new < 0 & w_new > -1e-12] <- 0
            
            old_t <- safe_log_weight(w_base, log_alpha)
            new_t <- safe_log_weight(w_new, log_alpha)
            
            future_adj <- sum(new_t - old_t)
            future_adj <- max(-future_cap, min(future_cap, future_adj))
          }
          
          ph <- post_hypers_stats(nk[c], sy[c], sy2[c], mu0, lambda0, alpha0, beta0)
          lp_lik <- student_t_logpdf(y[i], ph$mu, ph$lambda, ph$alpha, ph$beta)
          
          logp[c] <- lp_hist + future_adj + lp_lik
        }
      }
      
      lp_lik_new   <- student_t_logpdf(y[i], mu0, lambda0, alpha0, beta0)
      logp[K + 1L] <- log_alpha + lp_lik_new
      
      p <- normalize_log_probs(logp)
      k_new <- sample.int(K + 1L, size = 1L, prob = p)
      
      # Subsequent sweeps also query i's support under its newly sampled label.
      w_fwd[i] <- if (k_new <= K) hist_w[k_new] else 0

      if (k_new == K + 1L) {
        clusters[[K + 1L]] <- i
        nk  <- c(nk, 1L)
        sy  <- c(sy, y[i])
        sy2 <- c(sy2, y[i]^2)
        z[i] <- K + 1L
        K <- K + 1L
      } else {
        clusters[[k_new]] <- c(clusters[[k_new]], i)
        nk[k_new]  <- nk[k_new]  + 1L
        sy[k_new]  <- sy[k_new]  + y[i]
        sy2[k_new] <- sy2[k_new] + y[i]^2
        z[i] <- k_new
      }
      
      if (i < n) {
        fi <- seq.int(i + 1L, n)
        fut_new <- fi[z[fi] == k_new]
        if (length(fut_new) > 0L) {
          w_fwd[fut_new] <- w_fwd[fut_new] + U[fut_new, i]
          w_fwd[w_fwd < 0 & w_fwd > -1e-12] <- 0
        }
      }
    }
    
    if (iter > burn_in && ((iter - burn_in) %% thin == 0L)) {
      keep_i <- keep_i + 1L
      Z_store[keep_i, ] <- z
    }
  }
  
  list(
    Z_samples = Z_store,
    final_assignments = z,
    clusters = clusters,
    K = K,
    tau = tau,
    sticky = sticky,
    alpha = alpha
  )
}

# some utils 
run_lengths <- function(z) {
  check_labels(z)
  z <- as.integer(z)
  z <- z[!is.na(z)]
  if (length(z) == 0L) {
    return(data.frame(state = integer(0), duration = integer(0)))
  }
  r <- rle(z)
  data.frame(state = r$values, duration = r$lengths)
}

summarize_durations <- function(z_mat) {
  if (!is.matrix(z_mat)) stop("z_mat must be a matrix.", call. = FALSE)
  check_labels(z_mat, "z_mat")
  
  out <- lapply(seq_len(nrow(z_mat)), function(i) {
    zi <- z_mat[i, ]
    zi <- zi[!is.na(zi)]
    if (length(zi) == 0L) return(NULL)
    
    rl <- run_lengths(zi)
    if (nrow(rl) == 0L) return(NULL)
    
    data.frame(
      sample = rep(i, nrow(rl)),
      state = rl$state,
      duration = rl$duration
    )
  })
  
  out <- Filter(Negate(is.null), out)
  
  if (length(out) == 0L) {
    return(data.frame(sample = integer(0), state = integer(0), duration = integer(0)))
  }
  
  do.call(rbind, out)
}

short_run_fraction <- function(z, min_run = 5L) {
  check_labels(z)
  check_scalar(min_run, "min_run", 1, integer = TRUE)
  z <- z[!is.na(z)]
  if (length(z) == 0L) return(NA_real_)
  rl <- rle(z)
  sum(rl$lengths[rl$lengths < min_run]) / length(z)
}

count_runs <- function(z) {
  check_labels(z)
  z <- z[!is.na(z)]
  if (length(z) == 0L) return(0L)
  length(rle(z)$lengths)
}