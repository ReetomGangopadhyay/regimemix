check_numeric <- function(x, name, min_length = 1L) {
  if (!is.numeric(x) || is.complex(x) || !is.null(dim(x)) ||
      length(x) < min_length || any(!is.finite(x)))
    stop(name, " must be a finite numeric vector of length at least ", min_length, ".", call. = FALSE)
  invisible(x)
}

check_scalar <- function(x, name, lower = -Inf, strict = FALSE, integer = FALSE) {
  check_numeric(x, name)
  if (length(x) != 1L || (if (strict) x <= lower else x < lower) ||
      (integer && (x != floor(x) || x > .Machine$integer.max)))
    stop(name, " must be a finite ", if (integer) "integer " else "number ",
         if (strict) "greater than " else "at least ", lower, ".", call. = FALSE)
  invisible(x)
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
}

check_mixture <- function(y, alpha, its, mu0, lambda0, alpha0, beta0) {
  check_numeric(y, "y")
  check_scalar(its, "its", 1, integer = TRUE)
  check_scalar(mu0, "mu0")
  for (nm in c("alpha", "lambda0", "alpha0", "beta0"))
    check_scalar(get(nm), nm, 0, strict = TRUE)
  if (!is.finite(sum((y - mean(y))^2)) || !is.finite((mean(y) - mu0)^2))
    stop("Data scale exceeds numeric range; rescale y and its prior.", call. = FALSE)
}

check_retention <- function(its, burn_in, thin) {
  check_scalar(burn_in, "burn_in", 0, integer = TRUE)
  check_scalar(thin, "thin", 1, integer = TRUE)
  if (burn_in >= its || thin > its - burn_in)
    stop("burn_in and thin must retain at least one draw.", call. = FALSE)
}

normalize_transition <- function(A, K) {
  if (!is.matrix(A) || !is.numeric(A) || is.complex(A) ||
      !identical(dim(A), c(as.integer(K), as.integer(K))) ||
      any(!is.finite(A)) || any(A < 0) || any(rowSums(A) <= 0))
    stop("A must be a finite nonnegative K by K matrix with positive row sums.", call. = FALSE)
  A <- A / apply(A, 1L, max)
  A / rowSums(A)
}

normalize_initial <- function(p, K) {
  check_numeric(p, "init_prob")
  if (length(p) != K || any(p < 0) || max(p) <= 0)
    stop("init_prob must contain K nonnegative weights with positive total.", call. = FALSE)
  p <- p / max(p)
  p / sum(p)
}

check_garch <- function(p, name) {
  if (!is.list(p) || !all(c("mu", "omega", "alpha", "beta") %in% names(p)))
    stop(name, " must be a list with mu, omega, alpha and beta.", call. = FALSE)
  check_scalar(p$mu, paste0(name, "$mu"))
  check_scalar(p$omega, paste0(name, "$omega"), 0, strict = TRUE)
  check_scalar(p$alpha, paste0(name, "$alpha"), 0)
  check_scalar(p$beta, paste0(name, "$beta"), 0)
  if (p$alpha + p$beta >= 1)
    stop(name, " must satisfy alpha + beta < 1.", call. = FALSE)
}

check_labels <- function(z, name = "z") {
  if (!is.numeric(z) || is.complex(z) || any(!is.na(z) &
      (!is.finite(z) | z != floor(z) | abs(z) > .Machine$integer.max)))
    stop(name, " must contain integer state labels or NA.", call. = FALSE)
}

local_seed <- function(seed) {
  if (is.null(seed)) return(function() invisible(NULL))
  check_scalar(seed, "seed", 0, integer = TRUE)
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (existed) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(seed)
  function() {
    if (existed) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(list = ".Random.seed", envir = .GlobalEnv)
    invisible(NULL)
  }
}
