\name{gaussian_hmm}
\alias{hmm_forward_backward}
\alias{fit_gaussian_hmm_em}
\title{Gaussian Hidden Markov Models}
\description{Compute log-space forward-backward probabilities or estimate Gaussian emission and transition parameters using expectation maximization.}
\usage{
hmm_forward_backward(y, A, mu, sigma, init_prob = NULL) 
fit_gaussian_hmm_em(y, K = 2, n_iter = 200, tol = 1e-08,
    init_mu = NULL, init_sigma = NULL, init_A = NULL,
    init_prob = NULL, reorder_by_sigma = TRUE, verbose = FALSE)
}
\arguments{
\item{y}{Finite numeric observations.}
\item{A}{Square transition matrix with nonnegative entries and positive row sums.}
\item{mu}{Numeric vector of state means.}
\item{sigma}{Positive state standard deviations.}
\item{init_prob}{Initial state probabilities, or NULL for a stationary distribution.}
\item{K}{Integer number of states, at least two.}
\item{n_iter}{Positive integer iteration limit.}
\item{tol}{Nonnegative relative log-likelihood convergence tolerance.}
\item{init_mu}{Initial means, or NULL for quantile initialization.}
\item{init_sigma}{Initial standard deviations, or NULL for automatic initialization.}
\item{init_A}{Initial transition matrix, or NULL for persistent transitions.}
\item{reorder_by_sigma}{Whether to order fitted states by increasing standard deviation.}
\item{verbose}{Whether to print iteration progress.}
}
\value{The forward-backward function returns alpha (filtered probabilities), beta (backward weights), gamma (smoothed probabilities), xi (transition probabilities), B (emission densities), cscale, loglik, init_prob, A, mu, and sigma. Additional log_alpha, log_beta, log_B and log_cscale fields remain usable when their ordinary-scale counterparts underflow or overflow. The fitted model returns emission and transition parameters, initial probabilities, alpha, gamma, the marginal maximum-probability state path, high_vol_state, filtered_prob and smoothed_prob for that state, loglik, loglik_trace (initial likelihood followed by accepted updates), y, K, converged, and iterations. The state path is a marginal classification, not Viterbi decoding.}
\details{
See Rabiner (1989) for HMM inference and estimation.
The package evaluates forward-backward recursions in log space, preserving
zero transitions. EM uses a relative likelihood tolerance; convergence is
not a guarantee of a global optimum. The likelihood trace includes the
initial fit and every accepted update.

States are ordered by emission standard deviation by default.
\code{high_vol_state} selects the largest \code{sigma}, even when the input
is a transformed volatility proxy. For such input, dispersion of the proxy
is different from its mean level: to identify the largest mean log proxy,
use \code{k <- which.max(fit$mu)} and \code{fit$gamma[, k]}.

The state path maximizes each smoothed marginal separately, not the joint
path probability. It need not satisfy structural zero transitions.
Filtered probabilities condition on data through each time with model
parameters held fixed. Parameters estimated using later data do not give
out-of-sample probabilities.

A rolling volatility proxy is not constructed automatically by
this function. See the installed model guide for its trailing-window recipe.
}
\references{

Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in speech recognition. \emph{Proceedings of the IEEE}, 77(2), 257--286. \doi{10.1109/5.18626}.
}
\seealso{\code{\link{regimemix-package}} for the model guide and bibliography.}
\examples{
set.seed(2)
fit <- fit_gaussian_hmm_em(rnorm(30), n_iter = 5, verbose = FALSE)
rowSums(fit$gamma)
}
