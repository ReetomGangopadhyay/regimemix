\name{stochastic_volatility}
\alias{sv_ihmm_mcmc}
\alias{predictive_lpl}
\title{Truncated Stochastic Volatility Hidden Markov Model}
\description{Fit a fixed-truncation stochastic volatility model using forward filtering and backward sampling. This research implementation is not a slice or beam sampler.}
\usage{
sv_ihmm_mcmc(r, K_trunc = 20, n_burnin = 2000, n_draws = 2000, lambda_h = 5, a_eta = 2, 
    b_eta = 8, a_alp = 2, b_alp = 8, sv_a = 5, sv_b = 0.25, seed = 123, verbose_every = 0) 
predictive_lpl(r, fit, t0) 
}
\arguments{
\item{r}{Finite numeric returns; the SV sampler requires at least five observations; constant series and singleton initialization clusters are supported.}
\item{K_trunc}{Integer truncation level, at least two.}
\item{n_burnin}{Nonnegative integer number of discarded MCMC iterations.}
\item{n_draws}{Positive integer number of retained MCMC draws.}
\item{lambda_h}{Nonnegative Poisson block-length parameter.}
\item{a_eta}{Positive gamma prior shape for eta.}
\item{b_eta}{Positive gamma prior rate for eta.}
\item{a_alp}{Positive gamma prior shape for transition concentration.}
\item{b_alp}{Positive gamma prior rate for transition concentration.}
\item{sv_a}{Positive inverse-gamma prior shape for volatility innovation variance.}
\item{sv_b}{Positive inverse-gamma prior scale for volatility innovation variance.}
\item{seed}{Optional nonnegative integer seed, local to this call. The caller RNG state is restored afterward. NULL consumes the caller RNG stream.}
\item{verbose_every}{Progress interval; for the SV sampler, NULL or zero disables printing.}
\item{fit}{Fitted object returned by sv_ihmm_mcmc.}
\item{t0}{Integer conditioning index from one to sample length minus one.}
}
\value{The sampler returns phi, sigma2_v, K_active, alpha, eta, h, mu_st, omega2_st, state, and K_trunc. Matrices have draws in rows and observations in columns. predictive_lpl returns a Monte Carlo log predictive density using the parameters assigned at t0. It does not integrate a new state transition; a fit using later observations does not give an out-of-sample score.}
\details{
The code uses fixed-truncation FFBS with latent stochastic volatility,
inspired by Li et al. (2024). It is not a literal implementation of that
article's complete sampler or predictive density simulation. Emissions have
variance \code{omega2[state] * exp(h)}, with an AR(1) latent log-volatility
process. Concentration priors use gamma shape/rate parameters. Innovation
variance uses inverse-gamma shape \code{sv_a} and scale \code{sv_b}.
Proposals for \code{phi} are accepted only inside \code{abs(phi) < 0.9999}.

Burn-in is discarded internally; every subsequent draw is stored.
There is no internal thinning argument. Thinning and multiple-chain ESS
and Gelman--Rubin diagnostics must be computed downstream. Use different
seeds for distinct chains. Inspect trace plots and effective sample sizes for each parameter.
Raw state labels are not aligned between draws or chains. \code{mu_st} and
\code{omega2_st} contain parameters selected along each sampled path, not
parameter tables for all truncated states.

\code{predictive_lpl} holds the time-\code{t0} state's emission parameters
fixed while propagating volatility. It does not average over a transition
to a new state. It is a same-state diagnostic, not the full predictive
density of Li et al. (2024). A fit that includes future observations cannot
be interpreted as an out-of-sample evaluation.
}
\references{

Li, C., Maheu, J. M., and Yang, Q. (2024). An infinite hidden Markov model with stochastic volatility. \emph{Journal of Forecasting}, 43(6), 2187--2211. \doi{10.1002/for.3123}.
}
\seealso{\code{\link{regimemix-package}} for the model guide and bibliography.}
\examples{
set.seed(3)
r <- rnorm(30)
fit <- sv_ihmm_mcmc(r, K_trunc = 6, n_burnin = 2, n_draws = 3,
                    verbose_every = 0)
dim(fit$state)
}
