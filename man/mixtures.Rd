\name{mixtures}
\alias{dpm_gibbs}
\alias{tdpm_gibbs}
\alias{tdpm_gibbs_future}
\title{Dirichlet Process Mixture Samplers}
\description{Collapsed normal-inverse-gamma mixture samplers. The temporal variants use exponentially decaying historical weights; the future-aware variant also applies a capped future adjustment.}
\usage{
dpm_gibbs(y, alpha = 1, its = 1000, mu0 = 0, lambda0 = 1, alpha0 = 1, beta0 = 1) 
tdpm_gibbs(y, t_idx = seq_along(y), alpha = 0.1, its = 3000, burn_in = 1000, thin = 5, 
    mu0 = 0, lambda0 = 1, alpha0 = 1, beta0 = 1, tau = 10, sticky = 0) 
tdpm_gibbs_future(y, t_idx = seq_along(y), alpha = 0.1,
    its = 3000, burn_in = 1000, thin = 5, mu0 = 0,
    lambda0 = 1, alpha0 = 1, beta0 = 1, tau = 10,
    sticky = 0, verbose = FALSE, verbose_every = 200L,
    future_cap = 3)
}
\arguments{
\item{y}{Finite numeric observations.}
\item{alpha}{Positive mixture concentration.}
\item{its}{Positive integer number of iterations.}
\item{mu0}{Prior location.}
\item{lambda0}{Positive prior mean precision multiplier.}
\item{alpha0}{Positive inverse-gamma shape.}
\item{beta0}{Positive inverse-gamma scale.}
\item{t_idx}{Finite increasing numeric time indices, one per observation.}
\item{burn_in}{Nonnegative integer number of initial iterations to discard.}
\item{thin}{Positive integer retention interval.}
\item{tau}{Positive exponential time-decay scale.}
\item{sticky}{Finite log multiplier on the immediately preceding observation.}
\item{verbose}{Whether to print iteration progress.}
\item{verbose_every}{Positive integer progress interval, used when verbose is TRUE.}
\item{future_cap}{Nonnegative bound on the log future adjustment.}
}
\value{A list containing Z_samples (retained draws by observations), final_assignments, clusters, and K. Temporal fits also return tau, sticky, and alpha. The DPM stores every iteration; temporal fits retain iterations after burn_in at multiples of thin and require at least one retained draw.}
\details{
The prior is normal-inverse-gamma: variance has inverse-gamma shape
\code{alpha0} and scale \code{beta0}, and the conditional mean variance is
\code{sigma2 / lambda0}. The inverse-gamma density is proportional to
\eqn{v^{-a-1}\exp(-b/v)}. Cluster parameters are integrated out.

The DPM uses count-based allocation weights. Temporal samplers adapt the
ideas of Zhu et al. (2005) using row-normalized historical weights.
Larger \code{tau} means slower decay. \code{sticky} is a log multiplier on
the predecessor kernel weight, not an additive HDP transition mass.

In \code{tdpm_gibbs}, existing clusters with zero historical support are
excluded. History-only describes the prior weights: predictive densities
still use other observations in the full partition, including future observations.

The future-aware sampler adapts the future allocation factors in Figure 3 of Zhu et al. (2005) and caps their combined log contribution. It uses \code{log(alpha)} for
zero historical support, and for future support below \code{1e-12}.
Therefore \code{future_cap = 0} need not reproduce \code{tdpm_gibbs}.
The shared base future term cancels in normalization. These fallback and
clipping rules do not establish exact Gibbs inference for a two-sided prior.

Align labels before comparing individual clusters across draws.
}
\references{

Zhu, X., Ghahramani, Z., and Lafferty, J. (2005). \emph{Time-Sensitive Dirichlet Process Mixture Models}. Technical report CMU-CALD-05-104, Carnegie Mellon University. \url{https://pages.cs.wisc.edu/~jerryzhu/pub/tdpmTR.pdf}.

Fox, E. B., Sudderth, E. B., Jordan, M. I., and Willsky, A. S. (2011). A sticky HDP-HMM with application to speaker diarization. \emph{The Annals of Applied Statistics}, 5(2A), 1020--1056. \doi{10.1214/10-AOAS395}. Background on persistence in Markov models.
}
\seealso{\code{\link{regimemix-package}} for the model guide and bibliography.}
\examples{
set.seed(1)
y <- c(rnorm(10, -2), rnorm(10, 2))
fit <- tdpm_gibbs(y, its = 12, burn_in = 4, thin = 2)
dim(fit$Z_samples)
}
