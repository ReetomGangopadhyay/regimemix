\name{simulations}
\alias{rs_garch_2}
\alias{rs_garch_3}
\title{Simulate Regime-Switching GARCH Returns}
\description{Simulate returns with deterministic switches between two or three GARCH parameter regimes.}
\usage{
rs_garch_2(n, switch, params1, params2) 
rs_garch_3(n, switch1, switch2, params1, params2, params3) 
}
\arguments{
\item{n}{Integer simulation length.}
\item{switch}{Last observation in the first regime.}
\item{params1}{First-regime list with mu, omega, alpha, and beta; alpha + beta must be less than one.}
\item{params2}{Second-regime list with mu, omega, alpha, and beta; alpha + beta must be less than one.}
\item{switch1}{Last observation in the first regime.}
\item{switch2}{Last observation in the second regime.}
\item{params3}{Third-regime list with mu, omega, alpha, and beta; alpha + beta must be less than one.}
}
\value{A list containing r (returns), sigma (conditional standard deviation), and sigma2 (conditional variance).}
\details{
Supporting simulation helpers for the package's HMM demonstrations.
Regime switches are deterministic user-supplied indices, not sampled HMM
transitions. All regimes must satisfy the stationary GARCH parameter
restrictions checked by the implementation.
}

\seealso{\code{\link{regimemix-package}} for the model guide and bibliography.}
\examples{
p <- list(mu = 0, omega = 0.01, alpha = 0.05, beta = 0.9)
sim <- rs_garch_2(20, 10, p, p)
length(sim$r)
}
