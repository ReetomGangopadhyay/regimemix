\name{demos}
\alias{run_hmm_demo_2state_returns}
\alias{run_hmm_demo_3state_proxy}
\alias{plot_hmm_demo_2state}
\alias{plot_hmm_demo_3state}
\title{Simulated Hidden Markov Model Demonstrations}
\description{Generate synthetic data, fit Gaussian hidden Markov models, and plot the results using base graphics.}
\usage{
run_hmm_demo_2state_returns(seed = 123, n = 200, switch = 100) 
run_hmm_demo_3state_proxy(seed = 123, n = 300, switch1 = 100, switch2 = 200, eps = 1e-10) 
plot_hmm_demo_2state(obj) 
plot_hmm_demo_3state(obj) 
}
\arguments{
\item{seed}{Optional nonnegative integer seed, local to this call. The caller RNG state is restored afterward. NULL consumes the caller RNG stream.}
\item{n}{Integer simulation length.}
\item{switch}{Last observation in the first regime.}
\item{switch1}{Last observation in the first regime.}
\item{switch2}{Last observation in the second regime.}
\item{eps}{Positive offset before taking logarithms.}
\item{obj}{Result of the corresponding demo wrapper.}
}
\value{Simulation wrappers return lists containing sim, fit, and switch locations; the three-state wrapper also returns x and eps. Plot helpers draw to the current graphics device.}
\details{
These helpers simulate returns. The three-state demo uses
\code{log(r^2 + eps)} without rolling smoothing. To use a smoothed proxy,
construct the log of a trailing mean of squared returns plus an offset
with \code{stats::filter} before calling \code{fit_gaussian_hmm_em}.

The proxy plot shows the smoothed probability of the state with the highest mean log proxy.
}
\references{

Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in speech recognition. \emph{Proceedings of the IEEE}, 77(2), 257--286. \doi{10.1109/5.18626}.
}
\seealso{\code{\link{regimemix-package}} for the model guide and bibliography.}
\examples{
obj <- run_hmm_demo_2state_returns(n = 30, switch = 15)
length(obj$fit$state)
}
