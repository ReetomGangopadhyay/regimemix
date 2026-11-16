\name{regimemix-package}
\alias{regimemix-package}
\alias{regimemix}
\docType{package}
\title{Temporal Mixture Models and Hidden Markov Regime Models}
\description{Research software for collapsed Gaussian mixtures, temporally
weighted clustering, Gaussian HMMs, and a truncated stochastic-volatility HMM.}
\details{
Reetom Gangopadhyay developed regimemix as part of his senior statistics honors thesis at Boston University, \emph{Bayesian Nonparametric and Markovian Frameworks for Regime Identification in Financial Time Series}, which he defended in May 2026.

Use \code{citation("regimemix")} to cite the package. The installed guide covers the model priors, temporal weights and state summaries. To locate the guide, bibliography and example analysis, run
\preformatted{
system.file("doc", "model-guide.md", package = "regimemix")
system.file("doc", "references.bib", package = "regimemix")
system.file("examples", "model-workflow.R", package = "regimemix")
}
The example uses synthetic data and short demonstration runs. Scoring,
HAC/VI summaries and MCMC convergence diagnostics remain outside the
exported package API.
}
\references{

Zhu, X., Ghahramani, Z., and Lafferty, J. (2005). \emph{Time-Sensitive Dirichlet Process Mixture Models}. Technical report CMU-CALD-05-104, Carnegie Mellon University. \url{https://pages.cs.wisc.edu/~jerryzhu/pub/tdpmTR.pdf}.

Fox, E. B., Sudderth, E. B., Jordan, M. I., and Willsky, A. S. (2011). A sticky HDP-HMM with application to speaker diarization. \emph{The Annals of Applied Statistics}, 5(2A), 1020--1056. \doi{10.1214/10-AOAS395}. Background on persistence in Markov models.

Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in speech recognition. \emph{Proceedings of the IEEE}, 77(2), 257--286. \doi{10.1109/5.18626}.

Li, C., Maheu, J. M., and Yang, Q. (2024). An infinite hidden Markov model with stochastic volatility. \emph{Journal of Forecasting}, 43(6), 2187--2211. \doi{10.1002/for.3123}.
}
\seealso{\code{\link{dpm_gibbs}}, \code{\link{tdpm_gibbs}},
\code{\link{tdpm_gibbs_future}}, \code{\link{fit_gaussian_hmm_em}},
\code{\link{sv_ihmm_mcmc}}}
