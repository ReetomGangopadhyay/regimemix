\name{time_kernel}
\alias{make_time_kernel}
\title{Normalized Historical Time Kernel}
\description{Construct a lower-triangular matrix of historical weights. Each nonempty row sums to one; the first row is zero.}
\usage{
make_time_kernel(t_idx, tau = 10, sticky = 0) 
}
\arguments{
\item{t_idx}{Finite increasing numeric time indices, one per observation.}
\item{tau}{Positive exponential time-decay scale.}
\item{sticky}{Finite log multiplier on the immediately preceding observation.}
}
\value{A numeric square matrix with one row and column per time index.}
\details{
For \eqn{j < i}, the row weights are proportional to
\deqn{\exp\{-(t_i-t_j)/\mathtt{tau} + \mathtt{sticky}\,I(j=i-1)\}.}
The first row is zero. Every later row is normalized to total mass one.
The implementation uses shifted log weights to avoid numerical underflow.
\code{tau} is a time scale in the same units as \code{t_idx}; it is the
reciprocal of an exponential decay rate. \code{sticky = 0}
removes the predecessor boost; positive values favor it and negative values
penalize it. This normalized multiplicative rule differs from adding a fixed mass to
a cluster.
Normalization changes historical mass relative to mixture concentration.
}
\references{

Zhu, X., Ghahramani, Z., and Lafferty, J. (2005). \emph{Time-Sensitive Dirichlet Process Mixture Models}. Technical report CMU-CALD-05-104, Carnegie Mellon University. \url{https://pages.cs.wisc.edu/~jerryzhu/pub/tdpmTR.pdf}.

Fox, E. B., Sudderth, E. B., Jordan, M. I., and Willsky, A. S. (2011). A sticky HDP-HMM with application to speaker diarization. \emph{The Annals of Applied Statistics}, 5(2A), 1020--1056. \doi{10.1214/10-AOAS395}. Background on persistence in Markov models.
}
\seealso{\code{\link{regimemix-package}} for the model guide and bibliography.}
\examples{
make_time_kernel(1:4, tau = 2)
}
