\name{durations}
\alias{run_lengths}
\alias{summarize_durations}
\alias{short_run_fraction}
\alias{count_runs}
\title{Summarize State Durations}
\description{Compute consecutive runs and duration summaries. Missing labels are removed before runs are computed, so runs separated only by missing values are joined.}
\usage{
run_lengths(z) 
summarize_durations(z_mat) 
short_run_fraction(z, min_run = 5L) 
count_runs(z) 
}
\arguments{
\item{z}{Integer state labels.}
\item{z_mat}{Matrix of state labels, with samples in rows.}
\item{min_run}{Positive run-length threshold.}
}
\value{run_lengths returns a data frame with state and duration. summarize_durations adds a sample column for each matrix row. short_run_fraction returns the fraction of observations in runs shorter than min_run (NA for empty input). count_runs returns the number of runs.}
\details{
Durations count observations, not elapsed calendar time.
These helpers do not perform co-clustering, HAC, VI scoring or posterior
label alignment. State numbers should not be pooled as if they identified
the same regime across arbitrary MCMC draws. Missing values are removed
before counting, so separated runs may be joined.
}

\seealso{\code{\link{regimemix-package}} for the model guide and bibliography.}
\examples{
run_lengths(c(1, 1, 2, 2, 2))
count_runs(c(1, 1, 2))
}
