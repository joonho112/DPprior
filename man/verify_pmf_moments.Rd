% Please edit documentation in R/04_pmf_conditional.R
\name{verify_pmf_moments}
\alias{verify_pmf_moments}
\title{Compare two calculations of the conditional count moments}
\usage{
verify_pmf_moments(J, alpha, logS, tol = 1e-08, verbose = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}

\item{logS}{The matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J} or a
larger number of units.}

\item{tol}{Absolute tolerance for each moment. The default is \code{1e-8}.}

\item{verbose}{If \code{TRUE} (the default), print both comparisons.}
}
\value{
A logical value, invisibly. Both absolute differences must
be strictly less than \code{tol} for the check to return \code{TRUE}.
}
\description{
Compare the mean and variance from the count probabilities with
the finite sums in \code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}} and \code{\link[=var_K_given_alpha]{var_K_given_alpha()}}.
The printed labels \code{digamma} and \code{trigamma} refer to equivalent
formulas for these sums.
}
\examples{
\dontrun{
logS <- compute_log_stirling(50)
DPprior:::verify_pmf_moments(50, 2, logS)
}
}
\keyword{internal}
