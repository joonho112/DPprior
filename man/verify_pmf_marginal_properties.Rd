% Please edit documentation in R/06_pmf_marginal.R
\name{verify_pmf_marginal_properties}
\alias{verify_pmf_marginal_properties}
\title{Check the marginal count probabilities}
\usage{
verify_pmf_marginal_properties(
  J,
  a,
  b,
  logS,
  M = .QUAD_NODES_DEFAULT,
  tol = 1e-10,
  verbose = TRUE
)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{logS}{Log Stirling table from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, by default 80.}

\item{tol}{Absolute tolerance, by default \code{1e-10}.}

\item{verbose}{If \code{TRUE}, print the comparisons.}
}
\value{
Invisibly, \code{TRUE} if all comparisons pass and \code{FALSE} otherwise.
Agreement at one order cannot establish integration accuracy.
}
\description{
Check that the probabilities sum to one, that count zero has no
mass and that no probability is negative. Also check that the
cumulative probabilities are nondecreasing and end at one.
}
\examples{
\dontrun{
logS <- compute_log_stirling(50)
DPprior:::verify_pmf_marginal_properties(50, 1.5, 0.5, logS)
}
}
\keyword{internal}
