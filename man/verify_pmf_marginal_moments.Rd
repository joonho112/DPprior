% Please edit documentation in R/06_pmf_marginal.R
\name{verify_pmf_marginal_moments}
\alias{verify_pmf_marginal_moments}
\title{Compare two calculations of the marginal count moments}
\usage{
verify_pmf_marginal_moments(
  J,
  a,
  b,
  logS,
  M = .QUAD_NODES_DEFAULT,
  tol = 1e-06,
  verbose = TRUE
)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{logS}{Log Stirling table from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, by default 80.}

\item{tol}{Absolute tolerance, by default \code{1e-6}.}

\item{verbose}{If \code{TRUE}, print the comparisons.}
}
\value{
Invisibly, \code{TRUE} if all comparisons pass and \code{FALSE} otherwise.
Agreement at one order cannot establish integration accuracy.
}
\description{
Compare the mean and variance from \code{\link[=summary_K_marginal]{summary_K_marginal()}} with
\code{\link[=exact_K_moments]{exact_K_moments()}} at the same quadrature order. Each absolute
difference must be strictly less than \code{tol}.
}
\examples{
\dontrun{
logS <- compute_log_stirling(50)
DPprior:::verify_pmf_marginal_moments(50, 1.5, 0.5, logS)
}
}
\keyword{internal}
