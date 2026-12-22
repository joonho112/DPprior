% Please edit documentation in R/06_pmf_marginal.R
\name{verify_pmf_marginal_convergence}
\alias{verify_pmf_marginal_convergence}
\title{Compare the marginal count distribution at successive orders}
\usage{
verify_pmf_marginal_convergence(
  J,
  a,
  b,
  logS,
  M_values = c(20L, 40L, 80L, 120L),
  verbose = TRUE,
  abs_tol = 1e-10,
  rel_tol = 1e-08
)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{logS}{Log Stirling table from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M_values}{Quadrature orders to compare, in the order given.}

\item{verbose}{If \code{TRUE}, print the comparisons.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances.}
}
\value{
Invisibly, a data frame with the order, moments and absolute
changes in the moments. The column \code{within_budget} compares only
\code{L1_change} with \code{abs_tol + rel_tol}. The first row has \code{NA} for
the comparisons.
}
\description{
Sum the absolute changes in probability over all counts. This
discrepancy is twice the total variation distance between the two
computed distributions. It need not decrease at every step.
}
\examples{
\dontrun{
logS <- compute_log_stirling(50)
DPprior:::verify_pmf_marginal_convergence(50, 1.5, 0.5, logS)
}
}
\keyword{internal}
