% Please edit documentation in R/05_moments_marginal.R
\name{verify_quadrature_convergence}
\alias{verify_quadrature_convergence}
\title{Compare successive quadrature orders for the count moments}
\usage{
verify_quadrature_convergence(
  J,
  a,
  b,
  M_values = c(20, 40, 60, 80, 100, 120),
  verbose = TRUE,
  abs_tol = 1e-10,
  rel_tol = 1e-08
)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{M_values}{Orders to try, in the order given.}

\item{verbose}{If \code{TRUE}, print the calculations.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances.}
}
\value{
Invisibly, a data frame of moments, absolute changes and
tolerances. Each tolerance is \code{abs_tol} plus \code{rel_tol} times the
larger absolute value being compared. \code{within_budget} is true
if both moments agree and \code{NA} for the first row.
}
\description{
Compare each calculation with the one immediately preceding it.
The discrepancies need not decrease as the order increases. Two
orders can also agree while both miss part of the integral.
}
\examples{
\dontrun{
DPprior:::verify_quadrature_convergence(50, 1.5, 0.5)
}
}
\keyword{internal}
