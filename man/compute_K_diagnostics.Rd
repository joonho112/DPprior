% Please edit documentation in R/14_diagnostics.R
\name{compute_K_diagnostics}
\alias{compute_K_diagnostics}
\title{Check the prior distribution of the occupied cluster count}
\usage{
compute_K_diagnostics(
  J,
  a,
  b,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08
)
}
\arguments{
\item{J}{Number of units to cluster, from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{M}{Number of quadrature nodes, by default 80.}

\item{M_verify}{Optional second order. The default is
\code{max(2 * M, M + 40)} when this is at most 512.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for the numerical checks.}
}
\value{
A list of count moments, discrete summaries and probabilities
on \code{support = 1:J}. See \code{verification} for the moment, probability
and discrete checks and \code{residuals} for numerical discrepancies.
Read \code{status} and \code{verified} before interpreting the summaries.
}
\description{
Compare numerical calculations of the moments and probabilities.
Check the mode, median and other integer quantiles separately.
}
\keyword{internal}
