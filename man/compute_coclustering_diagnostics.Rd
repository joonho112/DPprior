% Please edit documentation in R/14_diagnostics.R
\name{compute_coclustering_diagnostics}
\alias{compute_coclustering_diagnostics}
\title{Check the prior moments of the probability of sharing a component}
\usage{
compute_coclustering_diagnostics(
  a,
  b,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08
)
}
\arguments{
\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{M}{Number of quadrature nodes, by default 80.}

\item{M_verify}{Optional second order. The default is
\code{max(2 * M, M + 40)} when this is at most 512.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for the numerical checks.}
}
\value{
A list with the prior \code{mean}, \code{var} and \code{sd} of this
probability. An unchecked result has \code{status = "approximate"}
and \code{usable = FALSE}. See \code{verification} for the comparisons.
}
\description{
Given the population weights, two independent units share a component
with probability \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2}. Here the weights and the
concentration are random.
}
\keyword{internal}
