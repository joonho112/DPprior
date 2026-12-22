% Please edit documentation in R/14_diagnostics.R
\name{.get_K_pmf_support}
\alias{.get_K_pmf_support}
\title{Align the count probabilities with counts from one through J}
\usage{
.get_K_pmf_support(
  J,
  a,
  b,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  replay_unavailable = FALSE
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

\item{replay_unavailable}{If \code{TRUE}, repeat a calculation in which
the independent reference integral was unavailable. Keep that
restriction even if the integral can now be evaluated.}
}
\value{
A list with \code{support}, \code{pmf}, the second probability vector
\code{verification_pmf} when available, \code{status}, \code{metadata},
\code{controls} and \code{reference}. Entry \code{k} of \code{pmf} is for \code{k} clusters.
}
\description{
Check the entire vector returned by \code{\link[=pmf_K_marginal]{pmf_K_marginal()}} and remove
the entry for zero occupied clusters before computing diagnostics.
}
\keyword{internal}
