% Please edit documentation in R/06_pmf_marginal.R
\name{log_pmf_K_marginal}
\alias{log_pmf_K_marginal}
\title{Log probabilities of the cluster count under a Gamma prior}
\usage{
log_pmf_K_marginal(
  J,
  a,
  b,
  logS,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{logS}{Log Stirling table from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, by default 80.}

\item{M_verify}{Optional second order, at least \code{max(2 * M, M + 40)}
and at most 512.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for comparing distributions and moments.}

\item{strict}{If \code{TRUE}, require a second order and successful verification.}
}
\value{
A numeric vector of length \code{J + 1}. Entry \code{k + 1} holds the
log probability of \code{k} clusters. The first entry is \code{-Inf}.
The \code{"marginal_metadata"} attribute records the method and checks,
including the original comparisons if a replacement was used.
}
\description{
Combine conditional count distributions on the log scale to preserve
small tail probabilities. See \code{\link[=pmf_K_marginal]{pmf_K_marginal()}} for probabilities on
the original scale.
}
\details{
At each node \eqn{m}, first normalize the conditional probabilities
\eqn{p_{k\mid m}}{p_(k|m)}. For quadrature weights \eqn{w_m}, sum on the log scale,
\deqn{\log p_k \approx \log\sum_m
  \exp\{\log w_m+\log p_{k\mid m}\}.}{log p_k is approximately log(sum over m of exp(log w_m + log p_(k|m))).}
Verification compares the full distributions, the probability of
one cluster and the moments computed directly and from the probabilities.
It also checks both orders against an integral over log concentration.
A replacement integral requires a separate check.
}
\keyword{internal}
