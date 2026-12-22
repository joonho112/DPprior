% Please edit documentation in R/06_pmf_marginal.R
\name{cdf_K_marginal}
\alias{cdf_K_marginal}
\title{Cumulative probabilities for the cluster count under a Gamma prior}
\usage{
cdf_K_marginal(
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
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{a, b}{Positive shape and rate of the Gamma prior for the
concentration parameter \eqn{\alpha}{alpha}.}

\item{logS}{Log Stirling numbers from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, from 1 to 512. The default is 80.}

\item{M_verify}{Optional second order, at least \code{max(2 * M, M + 40)}
and at most 512. Omit it for a single, unchecked calculation.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for numerical comparisons.}

\item{strict}{If \code{TRUE}, require \code{M_verify} and stop if verification fails.}
}
\value{
A nondecreasing numeric vector of length \code{J + 1}, starting
at zero and ending at one. Entry \code{k + 1} gives
\eqn{\Pr(K_J \leq k)}{Pr(K_J <= k)}. The \code{"marginal_metadata"} attribute records
the checks described in \code{\link[=pmf_K_marginal]{pmf_K_marginal()}}.
}
\description{
Find the prior probability that \code{J} units occupy at most \eqn{k}
clusters for each \eqn{k} from 0 through \code{J}.
}
\examples{
logS <- compute_log_stirling(50)
F_K <- cdf_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
# Probability of at most 10 clusters, then of 4 through 10 clusters.
c(at_most_10 = F_K[11], four_to_ten = F_K[11] - F_K[4])

}
\seealso{
Other marginal count functions:
\code{\link[=K_moments]{K_moments()}},
\code{\link[=exact_K_moments]{exact_K_moments()}},
\code{\link[=mode_K_marginal]{mode_K_marginal()}},
\code{\link[=pmf_K_marginal]{pmf_K_marginal()}},
\code{\link[=quantile_K_marginal]{quantile_K_marginal()}},
\code{\link[=summary_K_marginal]{summary_K_marginal()}}
}
\concept{marginal count functions}
\concept{marginal_K}
