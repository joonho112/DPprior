% Please edit documentation in R/06_pmf_marginal.R
\name{quantile_K_marginal}
\alias{quantile_K_marginal}
\title{Quantiles of the cluster count under a Gamma prior}
\usage{
quantile_K_marginal(
  p,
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
\item{p}{One or more probabilities between zero and one, inclusive.}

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
An integer vector of the same length as \code{p}. The
\code{"marginal_metadata"} attribute includes \code{status} and the results
of the discrete comparisons. The check does not substitute the
second quantile for the first.
}
\description{
Find the smallest cluster count whose cumulative prior probability
reaches \code{p}. At the endpoints the function returns 1 for \code{p = 0} and
\code{J} for \code{p = 1}.
}
\details{
A small error in a probability can change an integer quantile. With
\code{M_verify}, the two quantiles must agree and the independent integration
check must distinguish the requested probability from a jump that
could change the answer. For an unresolved quantile the result is
marked \code{"approximate"}, or an error is raised if \code{strict = TRUE}.
}
\examples{
logS <- compute_log_stirling(50)
q <- quantile_K_marginal(c(0, 0.25, 0.5, 0.75, 1), 50, 1.5, 0.5, logS,
                         M_verify = 160, strict = TRUE)
as.integer(q)
q[4] - q[2]  # Interquartile range in clusters

}
\seealso{
Other marginal count functions:
\code{\link[=K_moments]{K_moments()}},
\code{\link[=cdf_K_marginal]{cdf_K_marginal()}},
\code{\link[=exact_K_moments]{exact_K_moments()}},
\code{\link[=mode_K_marginal]{mode_K_marginal()}},
\code{\link[=pmf_K_marginal]{pmf_K_marginal()}},
\code{\link[=summary_K_marginal]{summary_K_marginal()}}
}
\concept{marginal count functions}
\concept{marginal_K}
