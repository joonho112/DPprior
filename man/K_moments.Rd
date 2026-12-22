% Please edit documentation in R/05_moments_marginal.R
\name{K_moments}
\alias{K_moments}
\title{Return the prior mean and variance of the cluster count as a vector}
\usage{
K_moments(
  J,
  a,
  b,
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

\item{M}{Number of quadrature nodes, from 1 to 512. The default is 80.}

\item{M_verify}{Optional second order, at least \code{max(2 * M, M + 40)}
and at most 512. Omit it for a single, unchecked calculation.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for numerical comparisons.}

\item{strict}{If \code{TRUE}, require \code{M_verify} and stop if verification fails.}
}
\value{
A numeric vector with elements \code{mean} and \code{var}. Its
\code{"marginal_metadata"} attribute gives \code{status}, \code{decomposition}
and \code{quadrature}. The status is \code{"approximate"} when \code{M_verify}
is omitted.
}
\description{
Use the two moments in a calculation. For a list with the variance
decomposition and numerical checks, see \code{\link[=exact_K_moments]{exact_K_moments()}}.
}
\examples{
m <- K_moments(50, 2, 1, M_verify = 160, strict = TRUE)
attr(m, "marginal_metadata")$status
m[["var"]] / m[["mean"]]

}
\seealso{
Other marginal count functions:
\code{\link[=cdf_K_marginal]{cdf_K_marginal()}},
\code{\link[=exact_K_moments]{exact_K_moments()}},
\code{\link[=mode_K_marginal]{mode_K_marginal()}},
\code{\link[=pmf_K_marginal]{pmf_K_marginal()}},
\code{\link[=quantile_K_marginal]{quantile_K_marginal()}},
\code{\link[=summary_K_marginal]{summary_K_marginal()}}
}
\concept{marginal count functions}
\concept{marginal_K}
