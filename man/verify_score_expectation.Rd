% Please edit documentation in R/07_jacobian.R
\name{verify_score_expectation}
\alias{verify_score_expectation}
\title{Check the mean of each Gamma score under quadrature}
\usage{
verify_score_expectation(
  a,
  b,
  M = .QUAD_NODES_VERIFICATION,
  verbose = TRUE,
  tolerance = 0.001
)
}
\arguments{
\item{a}{Positive, finite Gamma shape.}

\item{b}{Positive, finite Gamma rate.}

\item{M}{Number of nodes, an integer from 1 to 512 (default 200).}

\item{verbose}{If \code{TRUE}, print both estimated expectations.}

\item{tolerance}{Nonnegative absolute tolerance for each expectation
(default \code{1e-3}).}
}
\value{
A list, returned invisibly. \code{E_score_a} and \code{E_score_b} are
the two estimates. \code{abs_error} gives their distances from zero.
The list records \code{M} and \code{tolerance}. If both errors are finite
and at most \code{tolerance}, \code{passed} is true and \code{status} is
\code{"converged"}. Otherwise \code{status} is \code{"approximate"}.
}
\description{
Both scores satisfy \eqn{E[s_\theta(\alpha)] = 0}{E[s_theta(alpha)] = 0}. The rate score is
linear in \eqn{\alpha}{alpha}, so its integral is usually close to zero.
For small shapes, the logarithm in the shape score can leave a
substantial discrepancy even at high orders.
}
\details{
This check integrates the scores alone. \code{\link[=moments_with_jacobian]{moments_with_jacobian()}}
subtracts the limiting conditional moments at zero concentration
before multiplying by the scores. It checks those derivatives
separately. The package tests also compare with adaptive integration
over log concentration.
}
\examples{
\dontrun{
s <- DPprior:::verify_score_expectation(a = 2, b = 1)
s$abs_error
s$status
}
}
\keyword{internal}
