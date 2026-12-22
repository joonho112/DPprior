% Please edit documentation in R/02_quadrature.R
\name{.verify_gamma_quadrature_order}
\alias{.verify_gamma_quadrature_order}
\title{Check a Gamma expectation at a higher quadrature order}
\usage{
.verify_gamma_quadrature_order(
  f,
  a,
  b,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-12,
  rel_tol = 1e-10
)
}
\arguments{
\item{f}{Function of one node returning one finite number.}

\item{a, b}{Positive, finite Gamma shape and rate.}

\item{M}{Initial order (default 80). Integers from 1 to 512 are
accepted as orders, but checking requires \code{M <= 256}.}

\item{M_verify}{Second order, at least \code{max(2 * M, M + 40)} and
at most 512. The default \code{NULL} uses the minimum. For \code{M > 256}, the error
\code{dpprior_quadrature_verification_error} occurs even with an explicit order.}

\item{abs_tol, rel_tol}{Nonnegative finite absolute and relative
tolerances, by default \code{1e-12} and \code{1e-10}.}
}
\value{
A list with estimates \code{selected} and \code{verification}, their
\code{abs_difference}, and the \code{tolerance}, calculated as
\code{abs_tol + rel_tol * max(abs(selected), abs(verification))}.
When both estimates and their difference are finite and the
difference is at most the tolerance, \code{passed} is true and \code{status}
is \code{"converged"}. A nonfinite estimate gives \code{"failed"}. Other
discrepancies give \code{"approximate"}. The \code{metadata} list records
both orders, the required minimum, and details of both rules.
}
\description{
Compare two Gauss-Laguerre approximations to the same expectation.
This checks sensitivity to the order within one quadrature method.
}
\keyword{internal}
