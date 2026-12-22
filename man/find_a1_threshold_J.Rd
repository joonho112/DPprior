% Please edit documentation in R/13_error_bounds.R
\name{find_a1_threshold_J}
\alias{find_a1_threshold_J}
\title{Find the first sample size tested that meets both A1 error targets}
\usage{
find_a1_threshold_J(
  a,
  b,
  target_error = 0.05,
  target_var_error = NULL,
  J_min = 10,
  J_max = 500,
  step = 10,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{a, b}{Positive finite Gamma shape and rate, respectively.}

\item{target_error}{Positive relative error limit for the mean, expressed
as a fraction. The default \code{0.05} allows errors below five percent.}

\item{target_var_error}{Positive relative error limit for the variance,
also a fraction. \code{NULL} sets it to twice \code{target_error}.}

\item{J_min, J_max}{First sample size and upper limit, integers satisfying
\eqn{1 \le J_{\min} \le J_{\max} \le 500}{1 <= J_min <= J_max <= 500}.}

\item{step}{Positive integer increment in sample size.}

\item{M}{Gauss-Laguerre order for the integrated moments, from 1 to 512.}

\item{M_verify}{Optional second order from \code{max(2*M, M+40)} to 512.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances for
comparing quadrature results.}

\item{strict}{If \code{TRUE}, supply \code{M_verify}. The function stops if the
integrated moments fail verification at any sample size examined.}
}
\value{
The first integer tested that meets both targets, or \code{NA_integer_}
if none does. The \code{"threshold_metadata"} attribute records the results
in \code{scan}. The conclusion is provisional unless the integrated moments
passed verification at every sample size examined.
}
\description{
Hold the Gamma prior fixed and compare the A1 mean and variance of
\eqn{K_J} with the corresponding integrated moments. The search uses
\eqn{c_J = \log J}{c_J = log J} at each sample size.
}
\details{
The search examines \code{seq(J_min, J_max, by = step)} in order. It divides
the percentage errors from \code{\link[=a1_moment_error]{a1_moment_error()}} by 100 and stops when both
fractions are strictly below their limits. The stored errors remain in
percent. The result makes no claim about skipped or larger sample sizes.
If no size examined meets both targets, consider refining the fit with A2.
}
\examples{
\dontrun{
# Both searches are provisional without a second quadrature order.
x <- DPprior:::find_a1_threshold_J(a = 1, b = 2)
as.integer(x)
attr(x, "threshold_metadata")$status
as.integer(DPprior:::find_a1_threshold_J(a = 2, b = 1))
}
}
\seealso{
\code{\link[=a1_moment_error]{a1_moment_error()}}, \code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}}
}
\keyword{internal}
