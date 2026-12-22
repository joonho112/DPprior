% Please edit documentation in R/13_error_bounds.R
\name{a1_moment_error}
\alias{a1_moment_error}
\title{Measure the errors in the A1 mean and variance}
\usage{
a1_moment_error(
  J,
  a,
  b,
  cJ = log(J),
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{a, b}{Positive shape and rate of the Gamma prior on the
concentration parameter.}

\item{cJ}{Nonnegative scale in the approximate mean for one fewer
than the cluster count. The default is \code{log(J)}.}

\item{M}{Number of quadrature nodes, from 1 to 512. The default is 80.}

\item{M_verify}{Optional second order for \code{\link[=exact_K_moments]{exact_K_moments()}}.
Use at least \code{max(2 * M, M + 40)} and at most 512. Omitting it
leaves the numerical moments unchecked.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for comparing the numerical moments.}

\item{strict}{If \code{TRUE}, require successful verification.}
}
\value{
A list with the numerically integrated \code{exact_mean} and
\code{exact_var}, the corresponding \code{a1_mean} and \code{a1_var}, and absolute
errors \code{error_mean_abs} and \code{error_var_abs}. The fields ending in
\verb{_rel} give absolute errors as percentages of the integrated moments.
If the variance is at most machine precision, its percentage error
is zero for a discrepancy within machine precision and \code{Inf}
otherwise. Check the \code{"a1_error_metadata"} attribute for the status
of the integration.
}
\description{
For a given Gamma prior, compare the moments of the A1 approximation
with the moments of the cluster count at the specified sample size.
}
\details{
Under A1, \eqn{K_J-1} has a negative binomial distribution with size
\eqn{a} and probability \eqn{b/(b+c_J)}. Adding one gives a mean of
\eqn{1 + a c_J/b} and leaves the variance at
\eqn{a c_J(b+c_J)/b^2}. The comparison holds \code{a} and \code{b} fixed even
when \code{J} changes.
}
\examples{
sapply(c(25, 50, 100, 200), function(J) {
  err <- a1_moment_error(J, a = 2, b = 1, M_verify = 160, strict = TRUE)
  c(mean_pct = err$error_mean_rel, variance_pct = err$error_var_rel)
})

}
\seealso{
\code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}}, \code{\link[=DPprior_a1]{DPprior_a1()}}
}
