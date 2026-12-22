% Please edit documentation in R/13_error_bounds.R
\name{expected_tv_bound}
\alias{expected_tv_bound}
\title{Average the conditional A1 bound over the Gamma prior}
\usage{
expected_tv_bound(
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
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive finite Gamma shape and rate, respectively.}

\item{cJ}{A finite nonnegative multiplier, by default \code{log(J)}.}

\item{M}{Gauss-Laguerre order for a separate check, from 1 to 512.}

\item{M_verify}{Optional second order from \code{max(2*M, M+40)} to 512.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances for
comparing results. Both checks use these tolerances.}

\item{strict}{If \code{TRUE}, supply \code{M_verify}. Disagreement between adaptive
integrals raises a \code{dpprior_tv_bound_convergence_error}.}
}
\value{
A numerical upper bound in \verb{[0, 1]}. The \code{"tv_bound_metadata"}
attribute gives the two adaptive estimates, error and tail allowances,
their comparison, the source of the inequality and the separate
Gauss-Laguerre results in \code{quadrature_audit}.
}
\description{
Mix the exact and approximate laws of \eqn{S_J = K_J - 1} over the same
Gamma distribution for \eqn{\alpha}{alpha}. The average conditional bound then
bounds the marginal total variation distance (Lee, online supplement,
equation D.4).
}
\details{
Let \eqn{P} be the marginal law of the shifted count and \eqn{Q} the
mixture of Poisson laws with means \eqn{\alpha c_J}{alpha c_J}. For positive
\eqn{c_J}, \eqn{Q} is negative binomial. With \eqn{B(\alpha)}{B(alpha)} the
conditional bound capped at one,
\deqn{d_{\mathrm{TV}}(P,Q) \le E_{\alpha \sim \mathrm{Gamma}(a,b)}[B(\alpha)].}{d_TV(P,Q) <= E[B(alpha)] for alpha drawn from Gamma(a,b).}

Adaptive integration on the log concentration scale covers a central
interval of the Gamma prior. The function adds the estimated absolute
integration error and an allowance for all omitted probability, then
caps the result at one. The lower tail can be substantial if the lower
quantile rounds to zero. The two tail allowances are reported separately.

A second integration uses tighter tolerances. The status is \code{"converged"}
if the two bounds differ by at most \code{abs_tol} plus \code{rel_tol} times the
larger bound. Otherwise the status is \code{"approximate"}. The first bound
is returned in either case when \code{strict = FALSE}.

The Gauss-Laguerre check requires both orders to agree with each other
and with the verified, tighter integral, allowing for its uncertainty
within the same tolerance. This check does not determine the status of
the adaptive result.
}
\examples{
\dontrun{
# The two adaptive integrations can disagree for this prior.
z <- DPprior:::expected_tv_bound(J = 100, a = 1, b = 1)
as.numeric(z)
attr(z, "tv_bound_metadata")$status
}
}
\seealso{
\code{\link[=compute_total_tv_bound]{compute_total_tv_bound()}}, \code{\link[=integrate_gamma]{integrate_gamma()}}
}
\keyword{internal}
