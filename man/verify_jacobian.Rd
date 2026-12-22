% Please edit documentation in R/07_jacobian.R
\name{verify_jacobian}
\alias{verify_jacobian}
\title{Compare derivatives of cluster count moments with finite differences}
\usage{
verify_jacobian(
  J,
  a,
  b,
  eps = 1e-06,
  M = .QUAD_NODES_VERIFICATION,
  verbose = TRUE,
  abs_tol = .JACOBIAN_DERIV_ABS_TOL,
  rel_tol = .JACOBIAN_DERIV_REL_TOL
)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive, finite Gamma shape and rate, respectively.}

\item{eps}{Positive step multiplier for finite differences (default
\code{1e-6}). For parameter \code{p} the step is \code{min(p / 4, eps * max(1, p))}.}

\item{M}{Initial quadrature order for the moments, an integer from
10 to 512 (default 200). Full verification requires \code{M <= 256}.}

\item{verbose}{If \code{TRUE} (the default), print the comparison.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for this comparison, by default \code{5e-5} and \code{2e-3}. At least one
must be positive. These do not change the separate checks in
\code{\link[=moments_with_jacobian]{moments_with_jacobian()}}.}
}
\value{
A list, returned invisibly.
\itemize{
\item \code{analytic} contains the numerically integrated score derivatives
and \code{numeric} the finite differences. Rows \code{dM1} and \code{dV} refer
to the mean and variance. Columns \code{da} and \code{db} refer to shape
and rate. \code{reference_M} and \code{step} give the order and steps used.
\item \code{abs_error} gives absolute differences. \code{rel_error} divides each
difference by \code{max(abs(y), abs_tol)}. \code{budget_ratio} divides it by
the allowed discrepancy in \code{budget}. For a zero denominator, a
zero difference gives zero and a positive difference gives \code{Inf}.
The maxima are \code{max_abs_error}, \code{max_rel_error}, and \code{max_budget_ratio}.
\item \code{component_status} reports the original derivative checks
(\code{order_refinement}) and the new comparison (\code{finite_difference}).
\code{status} is \code{"converged"} only when both pass. Nonfinite matrices
or discrepancy ratios give \code{"failed"}. Other disagreements or
incomplete checks give \code{"approximate"}. \code{pass} is true only for
\code{"converged"}.
\item \code{conditioning} describes the score Jacobian. For \code{J >= 3} its
status is \code{"unverified"} if either check fails.
}
}
\description{
Compare the Jacobian from \code{\link[=moments_with_jacobian]{moments_with_jacobian()}} with a second
calculation that perturbs the Gamma shape and rate one at a time.
Both matrices give derivatives on the original parameter scale.
}
\details{
The fourth-order, five-point central difference uses one fixed
quadrature order for every perturbation. This is the higher score
order if available, otherwise the first score order. With the defaults
it is 400. The calculation uses the same family of quadrature rules
as the scores. The separate check in \code{\link[=moments_with_jacobian]{moments_with_jacobian()}} uses
independently integrated moments and perturbs the log parameters.

For a finite-difference entry \code{y} in the column for parameter \code{p},
the allowed absolute discrepancy is
\code{abs_tol / max(1, p) + rel_tol * abs(y)}. This enforces agreement
on both the original and log scales. The reported discrepancies
measure agreement between calculations. They provide no bound on
the error in either derivative.
}
\examples{
z <- verify_jacobian(J = 50, a = 2, b = 1, verbose = FALSE)
z$component_status
z$reference_M
c(score = z$analytic["dM1", "da"], finite_diff = z$numeric["dM1", "da"])
z$max_budget_ratio

}
