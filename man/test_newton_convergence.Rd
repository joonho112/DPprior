% Please edit documentation in R/07_jacobian.R
\name{test_newton_convergence}
\alias{test_newton_convergence}
\title{Try Newton updates on the Gamma shape and rate}
\usage{
test_newton_convergence(
  J,
  mu_target,
  var_target,
  a0 = 2,
  b0 = 1,
  max_iter = 15L,
  tol = 1e-08,
  verbose = TRUE
)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{mu_target}{Target mean of the occupied cluster count.}

\item{var_target}{Target variance of the count.}

\item{a0}{Initial Gamma shape (default 2).}

\item{b0}{Initial Gamma rate (default 1).}

\item{max_iter}{Last iteration to check (default 15), counting the
starting values as iteration zero.}

\item{tol}{Tolerance for the Euclidean norm of the two moment
residuals (default \code{1e-8}).}

\item{verbose}{If \code{TRUE}, print the iterates.}
}
\value{
\code{TRUE} if the norm falls below \code{tol}. A failed linear solve
or exhausting the iterations returns \code{FALSE}.
}
\description{
Use \code{\link[=moments_with_jacobian]{moments_with_jacobian()}} with \code{M = 200} to compute each
residual and update the parameters on their original scale.
The step is halved to seek a shape above 0.1 and a rate above
0.01. This test uses only the residual norm to declare convergence.
For a fitted prior and its numerical checks, use \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.
}
\keyword{internal}
