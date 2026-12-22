% Please edit documentation in R/11_a2_newton.R
\name{verify_a2_moment_matching}
\alias{verify_a2_moment_matching}
\title{Check an A2-MN fit against both target moments}
\usage{
verify_a2_moment_matching(J, mu_K, var_K, tol = 1e-06, verbose = TRUE)
}
\arguments{
\item{J}{Number of units, an integer from 3 to 500.}

\item{mu_K}{Target mean strictly between 1 and \code{J}.}

\item{var_K}{Target variance in the range given by \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.}

\item{tol}{Absolute tolerance for each moment (default \code{1e-6}).
This controls the comparison after fitting.}

\item{verbose}{If \code{TRUE}, print the moment errors and how fitting stopped.}
}
\value{
A logical value, returned invisibly. For \code{TRUE}, the fit must
have recorded status \code{"converged"} or \code{"boundary"}, both \code{usable} and
\code{verified} must be true, and both absolute errors must be below \code{tol}.
Invalid targets or a missing parameter pair can raise an error.
}
\description{
Fit the Gamma parameters with \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}} and compare
the reported mean and variance of the cluster count with the
targets at the specified number of units.
}
\examples{
\dontrun{
DPprior:::verify_a2_moment_matching(J = 50, mu_K = 5, var_K = 8)
}
}
\keyword{internal}
