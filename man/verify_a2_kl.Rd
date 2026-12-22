% Please edit documentation in R/12_a2_kl.R
\name{verify_a2_kl}
\alias{verify_a2_kl}
\title{Check A2-KL fits and rejection of an infeasible variance}
\usage{
verify_a2_kl(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE} (the default), print each check.}
}
\value{
Invisibly, \code{TRUE} if all seven checks pass and \code{FALSE}
otherwise. An unexpected error during fitting stops the checks.
}
\description{
For 50 units, fit a target constructed from mean 5 and variance 8
and a binomial distribution conditioned on a positive count. Check
the fit status, verification and usability for the first target,
and verification and usability for the second.
}
\details{
For the first fit the checks require KL divergence below 0.1 and
absolute errors below 0.5 and 2 in the requested mean and variance.
For the second fit the divergence must be below 0.5. These cutoffs
apply to the examples here. See \code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}} for the tolerances
used in fitting.

With 30 units and a mean of 3, the variance at fixed concentration
is about 1.694. Test 5 passes when a requested variance of 1.5
raises \code{dpprior_infeasible_error} with code \code{"variance_below_floor"}
and both \code{verified} and \code{usable} false. Test 6 checks that a variance
of 1.7 gives a verified, usable fit with finite KL divergence.
Test 7 allows one iteration of the first optimizer for a variance
of 3.5. It checks the fit and whether the two records of fallback
use agree. Either optimizer may supply the result.
}
\examples{
\dontrun{
DPprior:::verify_a2_kl()
}
}
\keyword{internal}
