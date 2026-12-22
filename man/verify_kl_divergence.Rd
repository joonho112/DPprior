% Please edit documentation in R/12_a2_kl.R
\name{verify_kl_divergence}
\alias{verify_kl_divergence}
\title{Check KL divergence for two discrete examples}
\usage{
verify_kl_divergence(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE} (the default), print each comparison.}
}
\value{
Invisibly, \code{TRUE} if all four checks pass and \code{FALSE} otherwise.
}
\description{
Compare a three-point distribution with itself and with a second
distribution. Check that the first divergence is below \code{1e-10} in
absolute value and the second is nonnegative.
}
\details{
For 50 units, use the count distribution under a Gamma prior with
shape 2 and rate 1 as the target. Check that the divergence from
this target is below \code{1e-10} for the same prior and positive for
shape 3 and rate 0.8.
}
\examples{
\dontrun{
DPprior:::verify_kl_divergence()
}
}
\keyword{internal}
