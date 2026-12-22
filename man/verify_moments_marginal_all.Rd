% Please edit documentation in R/05_moments_marginal.R
\name{verify_moments_marginal_all}
\alias{verify_moments_marginal_all}
\title{Run five checks of the marginal count moments}
\usage{
verify_moments_marginal_all(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print the calculations. The output also compares A1
with the integrated moments and shows successive quadrature orders.}
}
\value{
Invisibly, \code{TRUE} if the five cases pass and \code{FALSE} otherwise.
The additional printed comparisons do not affect the return value.
}
\description{
Apply \code{verify_marginal_moments()} to five choices of sample size,
Gamma shape and rate.
}
\examples{
\dontrun{
DPprior:::verify_moments_marginal_all()
}
}
\keyword{internal}
