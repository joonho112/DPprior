% Please edit documentation in R/05_moments_marginal.R
\name{verify_marginal_moments}
\alias{verify_marginal_moments}
\title{Check the range and decomposition of the count moments}
\usage{
verify_marginal_moments(J, a, b, verbose = TRUE)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{verbose}{If \code{TRUE}, print the calculations.}
}
\value{
Invisibly, \code{TRUE} if all four checks pass and \code{FALSE} otherwise.
These checks do not compare quadrature orders.
}
\description{
At a single order of 100 nodes, check the mean against the count
range, the variance and its components for nonnegativity, and the
coefficient of variation for a finite, nonnegative value. The
variance components must sum to the variance within \code{1e-10}.
}
\examples{
\dontrun{
DPprior:::verify_marginal_moments(50, 2, 1)
}
}
\keyword{internal}
