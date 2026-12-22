% Please edit documentation in R/05_moments_marginal.R
\name{variance_inflation_ratio}
\alias{variance_inflation_ratio}
\title{Variance-to-mean ratio of the marginal cluster count}
\usage{
variance_inflation_ratio(J, a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{M}{Number of quadrature nodes, by default 80.}
}
\value{
The variance divided by the mean from a single call to
\code{\link[=exact_K_moments]{exact_K_moments()}} at order \code{M}.
}
\description{
Compare the variance with the mean of the number of occupied clusters.
The ratio for a Poisson variable is one. Mixing over concentration
can give a ratio above or below one. A ratio near one alone says
little about the accuracy of a Poisson approximation.
}
\examples{
\dontrun{
# Both priors have mean concentration 2.
DPprior:::variance_inflation_ratio(50, 1.5, 0.75)
DPprior:::variance_inflation_ratio(50, 20, 10)
}
}
\keyword{internal}
