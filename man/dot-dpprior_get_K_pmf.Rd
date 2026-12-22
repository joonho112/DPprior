% Please edit documentation in R/18_visualization.R
\name{.dpprior_get_K_pmf}
\alias{.dpprior_get_K_pmf}
\title{Obtain the cluster count probabilities used in a plot}
\usage{
.dpprior_get_K_pmf(J, a, b, M = NULL)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{a}{Positive, finite Gamma shape.}

\item{b}{Positive, finite Gamma rate.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default \code{NULL} uses the package setting of 80.}
}
\value{
A list with counts \code{k} from 1 to \code{J} and matching probabilities
\code{pmf}. The first entry is the probability of one cluster. Check
\code{method}, \code{status}, \code{verified} and \code{verification} for this calculation.
The field \code{provenance} records which methods supplied and checked
the probabilities. If the distribution cannot be computed, the
function stops without substituting another distribution.
}
\description{
Compute the count distribution under a Gamma prior on concentration
using the same calculation as the count diagnostics.
}
\keyword{internal}
