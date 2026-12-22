% Please edit documentation in R/12_a2_kl.R
\name{.a2_kl_normalize_pmf}
\alias{.a2_kl_normalize_pmf}
\title{Check target probabilities for the occupied cluster count}
\usage{
.a2_kl_normalize_pmf(target_pmf, J)
}
\arguments{
\item{target_pmf}{A numeric vector of length \code{J} or \code{J + 1}, in
increasing order of count. The entries must be finite, nonnegative
and sum to one within \code{1e-10}.}

\item{J}{Number of units, already checked by the caller.}
}
\value{
An unnamed numeric vector of length \code{J}. Entry \code{k} gives
the probability of \code{k} clusters. The function leaves these
probabilities unchanged. Divide relative weights by their sum
before calling it.
}
\description{
The count ranges from 1 through \code{J}. If the first entry represents
count zero, check that it is exactly zero and drop it.
}
\keyword{internal}
