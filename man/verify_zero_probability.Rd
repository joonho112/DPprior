% Please edit documentation in R/04_pmf_conditional.R
\name{verify_zero_probability}
\alias{verify_zero_probability}
\title{Check the probability assigned to zero occupied clusters}
\usage{
verify_zero_probability(J, alpha, logS, tol = 1e-15, verbose = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}

\item{logS}{The matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J} or a
larger number of units.}

\item{tol}{Tolerance for the first entry. The default is \code{1e-15}.}

\item{verbose}{If \code{TRUE} (the default), print the entry and result.}
}
\value{
A logical value, invisibly. The check returns \code{TRUE} when
the first probability is strictly less than \code{tol}.
}
\description{
With at least one unit, the count cannot be zero. Check the first
entry in the conditional probability vector, which represents this
impossible count.
}
\keyword{internal}
