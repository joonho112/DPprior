% Please edit documentation in R/04_pmf_conditional.R
\name{verify_pmf_normalization}
\alias{verify_pmf_normalization}
\title{Check the sum of the conditional cluster count probabilities}
\usage{
verify_pmf_normalization(J, alpha, logS, tol = 1e-10, verbose = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}

\item{logS}{The matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J} or a
larger number of units.}

\item{tol}{Absolute tolerance for the sum. The default is \code{1e-10}.}

\item{verbose}{If \code{TRUE} (the default), print the sum and result.}
}
\value{
A logical value, invisibly. The check returns \code{TRUE} if the
absolute difference between the sum and one is less than \code{tol}.
}
\description{
Sum the probabilities returned by \code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}} after its
final normalization on the probability scale.
}
\keyword{internal}
