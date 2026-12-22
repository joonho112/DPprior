% Please edit documentation in R/04_pmf_conditional.R
\name{verify_cdf_properties}
\alias{verify_cdf_properties}
\title{Check consecutive cumulative probabilities and the final value}
\usage{
verify_cdf_properties(J, alpha, logS, tol = 1e-10, verbose = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}

\item{logS}{The matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J} or a
larger number of units.}

\item{tol}{Absolute tolerance for both tests. The default is \code{1e-10}.}

\item{verbose}{If \code{TRUE} (the default), print the smallest increment,
the final probability and both test results.}
}
\value{
A logical value, invisibly. The check returns \code{TRUE} if
every increment is at least \code{-tol} and the final value differs
from one by strictly less than \code{tol}.
}
\description{
Check that the conditional cumulative probabilities for \code{0:J} do
not decrease beyond the tolerance and that the final probability
is close to one. The printed label \code{CDF[J]} refers to the count
\code{J}, stored at position \code{J + 1}.
}
\keyword{internal}
