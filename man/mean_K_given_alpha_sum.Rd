% Please edit documentation in R/03_moments_conditional.R
\name{mean_K_given_alpha_sum}
\alias{mean_K_given_alpha_sum}
\title{Direct sum for the conditional mean of the cluster count}
\usage{
mean_K_given_alpha_sum(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{Use one finite, positive concentration per call.}
}
\value{
A single sum, \eqn{\sum_{r=0}^{J-1}\alpha/(\alpha+r)}{sum(r=0,...,J-1) alpha/(alpha+r)}.
}
\description{
Compute the mean from the individual terms to compare with
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}}. The first denominator can lose precision for small \code{alpha}.
}
\keyword{internal}
