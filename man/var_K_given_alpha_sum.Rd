% Please edit documentation in R/03_moments_conditional.R
\name{var_K_given_alpha_sum}
\alias{var_K_given_alpha_sum}
\title{Direct sum for the conditional variance of the cluster count}
\usage{
var_K_given_alpha_sum(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{Use one finite, positive concentration per call.}
}
\value{
A single sum, \eqn{\sum_{r=0}^{J-1}\alpha r/(\alpha+r)^2}{sum(r=0,...,J-1) alpha*r/(alpha+r)^2}.
}
\description{
Compute the variance from the individual terms to compare with
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}. Squaring the denominator can overflow for large \code{alpha}.
}
\keyword{internal}
