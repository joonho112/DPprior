% Please edit documentation in R/09_weights_rho.R
\name{mean_rho_sq_given_alpha}
\alias{mean_rho_sq_given_alpha}
\title{Second moment of the probability of sharing a cluster at fixed concentration}
\usage{
mean_rho_sq_given_alpha(alpha)
}
\arguments{
\item{alpha}{One or more finite, positive concentrations.}
}
\value{
A numeric vector with one second moment per concentration,
\eqn{E(\rho^2\mid\alpha)=(\alpha+6)/\{(\alpha+1)(\alpha+2)(\alpha+3)\}}{E(rho^2 | alpha) = (alpha+6) / ((alpha+1)*(alpha+2)*(alpha+3))}.
Subtracting the squared conditional mean gives the variance.
}
\description{
For given population weights, \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2} is the
probability that two independent draws share a cluster. Average
its square over the weights at each fixed concentration.
}
\details{
The calculation uses ratios to avoid a large denominator. For
the variance itself, \code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}} avoids the loss of
precision that can arise from subtracting nearly equal moments.
}
\keyword{internal}
