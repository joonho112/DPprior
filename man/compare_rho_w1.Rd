% Please edit documentation in R/09_weights_rho.R
\name{compare_rho_w1}
\alias{compare_rho_w1}
\title{Compare the probability of sharing a cluster with a size-biased weight}
\usage{
compare_rho_w1(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior on concentration.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80.}
}
\value{
A list with \code{mean_rho}, \code{mean_w1}, \code{var_rho} and \code{var_w1}.
The entry \code{mean_equal} is \code{TRUE} if the absolute difference in
means is less than \code{1e-10}. The entry \code{var_ratio} gives \code{var_rho}
divided by \code{var_w1}.
}
\description{
Compare the prior moments of \eqn{\rho}{rho}, the probability that two
independent draws share a cluster given the weights, and \eqn{w_1},
the weight of a random unit's component. Both calculations use
the same Gamma prior on the concentration.
}
\details{
Both conditional means equal \eqn{1/(1+\alpha)}{1/(1+alpha)}. The conditional
variance of the size-biased weight is
\eqn{\alpha/\{(1+\alpha)^2(2+\alpha)\}}{alpha / ((1+alpha)^2 * (2+alpha))}. The conditional variance
of \eqn{\rho}{rho} is
\eqn{2\alpha/\{(1+\alpha)^2(2+\alpha)(3+\alpha)\}}{2*alpha / ((1+alpha)^2 * (2+alpha) * (3+alpha))}. Their
ratio, taking the variance of \eqn{\rho}{rho} as the numerator, is
\eqn{2/(3+\alpha)}{2/(3+alpha)}. Averaging over \eqn{\alpha}{alpha} and
adding the same variance of the conditional mean to each gives
a smaller marginal variance for \eqn{\rho}{rho}.
}
\examples{
\dontrun{
DPprior:::compare_rho_w1(a = 2, b = 1)
DPprior:::compare_rho_w1(a = 1.6, b = 1.22)
}
}
\keyword{internal}
