% Please edit documentation in R/13_error_bounds.R
\name{poisson_kl_divergence}
\alias{poisson_kl_divergence}
\title{Kullback-Leibler divergence from one Poisson law to another}
\usage{
poisson_kl_divergence(lambda, lambda_prime)
}
\arguments{
\item{lambda}{One or more nonnegative finite means for the first law.}

\item{lambda_prime}{Nonnegative means for the second law. \code{Inf} denotes
the limit as the second mean increases without bound.}
}
\value{
A numeric vector of divergences in nats. Supply vectors of the
same length or a single value for either argument.
}
\description{
For positive finite means, the divergence from the first distribution
to the second is
\deqn{D(\mathrm{Poisson}(\lambda) \,\Vert\, \mathrm{Poisson}(\lambda')) =
  \lambda \log(\lambda/\lambda') + \lambda' - \lambda.}{D(Pois(lambda) || Pois(lambda')) = lambda * log(lambda/lambda') + lambda' - lambda.}
}
\details{
If the first mean is zero, the divergence equals the second mean. It
is infinite if the first mean is positive and the second zero, or
if the second mean is infinite. A series expansion avoids subtracting
nearly equal terms when the means are close.
}
\keyword{internal}
