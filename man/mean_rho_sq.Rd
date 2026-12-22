% Please edit documentation in R/09_weights_rho.R
\name{mean_rho_sq}
\alias{mean_rho_sq}
\title{Prior second moment of the probability of sharing a cluster}
\usage{
mean_rho_sq(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior on concentration.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80.}
}
\value{
One second moment, \eqn{E(\rho^2)}{E(rho^2)}. The calculation adds
the prior variance to the square of the prior mean. It raises an
error if either moment cannot be verified.
}
\description{
Average the squared probability \eqn{\rho^2}{rho^2} over the Dirichlet
process weights and the Gamma prior on the concentration. For
given weights, \eqn{\rho}{rho} is the probability that two independent
draws share a cluster.
}
\keyword{internal}
