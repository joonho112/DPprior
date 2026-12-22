% Please edit documentation in R/09_weights_rho.R
\name{verify_w1_rho_identity}
\alias{verify_w1_rho_identity}
\title{Check the mean identity for a size-biased weight and the pair probability}
\usage{
verify_w1_rho_identity(a, b, tol = 1e-10, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior on concentration.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{tol}{Absolute tolerance for the means. The default is \code{1e-10}.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80.}
}
\value{
One logical value. It is \code{TRUE} when the values returned by
\code{\link[=mean_w1]{mean_w1()}} and \code{\link[=mean_rho]{mean_rho()}} differ by less than \code{tol}. Both use
the same numerical calculation for the mean.
}
\description{
The weight of a random unit's component and the probability
\eqn{\rho}{rho} that two independent draws share a cluster both have
conditional mean \eqn{1/(1+\alpha)}{1/(1+alpha)}. Averaging over the same Gamma
prior preserves this equality.
}
\examples{
\dontrun{
DPprior:::verify_w1_rho_identity(2, 1)
DPprior:::verify_w1_rho_identity(1.6, 1.22)
}
}
\keyword{internal}
