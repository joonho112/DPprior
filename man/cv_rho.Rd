% Please edit documentation in R/09_weights_rho.R
\name{cv_rho}
\alias{cv_rho}
\title{Coefficient of variation of the probability of sharing a cluster}
\usage{
cv_rho(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior on the concentration.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80.}
}
\value{
One ratio, \eqn{\sqrt{\mathrm{Var}(\rho)}/E(\rho)}{sqrt(Var(rho))/E(rho)}.
The function raises an error if it cannot verify the moments.
}
\description{
For given population weights, \eqn{\rho}{rho} is the probability that
two independent draws share a cluster. Divide its prior standard
deviation by its prior mean, allowing both the weights and the
Dirichlet process concentration to vary.
}
\examples{
cv_rho(a = 2, b = 1)
sqrt(var_rho(2, 1)) / mean_rho(2, 1)

}
\seealso{
Other functions for co-clustering:
\code{\link[=mean_rho]{mean_rho()}},
\code{\link[=mean_rho_given_alpha]{mean_rho_given_alpha()}},
\code{\link[=var_rho]{var_rho()}},
\code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}}
}
\concept{co_clustering}
\concept{functions for co-clustering}
