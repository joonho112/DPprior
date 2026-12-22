% Please edit documentation in R/09_weights_rho.R
\name{var_rho}
\alias{var_rho}
\title{Prior variance of the probability of sharing a cluster}
\usage{
var_rho(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior on the concentration.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80.}
}
\value{
One variance. The function raises an error if it cannot
verify the numerical calculation independently.
}
\description{
Compute the variance of \eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2} across
draws of the Dirichlet process weights and their concentration.
For given weights, \eqn{\rho}{rho} is the probability that two independent
draws belong to the same cluster.
}
\details{
The law of total variance gives
\deqn{\mathrm{Var}(\rho)=E\{\mathrm{Var}(\rho\mid\alpha)\}
+\mathrm{Var}\{E(\rho\mid\alpha)\}.}{Var(rho) = E[Var(rho | alpha)] + Var[E(rho | alpha)].}
The first term averages \code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}} over the Gamma
prior. The second measures how much the conditional mean
\eqn{1/(1+\alpha)}{1/(1+alpha)} varies under that prior.

The size-biased weight of a random unit's component has the same
conditional mean as \eqn{\rho}{rho} but a different conditional variance.
The marginal variances therefore differ as well.
}
\examples{
c(pair_probability = var_rho(a = 2, b = 1),
  size_biased_weight = var_w1(a = 2, b = 1))

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=var_w1]{var_w1()}}

Other functions for co-clustering:
\code{\link[=cv_rho]{cv_rho()}},
\code{\link[=mean_rho]{mean_rho()}},
\code{\link[=mean_rho_given_alpha]{mean_rho_given_alpha()}},
\code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}}
}
\concept{co_clustering}
\concept{functions for co-clustering}
