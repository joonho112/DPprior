% Please edit documentation in R/09_weights_rho.R
\name{mean_rho}
\alias{mean_rho}
\title{Prior probability that two units share a cluster}
\usage{
mean_rho(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80.}
}
\value{
One probability. The function raises an error if it cannot
verify the numerical calculation independently.
}
\description{
Average the probability that two independent draws from the same
population share a cluster, first over the Dirichlet process weights
and then over the Gamma prior on the concentration \eqn{\alpha}{alpha}.
}
\details{
Given the population weights, the probability is
\eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2}. Its conditional mean given
\eqn{\alpha}{alpha} is \eqn{1/(1+\alpha)}{1/(1+alpha)}. The marginal mean averages
this expression over the prior. Fixing \code{alpha} at \code{a / b} generally
gives a different answer.

The size-biased weight of a random unit's component has the same
mean as \eqn{\rho}{rho}, though the two distributions differ. Whether
the probability is plausible depends on the units being clustered.

The function checks the quadrature result using the Gamma Laplace
transform. If these calculations disagree, the Laplace integral
can replace the quadrature result after a separate check by
integration over \eqn{\log\alpha}{log(alpha)}.
}
\examples{
# Compare a random concentration with one fixed at its prior mean.
c(mixed = mean_rho(a = 2, b = 1), fixed = mean_rho_given_alpha(2))
mean_w1(a = 2, b = 1)

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=mean_w1]{mean_w1()}}

Other functions for co-clustering:
\code{\link[=cv_rho]{cv_rho()}},
\code{\link[=mean_rho_given_alpha]{mean_rho_given_alpha()}},
\code{\link[=var_rho]{var_rho()}},
\code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}}
}
\concept{co_clustering}
\concept{functions for co-clustering}
