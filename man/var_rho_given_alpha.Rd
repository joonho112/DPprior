% Please edit documentation in R/09_weights_rho.R
\name{var_rho_given_alpha}
\alias{var_rho_given_alpha}
\title{Variation in the probability of sharing a cluster at fixed concentration}
\usage{
var_rho_given_alpha(alpha)
}
\arguments{
\item{alpha}{One or more finite, positive concentration parameters.}
}
\value{
A numeric vector with one conditional variance for each
value of \code{alpha}.
}
\description{
For given weights, \eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2} is the
probability that two independent draws share a cluster. Compute
how much this probability varies across draws of the weights at
the same Dirichlet process concentration.
}
\details{
The first stick has weight \eqn{V} with distribution
\eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}. The remaining weights, rescaled to
sum to one, give an independent copy \eqn{\rho'}{rho'} of \eqn{\rho}{rho}.
Thus \eqn{\rho=V^2+(1-V)^2\rho'}{rho = V^2 + (1-V)^2 * rho'}. Squaring and taking expectations
gives
\deqn{E(\rho^2\mid\alpha)=
\frac{\alpha+6}{(\alpha+1)(\alpha+2)(\alpha+3)}.}{E(rho^2 | alpha) = (alpha+6) / ((alpha+1)*(alpha+2)*(alpha+3)).}
Subtracting the square of the mean \eqn{1/(1+\alpha)}{1/(1+alpha)} gives
\deqn{\mathrm{Var}(\rho\mid\alpha)=
\frac{2\alpha}{(1+\alpha)^2(2+\alpha)(3+\alpha)}.}{Var(rho | alpha) = 2*alpha / ((1+alpha)^2*(2+alpha)*(3+alpha)).}
The variance approaches zero as \eqn{\alpha}{alpha} approaches zero from
above or increases without bound. It reaches its maximum between
these limits.
}
\examples{
# Variation in the probability and variation in a single pair's outcome.
p <- mean_rho_given_alpha(1)
c(probability = var_rho_given_alpha(1), indicator = p * (1 - p))

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
Other functions for co-clustering:
\code{\link[=cv_rho]{cv_rho()}},
\code{\link[=mean_rho]{mean_rho()}},
\code{\link[=mean_rho_given_alpha]{mean_rho_given_alpha()}},
\code{\link[=var_rho]{var_rho()}}
}
\concept{co_clustering}
\concept{functions for co-clustering}
