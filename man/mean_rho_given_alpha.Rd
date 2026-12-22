% Please edit documentation in R/09_weights_rho.R
\name{mean_rho_given_alpha}
\alias{mean_rho_given_alpha}
\title{Probability that two units share a cluster at a fixed concentration}
\usage{
mean_rho_given_alpha(alpha)
}
\arguments{
\item{alpha}{One or more finite, positive concentration parameters.}
}
\value{
A numeric vector with one mean \eqn{1/(1+\alpha)}{1/(1+alpha)} for each
value of \code{alpha}.
}
\description{
Given population weights \eqn{w_h}, two independently drawn units
belong to the same cluster with probability
\eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2}. Average this probability over
the Dirichlet process weights at a fixed concentration.
}
\details{
For fixed weights, the probability that the second unit joins the
first is the weight of the first unit's component. This size-biased
weight has a \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)} distribution. Its mean
therefore equals the mean of \eqn{\rho}{rho}.

The probability approaches one as \eqn{\alpha}{alpha} approaches zero from
above and approaches zero as \eqn{\alpha}{alpha} increases without bound.
At \code{alpha = 1} the probability is one half.
}
\examples{
mean_rho_given_alpha(c(0.5, 1, 2, 5, 10))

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
\code{\link[=var_rho]{var_rho()}},
\code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}}
}
\concept{co_clustering}
\concept{functions for co-clustering}
