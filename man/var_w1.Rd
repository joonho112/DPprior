% Please edit documentation in R/08_weights_w1.R
\name{var_w1}
\alias{var_w1}
\title{Variance of the first size-biased weight}
\usage{
var_w1(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter \eqn{\alpha}{alpha}.}

\item{M}{Number of quadrature nodes, an integer from 1 to 512
(default 80).}
}
\value{
The prior variance as a single number. The function checks
the moments as described in \code{\link[=mean_w1]{mean_w1()}} and raises a numerical
error if they cannot be verified.
}
\description{
Calculate the prior variance of the population weight of a randomly
drawn unit's component. The variance includes variation in the
concentration parameter as well as variation at a given concentration.
}
\details{
Given \eqn{\alpha}{alpha}, the weight has a \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}
distribution. Its mean is \eqn{1/(1+\alpha)}{1/(1+alpha)} and its variance is
\eqn{\alpha/[(1+\alpha)^2(2+\alpha)]}{alpha/[(1+alpha)^2(2+alpha)]}. By the law of total variance,
\deqn{\mathrm{Var}(W_{\mathrm{SB}}) =
 E\left[\frac{\alpha}{(1+\alpha)^2(2+\alpha)}\right] +
 \mathrm{Var}\left(\frac{1}{1+\alpha}\right).}{Var(W_SB) = E[alpha/((1+alpha)^2*(2+alpha))] + Var[1/(1+alpha)].}
The weight and the probability of two draws sharing a component
have the same prior mean but can have different variances.
}
\examples{
var_w1(a = 2, b = 1)       # About 0.090
var_w1(a = 1.6, b = 1.22)  # About 0.105

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=var_rho]{var_rho()}}

Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
\code{\link[=density_w1]{density_w1()}},
\code{\link[=mean_w1]{mean_w1()}},
\code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}},
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}},
\code{\link[=quantile_w1]{quantile_w1()}},
\code{\link[=summary_w1]{summary_w1()}},
\code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
}
\concept{functions for component weights}
\concept{weights_w1}
