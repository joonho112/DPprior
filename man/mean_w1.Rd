% Please edit documentation in R/08_weights_w1.R
\name{mean_w1}
\alias{mean_w1}
\title{Mean of the first size-biased weight}
\usage{
mean_w1(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter \eqn{\alpha}{alpha}.}

\item{M}{Number of quadrature nodes, an integer from 1 to 512
(default 80).}
}
\value{
The prior mean as a single number. If the checks cannot
establish agreement, the function raises a numerical error.
}
\description{
Calculate the expected population weight of the component containing
a randomly drawn unit. This also gives the prior probability that
two independent draws from the same population share a component.
}
\details{
The first size-biased weight has conditional mean \eqn{1/(1+\alpha)}{1/(1+alpha)}.
Given the population weights \eqn{w_h}, the probability of drawing
two units from the same component is \eqn{\rho = \sum_h w_h^2}{rho = sum over h of w_h^2}.
Averaging over the prior gives
\deqn{E[W_{\mathrm{SB}}] = E[1/(1+\alpha)] = E[\rho].}{E[W_SB] = E[1/(1+alpha)] = E[rho].}

The function checks Gauss-Laguerre quadrature against an integral
based on the Gamma Laplace transform. A replacement value must also
agree with a separate integral on the log concentration scale.
}
\examples{
mean_w1(a = 2, b = 1)       # About 0.404
mean_w1(a = 1.6, b = 1.22)  # About 0.508

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=mean_rho]{mean_rho()}}

Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
\code{\link[=density_w1]{density_w1()}},
\code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}},
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}},
\code{\link[=quantile_w1]{quantile_w1()}},
\code{\link[=summary_w1]{summary_w1()}},
\code{\link[=var_w1]{var_w1()}},
\code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
}
\concept{functions for component weights}
\concept{weights_w1}
