% Please edit documentation in R/08_weights_w1.R
\name{cdf_w1}
\alias{cdf_w1}
\title{Distribution function of the first size-biased weight}
\usage{
cdf_w1(x, a, b)
}
\arguments{
\item{x}{Numeric vector of weight cutoffs.}

\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter \eqn{\alpha}{alpha}.}
}
\value{
A numeric vector of the same length as \code{x}. The probability
is zero at and below zero and one at and above one. Missing
cutoffs give \code{NA}.
}
\description{
Find the prior probability that a randomly drawn unit belongs to
a component with population weight at most \code{x}.
}
\details{
Given the population weights, a random unit belongs to each component
with probability equal to that component's weight. The weight of its
component, \eqn{W_{\mathrm{SB}}}{W_SB}, has the same distribution as the
first stick-breaking weight in size-biased (GEM) order. The component
need not be the largest. Its population weight can also differ from
its observed share in a finite sample (Lee, in press, supplement E).

Given \eqn{\alpha}{alpha}, the first weight has a
\eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)} distribution. Averaging over the
Gamma prior gives, for \eqn{0 < x < 1},
\deqn{F(x) = 1 - \left(\frac{b}{b-\log(1-x)}\right)^a.}{F(x) = 1 - (b/(b-log(1-x)))^a.}
The calculation uses \code{log1p} and \code{expm1} to retain precision near zero.
}
\examples{
cdf_w1(c(0.3, 0.5, 0.9), a = 2, b = 1)
cdf_w1(c(0.3, 0.5, 0.9), a = 1.6, b = 1.22)

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.

Vicentini, C. and Jermyn, I. H. (2025). Prior selection for the precision
parameter of Dirichlet process mixtures.
\href{https://arxiv.org/abs/2502.00864}{Preprint, arXiv:2502.00864}.
}
\seealso{
\code{\link[=quantile_w1]{quantile_w1()}}, \code{\link[=density_w1]{density_w1()}}, \code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}} for the largest population weight.

Other functions for component weights:
\code{\link[=density_w1]{density_w1()}},
\code{\link[=mean_w1]{mean_w1()}},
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
