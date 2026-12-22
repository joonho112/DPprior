% Please edit documentation in R/08_weights_w1.R
\name{quantile_w1}
\alias{quantile_w1}
\title{Quantiles of the first size-biased weight}
\usage{
quantile_w1(u, a, b)
}
\arguments{
\item{u}{One or more finite probabilities from zero to one, inclusive.}

\item{a, b}{Positive, finite Gamma shape and rate, respectively.}
}
\value{
A numeric vector of the same length as \code{u}. The endpoints
zero and one give zero and one, respectively. Probabilities outside
this range raise an error.
}
\description{
Find the population weight below which the component of a randomly
drawn unit falls with probability \code{u}. The calculation averages over
the Gamma prior for the concentration parameter.
}
\details{
Inverting \code{\link[=cdf_w1]{cdf_w1()}} for \eqn{0 < u < 1} gives
\deqn{Q(u) = 1 - \exp\left(b\left[1-(1-u)^{-1/a}\right]\right).}{Q(u) = 1 - exp(b * [1-(1-u)^(-1/a)]).}
The calculation uses logarithms to avoid overflow. At high
probabilities, especially for \code{a < 1}, a quantile can round to one
even when \code{u} is below one.
}
\examples{
p <- c(0.5, 0.9)
q <- quantile_w1(p, a = 2, b = 1)
round(q, 3)                   # 0.339 and 0.885
cdf_w1(q, a = 2, b = 1)      # Recover the two probabilities

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
\code{\link[=density_w1]{density_w1()}},
\code{\link[=mean_w1]{mean_w1()}},
\code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}},
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}},
\code{\link[=summary_w1]{summary_w1()}},
\code{\link[=var_w1]{var_w1()}},
\code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
}
\concept{functions for component weights}
\concept{weights_w1}
