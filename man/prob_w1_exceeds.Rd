% Please edit documentation in R/08_weights_w1.R
\name{prob_w1_exceeds}
\alias{prob_w1_exceeds}
\title{Probability that a randomly chosen unit belongs to a large component}
\usage{
prob_w1_exceeds(t, a, b)
}
\arguments{
\item{t}{Numeric vector of thresholds. The probability is one for
thresholds at or below zero and zero for thresholds at or above one.}

\item{a, b}{Positive shape and rate of the Gamma prior for the
concentration parameter.}
}
\value{
A numeric vector of probabilities, one for each threshold.
Missing thresholds give missing probabilities.
}
\description{
Draw a unit from the population. What is the probability that its
component accounts for more than a fraction \code{t} of the population?
Larger components are more likely to be selected. The first weight
in the stick-breaking construction has this size-biased distribution.
}
\details{
At fixed concentration \eqn{\alpha}{alpha}, the probability for a threshold
between zero and one is \eqn{(1-t)^\alpha}{(1-t)^alpha}. Averaging over the Gamma
prior gives
\deqn{\Pr(W_{\mathrm{SB}}>t) =
  \left(\frac{b}{b-\log(1-t)}\right)^a.}{Pr(W_SB > t) = (b/(b-log(1-t)))^a.}
For the probability that \emph{any} component is that large, see
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}}. Neither probability concerns the size of
the largest observed cluster in a sample.
}
\examples{
t <- c(0.25, 0.50, 0.75)
data.frame(threshold = t, probability = prob_w1_exceeds(t, a = 2, b = 1))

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
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}},
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}},
\code{\link[=quantile_w1]{quantile_w1()}},
\code{\link[=summary_w1]{summary_w1()}},
\code{\link[=var_w1]{var_w1()}},
\code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
}
\concept{functions for component weights}
\concept{weights_w1}
