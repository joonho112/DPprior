% Please edit documentation in R/08_weights_w1.R
\name{prob_wsb_exceeds}
\alias{prob_wsb_exceeds}
\title{Upper tail of the size-biased component weight}
\usage{
prob_wsb_exceeds(threshold, a, b)
}
\arguments{
\item{threshold}{Numeric vector of population shares. The probability
is one at or below zero and zero at or above one.}

\item{a, b}{Positive shape and rate of the Gamma prior for the
concentration parameter.}
}
\value{
A numeric vector with one probability per threshold.
Missing thresholds give missing probabilities.
}
\description{
Calculate the probability that a randomly chosen unit belongs to
a component with more than the specified share of the population.
This is \code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}} with the argument \code{threshold} in place
of \code{t}.
}
\examples{
# A component can account for over half the population even if
# the randomly chosen unit belongs to a different component.
any_large <- prob_wmax_exceeds(0.5, a = 2, b = 1)
c(random_unit = prob_wsb_exceeds(0.5, a = 2, b = 1),
  any_component = any_large$estimate)

}
\seealso{
Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
\code{\link[=density_w1]{density_w1()}},
\code{\link[=mean_w1]{mean_w1()}},
\code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}},
\code{\link[=quantile_w1]{quantile_w1()}},
\code{\link[=summary_w1]{summary_w1()}},
\code{\link[=var_w1]{var_w1()}},
\code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
}
\concept{functions for component weights}
\concept{weights_w1}
