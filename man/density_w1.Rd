% Please edit documentation in R/08_weights_w1.R
\name{density_w1}
\alias{density_w1}
\title{Density of the first size-biased weight}
\usage{
density_w1(x, a, b, log = FALSE)
}
\arguments{
\item{x}{Numeric vector of weights at which to evaluate the density.}

\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter.}

\item{log}{If \code{TRUE}, return the natural logarithm of the density.
The default is \code{FALSE}.}
}
\value{
One density or log density per element of \code{x}. At both
endpoints and outside the unit interval the function returns zero,
or \code{-Inf} on the log scale. These endpoint values are a convention.
Missing inputs in \code{x} give \code{NA}.
}
\description{
Evaluate the prior density of the population weight of a randomly
drawn unit's component. For the probability of a range of weights,
take the difference of two values of \code{\link[=cdf_w1]{cdf_w1()}}.
}
\details{
Differentiating the distribution function gives
\deqn{f(x) = \frac{a b^a}{(1-x)[b-\log(1-x)]^{a+1}},
  \quad 0 < x < 1.}{f(x) = a*b^a / ((1-x) * [b-log(1-x)]^(a+1)), 0 < x < 1.}
The density grows without bound as \code{x} approaches one from below.
For a small shape and a fixed rate, considerable probability can
lie very close to one.
}
\examples{
x <- c(0.3, 0.5, 0.9)
density_w1(x, a = 2, b = 1)
density_w1(x, a = 2, b = 1, log = TRUE)
diff(cdf_w1(c(0.3, 0.5), a = 2, b = 1))

}
\seealso{
Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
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
