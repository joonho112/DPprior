% Please edit documentation in R/08_weights_w1.R
\name{w1_grid}
\alias{w1_grid}
\title{Tabulate the size-biased weight distribution on a grid}
\usage{
w1_grid(a, b, x_grid = seq(0.01, 0.99, length.out = 100))
}
\arguments{
\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter.}

\item{x_grid}{Numeric vector of evaluation points. The default gives
100 equally spaced points from 0.01 to 0.99.}
}
\value{
A data frame with one row per input point in the supplied
order. At each \code{x}, \code{cdf} gives the probability of a weight at
most \code{x}, \code{pdf} the density, and \code{survival} the probability of a
weight greater than \code{x}. The upper tail is evaluated directly.
See \code{\link[=cdf_w1]{cdf_w1()}} and \code{\link[=density_w1]{density_w1()}} for their endpoint conventions.
The \code{estimand} and \code{label} attributes identify the size-biased weight.
}
\description{
Evaluate the distribution function, density, and upper tail for
the population weight of a random unit's component. Use a common
grid to compare priors.
}
\examples{
w1_grid(a = 2, b = 1, x_grid = c(0.3, 0.5, 0.9))
g <- w1_grid(a = 2, b = 1)
plot(g$x, g$survival, type = "l",
     xlab = "Population weight", ylab = "Probability of exceeding the cutoff")

}
\seealso{
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}}, \code{\link[=plot_w1_prior]{plot_w1_prior()}}.
}
