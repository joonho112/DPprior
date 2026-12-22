% Please edit documentation in R/08_weights_w1.R
\name{rw1}
\alias{rw1}
\title{Simulate the first size-biased weight}
\usage{
rw1(n, a, b)
}
\arguments{
\item{n}{Number of draws, a positive integer.}

\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter \eqn{\alpha}{alpha}.}
}
\value{
A numeric vector of \code{n} weights between zero and one. An
error is raised for a nonpositive or nonfinite concentration
draw, or for a nonfinite weight or one outside this range.
}
\description{
Generate independent draws from the prior distribution of the
population weight of a randomly drawn unit's component. Each draw
uses a new concentration parameter. The draws represent separate
populations and need not sum to one.
}
\details{
For each draw, sample \eqn{\alpha}{alpha} from the Gamma prior and then
sample a weight from \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}. Set the random
seed before calling \code{rw1()} to reproduce a simulation.
}
\examples{
set.seed(42)
w <- rw1(10000, a = 2, b = 1)
c(simulated = mean(w), prior = mean_w1(a = 2, b = 1))

}
\seealso{
\code{\link[=cdf_w1]{cdf_w1()}}, \code{\link[=summary_w1]{summary_w1()}}.
}
