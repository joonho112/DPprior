% Please edit documentation in R/00_constants.R
\name{logsumexp}
\alias{logsumexp}
\title{Add pairs of numbers on the log scale}
\usage{
logsumexp(a, b)
}
\arguments{
\item{a, b}{Numeric vectors of log values. R recycles the shorter
vector. Use equal lengths or a single value for one argument
to make the pairing explicit.}
}
\value{
A numeric vector with one value per pair. An empty input
gives an empty result. In a pair without missing values, \code{Inf}
gives \code{Inf} and two \code{-Inf} values give \code{-Inf}. Missing values
propagate within a pair.
}
\description{
For each pair of natural logarithms \code{a} and \code{b}, compute
\code{log(exp(a) + exp(b))}. The result stays on the log scale.
}
\details{
For finite inputs the function uses the identity
\deqn{\log(e^a + e^b) = \max(a,b) + \log(1 + e^{-|a-b|}).}{log(exp(a) + exp(b)) = max(a,b) + log(1 + exp(-|a-b|)).}
The exponential on the right is at most one, even if both inputs
are large.
}
\examples{
logsumexp(log(c(2, 4)), log(3))  # log(5) and log(7)
logsumexp(1000, 1000)            # 1000 + log(2)
logsumexp(-Inf, -Inf)

}
\seealso{
\code{\link[=logsumexp_vec]{logsumexp_vec()}} to add all the terms in a vector.
}
