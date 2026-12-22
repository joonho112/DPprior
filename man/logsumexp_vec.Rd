% Please edit documentation in R/00_constants.R
\name{logsumexp_vec}
\alias{logsumexp_vec}
\title{Sum a vector of terms on the log scale}
\usage{
logsumexp_vec(x)
}
\arguments{
\item{x}{A nonempty numeric vector of log values.}
}
\value{
One number. If all entries are \code{-Inf} the result is \code{-Inf}.
An entry of \code{Inf} gives \code{Inf} unless there is a missing value.
Missing values propagate. An empty vector raises an error.
}
\description{
Given the natural logarithms of the terms, compute a single
logarithm of their sum, \code{log(sum(exp(x)))}.
}
\details{
For a finite maximum \eqn{m = \max_i x_i}{m = max_i x_i}, subtracting it before
exponentiation avoids overflow. The function evaluates
\deqn{m + \log\left(\sum_i e^{x_i - m}\right).}{m + log(sum over i of exp(x_i-m)).}
}
\examples{
logsumexp_vec(log(c(2, 3, 5)))  # log(10)
logsumexp_vec(rep(1000, 3))     # 1000 + log(3)
logsumexp_vec(c(-Inf, -Inf))

}
\seealso{
\code{\link[=logsumexp]{logsumexp()}} for pairwise sums.
}
