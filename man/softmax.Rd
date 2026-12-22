% Please edit documentation in R/00_constants.R
\name{softmax}
\alias{softmax}
\title{Convert log weights to probabilities}
\usage{
softmax(x)
}
\arguments{
\item{x}{Nonempty numeric vector of log weights.}
}
\value{
A probability vector proportional to \eqn{\exp(x_i)}{exp(x_i)}.
If any entries are \code{Inf}, they share all the mass equally.
Otherwise a nonfinite maximum, including a vector of only
\code{-Inf} values, raises an error.
}
\description{
Subtract the largest log weight before exponentiation to avoid
overflow. Adding a constant to every finite log weight leaves the
probabilities unchanged.
}
\examples{
\dontrun{
DPprior:::softmax(c(1, 2, 3))
sum(DPprior:::softmax(c(1, 2, 3)))
DPprior:::softmax(c(1000, 1001, 1002))
DPprior:::softmax(c(1, Inf, Inf))
}
}
\keyword{internal}
