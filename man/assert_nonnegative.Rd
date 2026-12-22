% Please edit documentation in R/00_constants.R
\name{assert_nonnegative}
\alias{assert_nonnegative}
\title{Check for nonnegative values}
\usage{
assert_nonnegative(x, name = "x")
}
\arguments{
\item{x}{Nonempty numeric vector of finite values at least zero.}

\item{name}{Argument name to use in an error message.}
}
\value{
\code{TRUE} invisibly when the input meets these conditions.
Otherwise the function stops with an error.
}
\description{
Check for nonnegative values
}
\keyword{internal}
