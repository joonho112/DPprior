% Please edit documentation in R/00_constants.R
\name{assert_positive}
\alias{assert_positive}
\title{Check for strictly positive values}
\usage{
assert_positive(x, name = "x")
}
\arguments{
\item{x}{Nonempty numeric vector of finite values greater than zero.}

\item{name}{Argument name to use in an error message.}
}
\value{
\code{TRUE} invisibly when the input meets these conditions.
Otherwise the function stops with an error.
}
\description{
Check for strictly positive values
}
\examples{
\dontrun{
DPprior:::assert_positive(c(1, 2, 3), "alpha")
DPprior:::assert_positive(c(1, -1), "alpha")  # Expect an error
}
}
\keyword{internal}
