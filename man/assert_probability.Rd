% Please edit documentation in R/00_constants.R
\name{assert_probability}
\alias{assert_probability}
\title{Check probability values}
\usage{
assert_probability(p, name = "p")
}
\arguments{
\item{p}{Nonempty numeric vector of finite values in \verb{[0, 1]}.}

\item{name}{Argument name to use in an error message.}
}
\value{
\code{TRUE} invisibly when the input meets these conditions.
Otherwise the function stops with an error.
}
\description{
Check probability values
}
\examples{
\dontrun{
DPprior:::assert_probability(0.5, "p")
DPprior:::assert_probability(1.5, "p")  # Expect an error
}
}
\keyword{internal}
