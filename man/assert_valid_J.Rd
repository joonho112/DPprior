% Please edit documentation in R/00_constants.R
\name{assert_valid_J}
\alias{assert_valid_J}
\title{Check the number of units for a count calculation}
\usage{
assert_valid_J(J)
}
\arguments{
\item{J}{One integer from 1 to 500.}
}
\value{
\code{TRUE} invisibly when the input meets these conditions.
Otherwise the function stops with an error.
}
\description{
Check the number of units for a count calculation
}
\examples{
\dontrun{
DPprior:::assert_valid_J(50)
DPprior:::assert_valid_J(0)  # Expect an error
DPprior:::assert_valid_J(1000)  # Expect an error
}
}
\keyword{internal}
