% Please edit documentation in R/00_constants.R
\name{.MAX_J_DEFAULT}
\alias{.MAX_J_DEFAULT}
\title{Upper limit for the size of a Stirling table}
\usage{
.MAX_J_DEFAULT
}
\description{
The count calculations that call \code{assert_valid_J()} accept at most
500 units. The closed-form A1 calculation has a separate size check.
}
\keyword{internal}
