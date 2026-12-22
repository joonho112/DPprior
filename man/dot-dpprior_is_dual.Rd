% Please edit documentation in R/17_s3_methods.R
\name{.dpprior_is_dual}
\alias{.dpprior_is_dual}
\title{Identify a fit that uses both count and weight information}
\usage{
.dpprior_is_dual(fit)
}
\arguments{
\item{fit}{Object to inspect.}
}
\value{
\code{TRUE} for a fit in one of the three modes and \code{FALSE} for other
fits or objects outside the class. A malformed fit can raise an error.
}
\description{
The check covers hard and soft constraints and the older dual method.
An object of class \code{DPprior_fit} must pass the checks for the S3 methods
before the function reads its mode.
}
\keyword{internal}
