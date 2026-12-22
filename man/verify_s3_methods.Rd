% Please edit documentation in R/17_s3_methods.R
\name{verify_s3_methods}
\alias{verify_s3_methods}
\title{Check the methods for a count fit}
\usage{
verify_s3_methods(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print the outcome of each check.}
}
\value{
An invisible logical value, \code{TRUE} if all six checks pass.
}
\description{
Fit a mean of 4 and variance of 8 for 20 units. Check the result format,
printed output, summary, conversion to a data frame, fit type and
preparation of a base R plot of the prior for the concentration parameter.
}
\examples{
\dontrun{
DPprior:::verify_s3_methods()
}
}
\keyword{internal}
