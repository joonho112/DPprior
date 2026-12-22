% Please edit documentation in R/16_DPprior_fit.R
\name{verify_DPprior_fit}
\alias{verify_DPprior_fit}
\title{Check the structure of an A1 fit}
\usage{
verify_DPprior_fit(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, report success.}
}
\value{
Invisible \code{TRUE} on success. A failed check raises an error.
}
\description{
Fit the starting approximation for 20 units, a mean count of 4 and
a variance of 8. The check skips diagnostics.
}
\keyword{internal}
