% Please edit documentation in R/14_diagnostics.R
\name{verify_diagnostics}
\alias{verify_diagnostics}
\title{Check the prior diagnostics in selected examples}
\usage{
verify_diagnostics(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print a confirmation after the checks pass.}
}
\value{
\code{TRUE} invisibly. A failed check raises an error.
}
\description{
Compare the mean size-biased weight with the mean probability of
sharing a component for five Gamma priors. Also check the interpretation
of the weight tails and the diagnostics computed for an A1 fit.
}
\keyword{internal}
