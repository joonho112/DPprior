% Please edit documentation in R/15_dual_anchor.R
\name{verify_dual_anchor}
\alias{verify_dual_anchor}
\title{Check the earlier equality loss in a 50-unit example}
\usage{
verify_dual_anchor(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print a confirmation.}
}
\value{
\code{TRUE} invisibly. A failed check raises an error.
}
\description{
Verify that the recorded fit retains the original count target
and remains an unverified approximation even when the original
calculation succeeded.
}
\keyword{internal}
