% Please edit documentation in R/11_a2_newton.R
\name{verify_a2_all}
\alias{verify_a2_all}
\title{Check A2-MN on selected count targets}
\usage{
verify_a2_all(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print the individual checks and comparisons.}
}
\value{
\code{TRUE} invisibly if all checks pass for these examples,
otherwise \code{FALSE} invisibly.
}
\description{
For 50 units, a mean of five, and a variance of eight, check the
fitted moments, the iteration count (under ten), and the reduction
in the residual norm from A1. Inspect the stopping code and check
the columns of the iteration trace. At four additional targets the
residual norm must be below \code{1e-6}. For 50 units with mean three and
variance ten the limit is \code{1e-5}.
}
\examples{
\dontrun{
DPprior:::verify_a2_all()
}
}
\keyword{internal}
