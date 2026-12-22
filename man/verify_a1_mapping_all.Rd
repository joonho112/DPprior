% Please edit documentation in R/10_a1_mapping.R
\name{verify_a1_mapping_all}
\alias{verify_a1_mapping_all}
\title{Check the A1 starting values and variance conversions}
\usage{
verify_a1_mapping_all(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print the results and scaling comparison.}
}
\value{
\code{TRUE} invisibly if all checks pass for these cases,
otherwise \code{FALSE} invisibly. The checks concern the approximate
starting values. They do not verify the finite-sample moments.
}
\description{
Check for positive Gamma parameters, an explicit adjustment of an
infeasible variance, and recovery of the approximate count moments
at four targets. Also check the variance conversions and whether
the fit records A1 as an approximation. The three choices of scale
are displayed for comparison without a numerical pass criterion.
}
\examples{
\dontrun{
DPprior:::verify_a1_mapping_all()
}
}
\keyword{internal}
