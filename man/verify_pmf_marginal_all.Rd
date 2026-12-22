% Please edit documentation in R/06_pmf_marginal.R
\name{verify_pmf_marginal_all}
\alias{verify_pmf_marginal_all}
\title{Check marginal count distributions in five examples}
\usage{
verify_pmf_marginal_all(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print the comparisons.}
}
\value{
Invisibly, \code{TRUE} if both checks pass for all five choices
of sample size and Gamma parameters and \code{FALSE} otherwise.
}
\description{
Check each distribution and compare its moments with direct
integration at the same order.
}
\examples{
\dontrun{
DPprior:::verify_pmf_marginal_all()
}
}
\keyword{internal}
