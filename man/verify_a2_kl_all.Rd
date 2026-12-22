% Please edit documentation in R/12_a2_kl.R
\name{verify_a2_kl_all}
\alias{verify_a2_kl_all}
\title{Check KL divergence and A2-KL fitting}
\usage{
verify_a2_kl_all(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE} (the default), print the individual checks
and the overall result. A blank line is printed even when \code{FALSE}.}
}
\value{
Invisibly, \code{TRUE} if both sets of checks pass and \code{FALSE}
if either returns \code{FALSE}. Unexpected errors stop the calculation.
}
\description{
Run \code{\link[=verify_kl_divergence]{verify_kl_divergence()}} first. If all four comparisons pass,
run \code{\link[=verify_a2_kl]{verify_a2_kl()}}. The fitting checks include a case in which
rejecting the requested variance is the expected outcome.
}
\examples{
\dontrun{
DPprior:::verify_a2_kl_all()
}
}
\keyword{internal}
