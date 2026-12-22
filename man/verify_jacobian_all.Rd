% Please edit documentation in R/07_jacobian.R
\name{verify_jacobian_all}
\alias{verify_jacobian_all}
\title{Run the score, Jacobian, and Newton checks}
\usage{
verify_jacobian_all(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE}, print each comparison and the Newton iterates.}
}
\value{
\code{TRUE} invisibly if all checks pass for these cases,
otherwise \code{FALSE} invisibly.
}
\description{
Check the mean of each Gamma score at three parameter pairs and
compare Jacobians with finite differences at four settings.
The remaining checks compare count moments to \code{\link[=exact_K_moments]{exact_K_moments()}}
within \code{1e-10}, inspect conditioning on the log scale, and try
matching a mean of five and variance of eight for 50 units.
}
\examples{
\dontrun{
DPprior:::verify_jacobian_all()
}
}
\keyword{internal}
