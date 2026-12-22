% Please edit documentation in R/03_moments_conditional.R
\name{validate_moments_conditional}
\alias{validate_moments_conditional}
\title{Compare two evaluations of the conditional count moments}
\usage{
validate_moments_conditional(J, alpha, tol = 1e-10, verbose = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{Use one finite, positive concentration per call.}

\item{tol}{Absolute tolerance for each moment. The default is \code{1e-10}.}

\item{verbose}{If \code{TRUE} (the default), print both absolute differences
and the result of each comparison.}
}
\value{
A logical value, invisibly. Both absolute differences must
be strictly less than \code{tol} for the check to return \code{TRUE}.
}
\description{
Compare the stable finite sums in \code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}} and
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}} with direct sums of the same terms. At
extreme concentrations the direct sums can lose precision.
}
\keyword{internal}
