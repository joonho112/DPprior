% Please edit documentation in R/03_moments_conditional.R
\name{verify_derivative}
\alias{verify_derivative}
\title{Check the derivative of the conditional mean cluster count}
\usage{
verify_derivative(J, alpha, eps = 1e-06, tol = 1e-05, verbose = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}

\item{eps}{Positive step size, by default \code{1e-6}. Choose it smaller
than \code{alpha} so that both concentrations are positive.}

\item{tol}{Absolute tolerance for the difference. The default is \code{1e-5}.}

\item{verbose}{If \code{TRUE} (the default), print the derivatives, their
absolute difference and the result.}
}
\value{
A logical value, invisibly. The check returns \code{TRUE} when
the absolute difference is strictly less than \code{tol}.
}
\description{
Compare the analytic derivative with the centered difference of
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}} at \code{alpha - eps} and \code{alpha + eps}.
}
\examples{
\dontrun{
DPprior:::verify_derivative(50, 2)
}
}
\keyword{internal}
