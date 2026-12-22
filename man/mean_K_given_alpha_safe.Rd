% Please edit documentation in R/07_jacobian.R
\name{mean_K_given_alpha_safe}
\alias{mean_K_given_alpha_safe}
\title{Conditional mean of the cluster count at fixed concentrations}
\usage{
mean_K_given_alpha_safe(J, alpha)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{alpha}{One or more positive, finite concentrations.}
}
\value{
One conditional mean \eqn{E[K_J \mid \alpha]}{E[K_J | alpha]} per concentration.
}
\description{
This older name calls \code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}}. The finite sum also
applies at small positive concentrations, with no cutoff.
}
\keyword{internal}
