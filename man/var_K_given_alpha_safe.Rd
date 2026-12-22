% Please edit documentation in R/07_jacobian.R
\name{var_K_given_alpha_safe}
\alias{var_K_given_alpha_safe}
\title{Conditional variance of the cluster count at fixed concentrations}
\usage{
var_K_given_alpha_safe(J, alpha)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{alpha}{One or more positive, finite concentrations.}
}
\value{
One conditional variance \eqn{\mathrm{Var}(K_J \mid \alpha)}{Var(K_J | alpha)}
per concentration.
}
\description{
This older name calls \code{\link[=var_K_given_alpha]{var_K_given_alpha()}}. It sums nonnegative
terms, with no clipping or separate rule for small concentrations.
}
\keyword{internal}
