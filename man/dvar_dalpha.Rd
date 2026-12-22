% Please edit documentation in R/03_moments_conditional.R
\name{dvar_dalpha}
\alias{dvar_dalpha}
\title{Derivative of the cluster count variance with respect to concentration}
\usage{
dvar_dalpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{One or more finite, positive concentrations.}
}
\value{
A numeric vector with one derivative per concentration.
For one unit the derivative is zero. For larger designs the sign
depends on the concentration.
}
\description{
Differentiate the conditional variance \eqn{v_J(\alpha)}{v_J(alpha)} with the
number of units held fixed.
}
\details{
The function evaluates the derivative as a sum,
\deqn{\frac{dv_J}{d\alpha}=
\sum_{r=1}^{J-1}\frac{r(r-\alpha)}{(\alpha+r)^3}.}{d v_J/d alpha = sum(r=1,...,J-1) r*(r-alpha)/(alpha+r)^3.}
}
\keyword{internal}
