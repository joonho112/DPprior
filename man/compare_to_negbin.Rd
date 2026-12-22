% Please edit documentation in R/05_moments_marginal.R
\name{compare_to_negbin}
\alias{compare_to_negbin}
\title{Compare count moments with the shifted negative binomial approximation}
\usage{
compare_to_negbin(J, a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{M}{Number of quadrature nodes, by default 80.}
}
\value{
A list with \code{mean} and \code{var} in each of four entries.
\code{exact} uses a single order of quadrature and \code{negbin} gives the
approximation. Despite its name, \code{abs_error} is the signed
difference, approximation minus numerical result. \code{rel_error}
divides by the numerical result and uses \code{Inf} for zero variance.
See \code{\link[=a1_moment_error]{a1_moment_error()}} for absolute errors and percentages.
}
\description{
At the given shape and rate, compare the A1 approximation with
numerical integration of the finite-sample moments.
}
\details{
A1 approximates the count beyond the first by a Poisson variable
with conditional mean \eqn{\alpha\log J}{alpha * log J}. Mixing over concentration
gives a negative binomial variable with mean \eqn{m=(a/b)\log J}{m = (a/b) * log J}.
The approximating count therefore has mean \eqn{1+m} and variance
\eqn{m(1+m/a)}. See Lee (in press, online supplement B) as cited
in \code{\link[=DPprior_a1]{DPprior_a1()}}.
}
\examples{
\dontrun{
# In this example relative errors fall even as the differences grow.
DPprior:::compare_to_negbin(50, 1.5, 0.5)
DPprior:::compare_to_negbin(300, 1.5, 0.5)
# Here the approximation falls below both integrated moments.
DPprior:::compare_to_negbin(50, 1.5, 15)$abs_error
}
}
\keyword{internal}
