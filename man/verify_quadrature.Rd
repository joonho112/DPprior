% Please edit documentation in R/02_quadrature.R
\name{verify_quadrature}
\alias{verify_quadrature}
\title{Check a quadrature rule against known Gamma moments}
\usage{
verify_quadrature(a, b, M, tol = 1e-10, verbose = TRUE)
}
\arguments{
\item{a}{Positive, finite Gamma shape.}

\item{b}{Positive, finite Gamma rate.}

\item{M}{Number of quadrature nodes, an integer from 1 to 512.}

\item{tol}{Absolute tolerance for each comparison (default \code{1e-10}).}

\item{verbose}{If \code{TRUE}, print the values and absolute errors.}
}
\value{
A single logical value, returned invisibly. All three
absolute errors must be strictly less than \code{tol} for \code{TRUE}.
}
\description{
Compare the numerical mean, second moment, and variance with
\eqn{a/b}, \eqn{a(a+1)/b^2}, and \eqn{a/b^2}, respectively.
The numerical variance is the second moment minus the squared
mean. Agreement for these moments alone says little about the
accuracy for a different integrand.
}
\examples{
\dontrun{
DPprior:::verify_quadrature(2.5, 1.5, M = 80)
DPprior:::verify_quadrature(0.5, 2, M = 100, verbose = TRUE)
}
}
\keyword{internal}
