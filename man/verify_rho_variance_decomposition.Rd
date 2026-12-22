% Please edit documentation in R/09_weights_rho.R
\name{verify_rho_variance_decomposition}
\alias{verify_rho_variance_decomposition}
\title{Check the two contributions to the prior variance of the pair probability}
\usage{
verify_rho_variance_decomposition(
  a,
  b,
  tol = 1e-10,
  M = .QUAD_NODES_DEFAULT,
  verbose = FALSE
)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior on concentration.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{tol}{Absolute tolerance for the difference. The default is \code{1e-10}.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80.}

\item{verbose}{If \code{TRUE}, print both terms, their sum, the prior
variance and the result. The default is \code{FALSE}.}
}
\value{
One logical value. It is \code{TRUE} when the absolute difference
is strictly less than \code{tol}.
}
\description{
Compare \code{\link[=var_rho]{var_rho()}} with the sum of the mean conditional variance
and the variance of the conditional mean,
\deqn{E\{\mathrm{Var}(\rho\mid\alpha)\}+
\mathrm{Var}\{1/(1+\alpha)\}.}{E[Var(rho | alpha)] + Var[1/(1+alpha)].}
}
\details{
The comparison uses \code{\link[=integrate_gamma]{integrate_gamma()}} at order \code{M} for the first
term and the mean of \eqn{1/(1+\alpha)^2}{1/(1+alpha)^2}. It subtracts the square
of \code{\link[=mean_rho]{mean_rho()}} to obtain the second term. At too low an order this
difference can be negative. A failed numerical comparison can reflect
inaccurate quadrature.
}
\keyword{internal}
