% Please edit documentation in R/02_quadrature.R
\name{gauss_laguerre_nodes}
\alias{gauss_laguerre_nodes}
\title{Compute generalized Gauss-Laguerre nodes and weights}
\usage{
gauss_laguerre_nodes(M, alpha_param = 0)
}
\arguments{
\item{M}{Number of nodes, an integer from 1 to 512.}

\item{alpha_param}{Finite exponent greater than -1. The default
of zero gives the standard Laguerre rule. For a Gamma distribution
with shape \code{a} use \code{a - 1}. See \code{\link[=build_gamma_quadrature]{build_gamma_quadrature()}} to
account for the rate.}
}
\value{
A list of four numeric vectors, each of length \code{M}.
\itemize{
\item \code{nodes} gives the points \eqn{x_m} in increasing order.
\item \code{weights} gives the integration weights. In exact arithmetic they
sum to \eqn{\Gamma(\beta+1)}{Gamma(beta+1)}. Large exponents can give \code{Inf}.
\item \code{weights_log} gives their natural logarithms.
\item \code{weights_norm} gives weights scaled to sum to one. Small weights
can round to zero, in which case \code{weights_log} can contain \code{-Inf}.
}

The \code{quadrature_metadata} attribute records the order, exponent,
algorithm, number of zero normalized weights, and whether the
function reused a previously computed rule.
}
\description{
Use the rule to approximate an integral with weight
\eqn{x^\beta e^{-x}}{x^beta * exp(-x)} on the positive real line. The argument
\code{alpha_param} supplies \eqn{\beta}{beta}. With the unnormalized weights
\eqn{w_m}, the approximation is
\deqn{\int_0^\infty f(x)x^\beta e^{-x}\,dx
  \approx \sum_{m=1}^M w_m f(x_m).}{integral(0,Inf) f(x) * x^beta * exp(-x) dx is approximately sum(m=1,...,M) w_m * f(x_m).}
}
\details{
The generalized Laguerre polynomials are orthogonal under this
weight. The Golub-Welsch method uses their symmetric tridiagonal
Jacobi matrix of order \eqn{M}. Its diagonal entries are
\eqn{2k + 1 + \beta}{2k + 1 + beta} for \eqn{k = 0,\ldots,M-1}{k = 0,...,M-1}. The adjacent
off-diagonal entries are \eqn{\sqrt{k(k+\beta)}}{sqrt(k*(k+beta))} for
\eqn{k = 1,\ldots,M-1}{k = 1,...,M-1}. The eigenvalues give the nodes. The squared
first entries of the corresponding unit eigenvectors give the
normalized weights.
}
\examples{
q <- gauss_laguerre_nodes(40)
sum(q$weights)                           # Gamma(1) = 1

q <- gauss_laguerre_nodes(80, alpha_param = 1.5)
c(raw = sum(q$weights), expected = gamma(2.5))
sum(q$weights_norm)                      # 1

}
\references{
Golub, G. H., & Welsch, J. H. (1969). Calculation of Gauss Quadrature Rules.
\emph{Mathematics of Computation}, 23(106), 221-230.
}
\seealso{
\code{\link[=build_gamma_quadrature]{build_gamma_quadrature()}}, \code{\link[=integrate_gamma]{integrate_gamma()}}.
}
