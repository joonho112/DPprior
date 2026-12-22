% Please edit documentation in R/02_quadrature.R
\name{build_gamma_quadrature}
\alias{build_gamma_quadrature}
\title{Construct a quadrature rule for a Gamma distribution}
\usage{
build_gamma_quadrature(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite Gamma shape. The calculation requires
\code{a - 1} to be distinguishable from -1 in floating-point arithmetic.}

\item{b}{Positive, finite Gamma rate. The scale is \code{1 / b}.}

\item{M}{Number of nodes, an integer from 1 to 512 (default 80).}
}
\value{
A list with the supplied shape \code{a} and rate \code{b}, the \code{M}
transformed nodes \code{alpha_nodes} and their \code{weights_normalized}.
The weights sum to one up to rounding. Some can be zero. An
extreme rate can produce nonfinite nodes and an error.

The \code{quadrature_metadata} attribute records the order, Gamma
parameterization, normalization method, and details of the
original rule, including whether it was reused.
}
\description{
Obtain nodes and normalized weights for averaging a function of
the concentration parameter \eqn{\alpha}{alpha} under a Gamma prior.
The same rule can be used for several functions.
}
\details{
For shape \eqn{a} and rate \eqn{b}, set \eqn{x = b\alpha}{x = b * alpha}.
The expectation then has the form
\deqn{E[g(\alpha)] = \frac{1}{\Gamma(a)}
  \int_0^\infty g(x/b)x^{a-1}e^{-x}\,dx.}{E[g(alpha)] = integral(0,Inf) g(x/b) * x^(a-1) * exp(-x) dx / Gamma(a).}
The generalized Laguerre rule uses exponent \eqn{a-1}. Dividing
each node by the rate puts it on the scale of \eqn{\alpha}{alpha}. The
weights are normalized on the log scale. For normalized weights
\eqn{\tilde w_m}{w_tilde_m} and transformed nodes \eqn{\alpha_m}{alpha_m}, use
\deqn{E[g(\alpha)] \approx \sum_{m=1}^M \tilde w_m g(\alpha_m).}{E[g(alpha)] is approximately sum(m=1,...,M) w_tilde_m * g(alpha_m).}
Accuracy depends on the function. Increasing \code{M} need not reduce
the error at every step.
}
\examples{
q <- build_gamma_quadrature(a = 2.5, b = 1.5)
sum(q$weights_normalized)
c(mean = sum(q$weights_normalized * q$alpha_nodes), expected = 2.5 / 1.5)

}
\seealso{
\code{\link[=gauss_laguerre_nodes]{gauss_laguerre_nodes()}} for the original nodes,
\code{\link[=integrate_gamma]{integrate_gamma()}} to evaluate an expectation directly.
}
