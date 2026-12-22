% Please edit documentation in R/02_quadrature.R
\name{integrate_gamma}
\alias{integrate_gamma}
\title{Approximate an expectation under a Gamma distribution}
\usage{
integrate_gamma(f, a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{f}{A function called once at each node with one numeric
argument. Each call must return one finite numeric value.}

\item{a}{Positive, finite Gamma shape.}

\item{b}{Positive, finite Gamma rate. The scale is \code{1 / b}.}

\item{M}{Number of nodes, an integer from 1 to 512 (default 80).}
}
\value{
One number estimating the expectation in the units of \code{f}.
The function uses the specified order and supplies no error estimate.
}
\description{
Average \code{f(alpha)} over a Gamma distribution with shape \code{a} and
rate \code{b}. The quadrature weights already account for the density,
so supply only the function to be averaged.
}
\details{
With nodes \eqn{\alpha_m}{alpha_m} and normalized weights \eqn{w_m} from
\code{\link[=build_gamma_quadrature]{build_gamma_quadrature()}}, the calculation approximates
\deqn{E[f(\alpha)] =
  \int_0^\infty f(\alpha)\frac{b^a}{\Gamma(a)}
  \alpha^{a-1}e^{-b\alpha}\,d\alpha
  \approx \sum_{m=1}^M w_m f(\alpha_m).}{E[f(alpha)] = integral(0,Inf) f(alpha) * b^a/Gamma(a) * alpha^(a-1) * exp(-b*alpha) d alpha, approximately sum(m=1,...,M) w_m * f(alpha_m).}

In exact arithmetic, the rule integrates polynomials of degree at
most \eqn{2M-1} exactly. For other functions, comparing two orders
can reveal sensitivity to the choice of \code{M}. Their difference does
not bound the integration error.
}
\examples{
a <- 2.5
b <- 1.5
integrate_gamma(identity, a, b)             # a / b
integrate_gamma(function(x) x^2, a, b)      # a * (a + 1) / b^2

# Compare two approximations to E[log(1 + alpha)].
integrate_gamma(log1p, a, b, M = 40)
integrate_gamma(log1p, a, b, M = 80)

}
\seealso{
\code{\link[=build_gamma_quadrature]{build_gamma_quadrature()}} for the rule and its numerical limits.
}
