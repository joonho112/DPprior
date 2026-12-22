% Please edit documentation in R/05_moments_marginal.R
\name{marginal_moments_with_jacobian}
\alias{marginal_moments_with_jacobian}
\title{Label the derivatives of the marginal mean and variance}
\usage{
marginal_moments_with_jacobian(J, a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{M}{Number of quadrature nodes for the moments, an integer
from 10 to 512. The default is 80. The derivative calculation
starts with at least 80 nodes. Above \code{M = 256} the required
higher order exceeds 512. Both the moments and the derivatives
then remain unverified.}
}
\value{
A list containing \code{mean}, \code{var}, \code{jacobian},
\code{derivative_diagnostics} and \code{conditioning}. The matrix has rows
\code{mean} and \code{var} and columns \code{a} and \code{b}.

Check \code{derivative_diagnostics$status} before using the matrix.
With \code{"approximate"}, inspect \code{derivative_diagnostics$reason}.
The conditioning checks cover both the original and log scales.
When \code{conditioning$verified} is \code{FALSE}, \code{conditioning$status}
is normally \code{"unverified"}. For one or two units it can remain
\code{"singular"} because the design itself limits the rank to zero
or one, respectively.
}
\description{
Return the marginal count moments and their derivatives with the
row and column names used in earlier calculations.
}
\details{
For the mean \eqn{M_1} and variance \eqn{V}, the derivative matrix
on the original parameter scale is
\deqn{D = \left(\begin{array}{cc}
  \partial M_1 / \partial a & \partial M_1 / \partial b \\
  \partial V / \partial a & \partial V / \partial b
\end{array}\right).}{D = [[dM_1/da, dM_1/db], [dV/da, dV/db]].}
For an integrand independent of the parameter \eqn{\theta}{theta}, when
differentiation under the integral is valid,
\deqn{\partial_\theta E[f(\alpha)] = E[f(\alpha)s_\theta(\alpha)].}{d E[f(alpha)]/d theta = E[f(alpha) * s_theta(alpha)].}
The Gamma scores are \eqn{s_a(\alpha)=\log b-\psi(a)+\log\alpha}{s_a(alpha) = log b - psi(a) + log(alpha)}
and \eqn{s_b(\alpha)=a/b-\alpha}{s_b(alpha)=a/b-alpha}. For the variance, the derivative
must also account for the change in the mean.
}
\examples{
\dontrun{
result <- DPprior:::marginal_moments_with_jacobian(50, 2, 1)
result$jacobian
}
}
\seealso{
\code{\link[=moments_with_jacobian]{moments_with_jacobian()}} describes the numerical checks.
}
\keyword{internal}
