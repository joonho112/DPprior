% Please edit documentation in R/07_jacobian.R
\name{moments_with_jacobian}
\alias{moments_with_jacobian}
\title{Differentiate the mean and variance of the cluster count}
\usage{
moments_with_jacobian(J, a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter \eqn{\alpha}{alpha}.}

\item{M}{Number of quadrature nodes for the moments, from 10 to
512 (default 80). Orders above 256 leave no room for the required
second calculation of the derivatives.}
}
\value{
A list with five components.
\itemize{
\item \code{mean} and \code{var} are the marginal moments.
\item \code{jacobian} is a two-by-two matrix. Rows \code{dM1} and \code{dV} correspond
to the mean and variance. Columns \code{da} and \code{db} correspond to
shape and rate. Multiply the columns by \code{a} and \code{b}, respectively,
to obtain the derivatives with respect to their logarithms.
\item \code{derivative_diagnostics} gives the orders, tolerances, differences,
and verification results. Check \code{status} before using the matrix.
An \code{"approximate"} result is for inspection only.
\item \code{conditioning} describes sensitivity to numerical error on the
original (\code{raw}) and log (\code{solver}) scales. Its \code{status} uses the
log scale. If the derivatives fail verification, \code{status} is
\code{"unverified"} and \code{computed_status} retains the numerical
classification, except for confirmed singularity at \code{J = 1} or 2.
}
}
\description{
At a fixed number of units \code{J}, calculate the marginal mean and
variance of the number of occupied clusters, \eqn{K_J}. The Jacobian
shows how these moments change as the Gamma shape or rate changes
with the other parameter held fixed.
}
\details{
Write \eqn{M_1 = E[K_J]} and \eqn{V = \mathrm{Var}(K_J)}{V = Var(K_J)}. Given
\eqn{\alpha}{alpha}, let \eqn{\kappa}{kappa} and \eqn{v} denote the conditional
mean and variance. The calculation uses finite sums for these
quantities and adds the two nonnegative contributions
\eqn{E[v]} and \eqn{\mathrm{Var}(\kappa)}{Var(kappa)} to obtain the variance.

Let \eqn{h} be a bounded function of \eqn{\alpha}{alpha} that does
not depend on shape or rate. For \eqn{\theta}{theta} equal to \eqn{a}
or \eqn{b}, write \eqn{s_\theta}{s_theta} for the Gamma score.
Differentiating under the integral gives the usual score identity
\deqn{\partial_\theta E[h(\alpha)] = E[h(\alpha)s_\theta(\alpha)].}{d E[h(alpha)]/d theta = E[h(alpha) * s_theta(alpha)].}
Lee (in press, online supplement C) applies this identity to the
conditional count moments to obtain
\deqn{\partial_\theta M_1 = E[(\kappa - 1)s_\theta],}{d M_1/d theta = E[(kappa-1) * s_theta],}
\deqn{\partial_\theta V =
 E[(v + \kappa^2 - 1)s_\theta] - 2 M_1\partial_\theta M_1.}{d V/d theta = E[(v+kappa^2-1) * s_theta] - 2*M_1 * d M_1/d theta.}
The conditional mean and raw second moment tend to one as \eqn{\alpha}{alpha} tends to
zero. Subtracting one leaves the derivatives unchanged because the
score has mean zero. It reduces the effect of the logarithm in
\code{\link[=score_a]{score_a()}} near zero.
}
\section{Numerical checks}{

The first score calculation uses \code{M_score = max(M, 80)} nodes.
The second uses twice that many. The function returns the second
Jacobian when available. If the second order exceeds 512, it returns
the first Jacobian with \code{M_verification = NA} and \code{status = "approximate"}.

For \code{"converged"}, corresponding derivatives \code{x} and \code{y} must differ
by at most \code{5e-5 + 2e-3 * max(abs(x), abs(y))} on both parameter
scales. \code{\link[=exact_K_moments]{exact_K_moments()}} checks the moments and can supply them
from its alternative integration method.

Both score calculations must also agree with five-point differences
of moments obtained by independent integration. The steps in log
shape and log rate are 0.004 and 0.002. Estimated uncertainty
includes the change with step size and propagated integration errors.

For \code{J >= 3}, the derivative of variance with respect to log shape
at fixed mean must be negative in all three calculations. For the
independent slope \eqn{s} and uncertainty \eqn{u}, set
\eqn{T = 0.1(|s| - u)}. Each score slope must differ from \eqn{s}
by at most \eqn{T - u}, with \eqn{0 < u \le T/10}{0 < u <= T/10}. Both log-scale
matrices must have the same conditioning classification throughout
the reference interval for the reciprocal condition number. This
interval uses singular-value perturbation bounds and the estimated
numerical errors. At \code{J = 1} and \code{J = 2} the required ranks are zero
and one, respectively. Neither case identifies both Gamma parameters.
}

\examples{
z <- moments_with_jacobian(J = 50, a = 2, b = 1)
c(mean = z$mean, variance = z$var)
z$derivative_diagnostics$status
z$conditioning$status
z$jacobian
z$jacobian["dM1", "da"]  # Local slope of the mean with respect to shape

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=exact_K_moments]{exact_K_moments()}}, \code{\link[=score_a]{score_a()}}, \code{\link[=score_b]{score_b()}},
\code{\link[=verify_jacobian]{verify_jacobian()}}, \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.
}
