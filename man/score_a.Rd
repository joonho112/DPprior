% Please edit documentation in R/07_jacobian.R
\name{score_a}
\alias{score_a}
\title{Differentiate the Gamma log density with respect to shape}
\usage{
score_a(alpha, a, b)
}
\arguments{
\item{alpha}{One or more positive, finite values of the concentration
parameter.}

\item{a, b}{Positive, finite Gamma shape and rate, respectively.}
}
\value{
A numeric vector of the same length as \code{alpha}. A nonfinite
score raises an error.
}
\description{
Evaluate the derivative at each value of the concentration parameter
\code{alpha}, holding the rate \code{b} fixed.
}
\details{
For the Gamma density
\deqn{g_{a,b}(\alpha) =
  \frac{b^a}{\Gamma(a)}\alpha^{a-1}e^{-b\alpha},}{g_(a,b)(alpha) = b^a/Gamma(a) * alpha^(a-1) * exp(-b*alpha),}
the shape score is
\deqn{s_a(\alpha) = \frac{\partial}{\partial a}\log g_{a,b}(\alpha)
  = \log b - \psi(a) + \log\alpha,}{s_a(alpha) = d log g_(a,b)(alpha)/da = log b - psi(a) + log(alpha),}
where \eqn{\psi}{psi} is the digamma function. Multiply the score by
\code{a} for the derivative with respect to \code{log(a)}.

The score has expectation zero under this Gamma distribution. Direct
quadrature of the score can converge slowly because of the logarithm
near zero, especially for small \code{a}. \code{\link[=moments_with_jacobian]{moments_with_jacobian()}} centers
the conditional moments at their limits as \code{alpha} approaches zero
and checks the derivatives at a higher order when possible.
}
\examples{
alpha <- c(0.5, 1, 2, 5)
score_a(alpha, a = 2, b = 1)
h <- 1e-5
log_density <- function(a) dgamma(alpha, shape = a, rate = 1, log = TRUE)
(log_density(2 + h) - log_density(2 - h)) / (2 * h)

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=score_b]{score_b()}} for the rate derivative.
}
