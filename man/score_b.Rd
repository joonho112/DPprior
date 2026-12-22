% Please edit documentation in R/07_jacobian.R
\name{score_b}
\alias{score_b}
\title{Differentiate the Gamma log density with respect to rate}
\usage{
score_b(alpha, a, b)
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
\code{alpha}, holding the shape \code{a} fixed. The rate \code{b} is the reciprocal
of the Gamma scale.
}
\details{
For a Gamma density \eqn{g_{a,b}}{g_(a,b)}, the rate score is
\deqn{s_b(\alpha) = \frac{\partial}{\partial b}\log g_{a,b}(\alpha)
  = \frac{a}{b} - \alpha.}{s_b(alpha) = d log g_(a,b)(alpha)/db = a/b - alpha.}
Multiply the score by \code{b} for the derivative with respect to \code{log(b)}.

The score has expectation zero because the Gamma mean is \eqn{a/b}.
The score is linear in \eqn{\alpha}{alpha}. A one-node Gamma quadrature
rule therefore gives zero up to rounding.
}
\examples{
alpha <- c(0.5, 1, 2, 5)
score_b(alpha, a = 2, b = 1)
integrate_gamma(function(x) score_b(x, 2, 1), a = 2, b = 1, M = 1)

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=score_a]{score_a()}} for the shape derivative, \code{\link[=moments_with_jacobian]{moments_with_jacobian()}}.
}
