% Please edit documentation in R/13_error_bounds.R
\name{compute_linearization_bound}
\alias{compute_linearization_bound}
\title{Bound the error from changing the Poisson mean}
\usage{
compute_linearization_bound(J, alpha, cJ = log(J))
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{alpha}{One or more positive finite concentration parameters.}

\item{cJ}{A finite nonnegative multiplier, by default \code{log(J)}.}
}
\value{
One upper bound on total variation distance per value of \code{alpha}.
}
\description{
A1 replaces the conditional mean \eqn{\lambda = E(K_J - 1 \mid \alpha)}{lambda = E(K_J - 1 | alpha)}
by \eqn{\lambda' = \alpha c_J}{lambda' = alpha c_J}. This step compares two Poisson laws.
}
\details{
Let \eqn{P} and \eqn{Q} be the Poisson laws with means \eqn{\lambda}{lambda}
and \eqn{\lambda'}{lambda'}, respectively. For positive finite means,
\eqn{D(P \,\Vert\, Q) = \lambda \log(\lambda/\lambda')+\lambda'-\lambda}{D(P || Q) = lambda * log(lambda/lambda') + lambda' - lambda}.
By Pinsker's inequality (Lee, online supplement, equation D.8),
\deqn{d_{\mathrm{TV}}(P,Q) \le \min\{1,\sqrt{D(P \,\Vert\, Q)/2}\}.}{d_TV(P,Q) <= min(1, sqrt(D(P || Q)/2)).}
Equal means give a bound of zero. The bound is one if a positive mean
is replaced by zero or if the replacement mean overflows.

With one unit, the count beyond the first is always zero. The default
multiplier is also zero, giving a bound of zero. For a positive \code{cJ},
the divergence equals the replacement mean. The bound is the square
root of half that mean, capped at one.
}
\examples{
\dontrun{
sapply(c(25, 50, 100, 200), function(J)
  DPprior:::compute_linearization_bound(J, alpha = 2))
}
}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=poisson_kl_divergence]{poisson_kl_divergence()}}, \code{\link[=compute_poissonization_bound]{compute_poissonization_bound()}},
\code{\link[=compute_total_tv_bound]{compute_total_tv_bound()}}
}
\keyword{internal}
