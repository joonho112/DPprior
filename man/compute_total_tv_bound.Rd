% Please edit documentation in R/13_error_bounds.R
\name{compute_total_tv_bound}
\alias{compute_total_tv_bound}
\title{Bound the A1 error at a fixed concentration}
\usage{
compute_total_tv_bound(J, alpha, cJ = log(J))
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
A1 approximates the conditional distribution of \eqn{S_J = K_J - 1}
by a Poisson law with mean \eqn{\alpha c_J}{alpha c_J}.
}
\details{
First approximate \eqn{S_J} by a Poisson variable with the same
conditional mean. Then change that mean to \eqn{\alpha c_J}{alpha c_J}.
If \eqn{B_{\mathrm{Pois}}}{B_Pois} and \eqn{B_{\mathrm{lin}}}{B_lin} bound the two
distances, the triangle inequality gives
\deqn{d_{\mathrm{TV}}(\mathcal{L}(S_J \mid \alpha),
  \mathrm{Poisson}(\alpha c_J)) \le
  \min\{1,B_{\mathrm{Pois}}+B_{\mathrm{lin}}\}.}{d_TV(Law(S_J | alpha), Poisson(alpha * c_J)) <= min(1,B_Pois+B_lin).}
Evaluating the bound at the prior mean of \eqn{\alpha}{alpha} still gives a
conditional bound. Use \code{\link[=expected_tv_bound]{expected_tv_bound()}} to average over the prior.
}
\examples{
\dontrun{
DPprior:::compute_total_tv_bound(J = 50, alpha = c(0.5, 1, 2, 5))
}
}
\seealso{
\code{\link[=compute_poissonization_bound]{compute_poissonization_bound()}}, \code{\link[=compute_linearization_bound]{compute_linearization_bound()}},
\code{\link[=expected_tv_bound]{expected_tv_bound()}}
}
\keyword{internal}
