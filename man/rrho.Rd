% Please edit documentation in R/09_weights_rho.R
\name{rrho}
\alias{rrho}
\title{Simulate the prior probability of sharing a cluster}
\usage{
rrho(
  n,
  a,
  b,
  n_sticks = 500L,
  remainder_tol = 1e-10,
  max_sticks = 100000L,
  strict = TRUE
)
}
\arguments{
\item{n}{Positive integer giving the number of simulated probabilities.}

\item{a}{Positive, finite shape of the Gamma prior.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{n_sticks}{Minimum number of weights per draw, an integer from
10 to \code{max_sticks}. The default is 500.}

\item{remainder_tol}{Tolerance for the contribution of omitted
weights, greater than zero and at most one. The default is \code{1e-10}.}

\item{max_sticks}{Maximum number of weights per draw, an integer
from \code{n_sticks} to 10000000. The default is 100000.}

\item{strict}{If \code{TRUE} (the default), stop at the first draw that
reaches \code{max_sticks} without meeting the tolerance. The error
\code{dpprior_rho_truncation_error} records the draw and its bound.
With \code{FALSE} the function retains the partial sums for inspection.}
}
\value{
A numeric vector of \code{n} partial sums. Its \code{"rrho_diagnostics"}
attribute records the method and tolerance. It gives
\code{sticks_used}, \code{remainder_bounds} and
\code{log_remainder_bounds} in draw order. A positive bound too small
to represent is rounded up to the smallest positive double.

The status is \code{"converged"} when every draw meets the tolerance.
Otherwise, with \code{strict = FALSE} the status is \code{"approximate"},
\code{verified} and \code{usable} are \code{FALSE} and \code{failed_indices} gives the
positions of the draws that missed the tolerance, starting at one.
}
\description{
Draw population weights under a Dirichlet process with a Gamma
prior on its concentration. Each draw gives an approximation to
\eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2}, the probability that two independent draws
from that population belong to the same cluster.
}
\details{
For each simulation, draw \eqn{\alpha}{alpha} from the Gamma prior and
then draw independent \eqn{V_h} from \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}.
Starting with \eqn{R_0=1}, set \eqn{w_h=R_{h-1}V_h}{w_h = R_(h-1) * V_h} and
\eqn{R_h=R_{h-1}(1-V_h)}{R_h = R_(h-1) * (1-V_h)} for \eqn{h=1,2,\ldots}{h=1,2,...}.

After \eqn{H} weights, the omitted contribution satisfies
\deqn{0\leq \rho-\sum_{h=1}^H w_h^2 \leq R_H^2.}{0 <= rho - sum(h=1,...,H) w_h^2 <= R_H^2.}
Once \code{n_sticks} weights have been included, the function continues
until this upper bound meets the tolerance or it reaches \code{max_sticks}.
The bound applies to each partial sum. Monte Carlo error in the
average of the draws depends on the number of simulations.
}
\examples{
set.seed(42)
rho <- rrho(1000, a = 2, b = 1)
info <- attr(rho, "rrho_diagnostics")
info[c("status", "max_remainder_bound")]

# Compare a simulated mean and its Monte Carlo standard error with the integral.
c(simulated = mean(rho), mcse = sd(rho) / sqrt(length(rho)),
  integrated = mean_rho(a = 2, b = 1))

}
\seealso{
\code{\link[=mean_rho]{mean_rho()}}, \code{\link[=rw1]{rw1()}}
}
