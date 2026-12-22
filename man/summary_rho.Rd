% Please edit documentation in R/09_weights_rho.R
\name{summary_rho}
\alias{summary_rho}
\title{Summarize the prior probability of sharing a cluster}
\usage{
summary_rho(
  a,
  b,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{a}{Positive, finite shape of the Gamma prior.}

\item{b}{Positive, finite rate of the Gamma prior.}

\item{M}{Number of Gauss-Laguerre nodes, an integer from 1 to 512.
The default is 80. Use at most 256 to allow a higher-order check.}

\item{M_verify}{Number of nodes for the check, an integer from
\code{max(2 * M, M + 40)} to 512. The default uses the lower limit
if available. For \code{M > 256}, leave this argument \code{NULL} and
\code{strict = FALSE} to inspect an unverified calculation.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for comparing the moments. The defaults are \code{1e-10} and \code{1e-8}.}

\item{strict}{If \code{TRUE}, stop when the check is unavailable or the
moments cannot be verified. By default the function warns and
returns the unverified summary for inspection.}
}
\value{
A \code{rho_summary} list. The marginal \code{mean}, \code{var}, \code{sd} and
\code{cv} describe \eqn{\rho}{rho}. The list \code{params} holds the Gamma shape
and rate. The list \code{alpha_prior} gives the mean, standard deviation
and coefficient of variation of the concentration.

The list \code{conditional_at_alpha_mean} gives \code{alpha = a / b} and the
conditional mean and variance of \eqn{\rho}{rho} at that concentration.
These entries are \code{NA} if the prior mean cannot be represented as
a finite, positive number.

Check \code{status}, \code{verified} and \code{usable} before using the results.
For \code{"approximate"} both flags are \code{FALSE}. Read \code{message} and
examine \code{verification} for each moment. The field \code{method} names
the calculation and \code{provenance$evidence} retains the comparisons.
The fields \code{estimand}, \code{label} and \code{units} identify the probability.
These checks concern numerical accuracy. The plausibility of the
probability depends on the study.
}
\description{
Given the population weights, \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2} is the
probability that two independent draws belong to the same cluster.
Summarize its variation over the weights and the Gamma prior on
the concentration. Compare this with fixing the concentration at
its prior mean.
}
\details{
The function compares quadrature results at two orders and checks
them against a Gamma Laplace integral. If quadrature fails, a separate
integration over \eqn{\log\alpha}{log(alpha)} must confirm the Laplace result
before it can be used. For each comparison, the tolerance is at most
\code{1e-10}. The checks also account for numerical uncertainty and limit
relative discrepancies for small moments.
}
\examples{
s <- summary_rho(a = 2, b = 1, strict = TRUE)
s[c("status", "verified", "usable")]
c(mixed = s$mean, fixed = s$conditional_at_alpha_mean$mean)

}
\seealso{
\code{\link[=mean_rho]{mean_rho()}}, \code{\link[=var_rho]{var_rho()}}, \code{\link[=summary_w1]{summary_w1()}}
}
