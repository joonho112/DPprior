% Please edit documentation in R/06_pmf_marginal.R
\name{pmf_K_marginal}
\alias{pmf_K_marginal}
\title{Prior probabilities for the number of occupied clusters}
\usage{
pmf_K_marginal(
  J,
  a,
  b,
  logS,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{a, b}{Positive shape and rate of the Gamma prior for the
concentration parameter \eqn{\alpha}{alpha}.}

\item{logS}{Log Stirling numbers from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, from 1 to 512. The default is 80.}

\item{M_verify}{Optional second order, at least \code{max(2 * M, M + 40)}
and at most 512. Omit it for a single, unchecked calculation.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for numerical comparisons.}

\item{strict}{If \code{TRUE}, require \code{M_verify} and stop if verification fails.}
}
\value{
A numeric vector of length \code{J + 1} whose entries sum to one.
Entry \code{k + 1} gives the probability of \code{k} clusters. The first
entry is zero. All counts from 1 through \code{J} are included.
The \code{"marginal_metadata"} attribute reports the integration method,
normalization and checks. Look for \code{status = "converged"}.
Without successful verification, a returned result is marked
\code{"approximate"}. An unsuccessful check can also give a warning.
}
\description{
Find the probability of each possible cluster count among \code{J} units,
averaging over a Gamma prior for the concentration parameter.
Use \code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}} to hold the concentration fixed instead.
}
\details{
Let \eqn{g_{a,b}}{g_(a,b)} be the Gamma density. The probability of \eqn{k}
occupied clusters is
\deqn{\Pr(K_J=k) = \int_0^\infty \Pr(K_J=k \mid \alpha)
       g_{a,b}(\alpha)\,d\alpha.}{Pr(K_J=k) = integral(0,Inf) Pr(K_J=k | alpha) * g_(a,b)(alpha) d alpha.}
The integrand uses the count distribution in Antoniak (1974, p. 1161).
The numerical calculation combines conditional probabilities on the
log scale using the nodes and weights of \code{\link[=build_gamma_quadrature]{build_gamma_quadrature()}}.

Supplying \code{M_verify} requests checks on the distribution as well as
its moments. The checks compare the two orders, including the sum of
absolute probability differences, and use a separate integral over
log concentration. A replacement integral must pass an independent
check. See \code{\link[=exact_K_moments]{exact_K_moments()}} for the limits on these calculations.
}
\examples{
logS <- compute_log_stirling(50)
p <- pmf_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
attr(p, "marginal_metadata")[c("status", "engine")]
# Compare the mean computed from the probabilities with direct integration.
m <- exact_K_moments(50, 1.5, 0.5, M_verify = 160, strict = TRUE)
c(from_pmf = sum((0:50) * p), direct = m$mean)

}
\references{
Antoniak, C. E. (1974). Mixtures of Dirichlet processes with applications
to Bayesian nonparametric problems. \emph{The Annals of Statistics},
2(6), 1152--1174. \doi{10.1214/aos/1176342871}
}
\seealso{
Other marginal count functions:
\code{\link[=K_moments]{K_moments()}},
\code{\link[=cdf_K_marginal]{cdf_K_marginal()}},
\code{\link[=exact_K_moments]{exact_K_moments()}},
\code{\link[=mode_K_marginal]{mode_K_marginal()}},
\code{\link[=quantile_K_marginal]{quantile_K_marginal()}},
\code{\link[=summary_K_marginal]{summary_K_marginal()}}
}
\concept{marginal count functions}
\concept{marginal_K}
