% Please edit documentation in R/08_weights_w1.R
\name{prob_wmax_exceeds}
\alias{prob_wmax_exceeds}
\title{Probability that any component exceeds a given population share}
\usage{
prob_wmax_exceeds(
  threshold,
  alpha = NULL,
  a = NULL,
  b = NULL,
  method = c("auto", "deterministic", "bounds", "monte_carlo"),
  rel_tol = 1e-10,
  abs_tol = 1e-12,
  subdivisions = 1000L,
  n = 250000L,
  seed = NULL,
  conf_level = 0.95,
  max_sticks = 100000L,
  warn_low_successes = TRUE
)
}
\arguments{
\item{threshold}{One population share between zero and one, inclusive.}

\item{alpha}{Fixed positive concentration. Omit this argument when
specifying a Gamma prior.}

\item{a, b}{Positive Gamma shape and rate. Supply both by name in
place of \code{alpha} to average over the concentration.}

\item{method}{Use \code{"auto"} (the default) or \code{"deterministic"} for
integration at thresholds of at least 0.5. Both return bounds alone
below 0.5. Use \code{"bounds"} to request only the bounds, or
\code{"monte_carlo"} to simulate the largest weight.}

\item{rel_tol, abs_tol}{Positive relative and absolute integration
tolerances, at most \code{1e-10} and \code{1e-12}, respectively.}

\item{subdivisions}{Maximum number of integration subintervals,
an integer of at least 100.}

\item{n}{Positive integer number of Monte Carlo draws, by default
250,000.}

\item{seed}{Nonnegative integer required for simulation at an interior
threshold. The function restores the previous random number state.}

\item{conf_level}{Confidence level for Monte Carlo sampling error,
strictly between zero and one.}

\item{max_sticks}{Positive integer limit on the number of weights
generated for each draw.}

\item{warn_low_successes}{If \code{TRUE}, warn when fewer than 25 draws
exceed the threshold.}
}
\value{
A \code{wmax_tail_result} object. Check \code{status}, \code{verified} and
\code{estimate_usable} before reporting \code{estimate}. For a checked
numerical estimate, \code{lower} and \code{upper} give its numerical interval.
The analytic limits \code{lower_bound} and \code{upper_bound} remain available
when \code{bounds_usable} is true. With bounds alone, \code{estimate} is \code{NA}.
See \code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}} for their interpretation.

For an interior Monte Carlo calculation, \code{verified} indicates
whether the Hoeffding interval intersected with the analytic bounds
contains the simulated proportion. The result remains approximate.
Both \code{usable} and \code{estimate_usable} are false. The printed line
\code{Verified: no} concerns the numerical estimate. Printing withholds
that estimate even when the sampling check passes.
Inspect \code{sampling} for the raw proportion, the Wilson interval and
the Hoeffding interval. These describe simulation error.
}
\description{
Estimate or bound the probability that the largest population weight
exceeds \code{threshold}. For example, at a fixed concentration of one, the
probability that some component has more than half the population
weight is \eqn{\log 2}{log 2}. The probability that a randomly chosen unit
belongs to such a component is only one half.
}
\details{
At most one component can exceed half the population weight. At or
above that threshold, the function evaluates a one-dimensional
integral. For fixed \code{alpha} it scales the integral by the size-biased
probability and checks it against a positive series. For a Gamma prior,
it averages the conditional series at two quadrature orders. The
independent values must be positive and within the analytic bounds.
The estimated absolute error cannot exceed \code{1e-8}. Both that error
and the discrepancies must be at most \code{1e-7} times the estimate.
If the checks fail, use the bounds.

Simulation generates successive weights until the remaining mass
cannot exceed the largest weight seen. If any draw remains unresolved
at \code{max_sticks}, the calculation fails. At thresholds zero and one
all methods return the probability (one and zero, respectively)
without checking simulation controls or drawing random numbers.
}
\examples{
direct <- prob_wmax_exceeds(0.5, alpha = 1)
direct[c("estimate", "size_biased_tail", "estimate_usable")]
limits <- prob_wmax_exceeds(0.4, alpha = 1)
limits[c("estimate", "lower_bound", "upper_bound", "bounds_usable")]

sim <- prob_wmax_exceeds(0.4, alpha = 1, method = "monte_carlo",
                         seed = 414, n = 5000)
sim[c("status", "verified", "estimate_usable")]
sim$sampling[c("raw_estimate", "hoeffding_interval_nested")]

}
\seealso{
Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
\code{\link[=density_w1]{density_w1()}},
\code{\link[=mean_w1]{mean_w1()}},
\code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}},
\code{\link[=quantile_w1]{quantile_w1()}},
\code{\link[=summary_w1]{summary_w1()}},
\code{\link[=var_w1]{var_w1()}},
\code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
}
\concept{functions for component weights}
\concept{weights_w1}
