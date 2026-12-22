% Please edit documentation in R/08_weights_w1.R
\name{wmax_tail_bounds}
\alias{wmax_tail_bounds}
\title{Bound the probability that any component exceeds a given share}
\usage{
wmax_tail_bounds(threshold, alpha = NULL, a = NULL, b = NULL)
}
\arguments{
\item{threshold}{One population share between zero and one, inclusive.}

\item{alpha}{Fixed positive concentration. Omit this argument when
specifying a Gamma prior.}

\item{a, b}{Positive Gamma shape and rate. Supply both by name in
place of \code{alpha} to average over the concentration.}
}
\value{
A \code{wmax_tail_bounds} object. Read \code{lower_bound} and
\code{upper_bound} as limits on the probability. The field
\code{size_biased_tail} gives \eqn{q_t}. Printing displays both the
interval and the size-biased probability.

At interior thresholds, the calculation rounds the limits outward
to allow for floating-point error. The log fields give the formulas
before this adjustment. The label \code{exact_log_bounds} refers to
the formulas. Rounding can still vary across systems.
}
\description{
Use the tail probability for a randomly selected unit to bound the
probability that the largest population weight exceeds \code{threshold}.
The bounds apply at a fixed concentration and under a Gamma prior.
}
\details{
Let \eqn{q_t} be the probability that a randomly chosen unit belongs
to a component of weight greater than \eqn{t}. Whenever at least one
component exceeds \eqn{t}, the combined weight of such components
is between \eqn{t} and one. Otherwise it is zero. Thus, for
\eqn{0<t<1},
\deqn{q_t \leq \Pr(W_{\max}>t) \leq \min(1,q_t/t).}{q_t <= Pr(W_max > t) <= min(1,q_t/t).}
At zero and one the bounds coincide.
}
\examples{
b <- wmax_tail_bounds(0.4, alpha = 1)
b[c("lower_bound", "upper_bound", "size_biased_tail")]
wmax_tail_bounds(0.5, a = 2, b = 1)

}
\seealso{
Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
\code{\link[=density_w1]{density_w1()}},
\code{\link[=mean_w1]{mean_w1()}},
\code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}},
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}},
\code{\link[=quantile_w1]{quantile_w1()}},
\code{\link[=summary_w1]{summary_w1()}},
\code{\link[=var_w1]{var_w1()}}
}
\concept{functions for component weights}
\concept{weights_w1}
