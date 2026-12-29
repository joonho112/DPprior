% Please edit documentation in R/22_dual_anchor_soft.R
\name{DPprior_dual_soft}
\alias{DPprior_dual_soft}
\title{Balance the cluster count against a population weight target}
\usage{
DPprior_dual_soft(
  fit,
  target,
  lambda,
  max_iter = 100L,
  M_fit = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  log_bounds = .LOG_BOUNDS_DEFAULT,
  control = list(),
  allow_approximate = FALSE,
  start = NULL,
  ...,
  M = NULL,
  M_f = NULL,
  M_v = NULL
)
}
\arguments{
\item{fit}{The original count fit, for example from \code{\link[=DPprior_fit]{DPprior_fit()}}.
Use a complete, verified and usable A2 fit. A fit with scope
\code{"fit_only"} qualifies if all three flags are true. A fit with failed
diagnostics does not. Start each comparison from the original count
fit, even after a previous weight adjustment.}

\item{target}{A named list with \code{metric}, \code{relation} and \code{value}.
Supply a single \code{value} between 0 and 1, inclusive. Use \code{"target"}
for a two-sided loss, \code{"at_most"} or \code{"<="} for an upper target,
or \code{"at_least"} or \code{">="} for a lower target. See Details for the
additional argument required by some metrics.}

\item{lambda}{A single number greater than zero and at most one.
It must be large enough for \code{1 - lambda} to differ from one.
At one the function checks the original count fit without running
an optimizer.}

\item{max_iter}{Iteration limit for the first optimizer, from 1 to
100000. The second optimizer defaults to twice this limit.}

\item{M_fit}{Number of Gauss-Laguerre nodes for fitting, an integer
from 10 to 256. The default is 80. This is the fifth argument.}

\item{M_verify}{Number of nodes for verification, from
\code{max(2 * M_fit, M_fit + 40)} to 512. The default is this lower limit.}

\item{log_bounds}{Two increasing finite limits for both the log shape
and log rate, at least 0.002 apart. The defaults are -15 and 15.}

\item{control}{Named list of optional settings for the optimizers
(\code{primary} and \code{fallback}), search limits (\code{boundary_tol}), and
checks (\code{verification_abs_tol}, \code{verification_rel_tol},
\code{objective_abs_tol}, \code{objective_rel_tol}, \code{stationarity_step},
\code{stationarity_tol}). \code{primary} holds settings for the \code{"L-BFGS-B"}
method of \code{\link[stats:optim]{stats::optim()}}. By default \code{factr} is 10 and both
elements of \code{ndeps} are \code{1e-5}.}

\item{allow_approximate}{If \code{TRUE}, return an approximate candidate for
inspection. It remains unusable. By default such a result raises an
error.}

\item{start}{Optional positive starting values \code{c(a, b)} for the Gamma
shape and rate. Their logs must lie within \code{log_bounds}. By default
the search starts at the count fit. Omit \code{start} for \code{lambda = 1}.}

\item{...}{Must be empty. Unrecognized arguments, including arguments
for a hard constraint, raise an input error before evaluation.}

\item{M}{Alternative to \code{M_fit}. Use the exact name \code{M}.}

\item{M_f, M_v}{Deprecated names for \code{M_fit} and \code{M_verify}, respectively.
Supply each order only once.}
}
\value{
A \code{DPprior_dual_soft} object inheriting from \code{DPprior_fit}
(\code{dpprior.result/2}). Read the target in \code{target$weight}, the
fitted statistic in \code{achieved$weight$value}, and the scales,
\code{lambda} and losses in \code{tradeoff}. There is no constraint check.
Read \code{scope}, \code{status}, \code{complete}, \code{verified} and \code{usable} in
\code{as.data.frame()}. A successful, verified soft fit has scope
\code{"verified"} even if the starting count fit has scope \code{"fit_only"}.
The checks cover the count moments and the weight statistic.
For \code{lambda < 1} they also examine the slope of the loss and
compare the loss at nearby points. These checks cannot establish
a global minimum.

The soft fit leaves \code{diagnostics} empty. To obtain the probability
of each possible cluster count, run \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}} on
the soft fit.
Check that the fitted probability or other statistic meets the
study criterion. Review the search limits for \code{boundary_review}
before refitting. If calibration fails, the error can carry the
result in \code{condition$result}. Allowing an approximation cannot
recover a failed search with no candidate.
}
\description{
Fit a Gamma prior for one choice of \code{lambda}. A larger \code{lambda} gives
more weight to the mean and variance of the occupied cluster count.
Compare the fitted count moments and weight statistic with all three
targets to judge the compromise.
}
\details{
The size-biased weight is the population share of the component
containing a randomly drawn unit. Use \code{"wsb_mean"} for its mean,
\code{"wsb_quantile"} with \code{probability} (or \code{prob}) for a quantile, or
\code{"wsb_tail"} with \code{threshold} for the probability of exceeding that
share. For \code{"wmax_tail_upper"}, the statistic is an upper bound on
the probability that any component exceeds \code{threshold}. Supply the
threshold or probability as one number in the closed unit interval.

The count loss sums two squared errors. Divide the error in each
moment by the larger of one and the absolute value of its target
before squaring. These scales stay fixed. The weight loss is the
squared difference between the fitted statistic and \code{value}. For
a one-sided target, only departures in the undesired direction
contribute to this loss.

The objective is \code{lambda * K_loss + (1 - lambda) * weight_loss}.
Even a verified result may miss a one-sided target. Use
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}} when an inequality must hold.

The optimizers improve one starting point at a time. After the search
the function compares the loss with values on a wide grid of
shapes and rates. If it finds a smaller loss elsewhere, it searches again
from there and keeps the better fit. \code{computation$attempts} records the
starting values.

If Gauss-Laguerre quadrature is not accurate enough, the function
searches a second time with other integrals, as described in
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}}.

The smallest loss can belong to a fixed concentration, which no
finite shape and rate describe. This is most common with a small
\code{lambda}. The search then usually stops at the upper limit in
\code{log_bounds}, with status \code{"boundary"}. The function compares the
result with a concentration fixed at the ratio of shape to rate. The
result is usable if the shape is at least 10,000, neither parameter is
at the lower limit, the weight statistic changes by at most 1e-4, and
each count moment changes by at most 1e-4 of its scale in the loss.
\code{computation$termination$boundary_reason} is then
\code{"fixed_concentration"}.
Such a prior leaves almost no uncertainty about the concentration, so
the data can hardly change it. Use a larger \code{lambda} if the
concentration should be learned from the data.
}
\examples{
count <- DPprior_fit(J = 50, mu_K = 5, var_K = 10, M = 160)
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.25)
soft <- DPprior_dual_soft(count, goal, lambda = 0.5, M_fit = 160)
as.data.frame(soft)[c("scope", "complete", "verified", "usable")]
# How far did the fit move toward 0.25, and what happened to the mean?
as.data.frame(soft)[c("weight_achieved_value", "achieved_mu_K")]

}
\seealso{
\code{\link[=compute_tradeoff_curve]{compute_tradeoff_curve()}}, \code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}}

Other elicitation functions:
\code{\link[=DPprior_a1]{DPprior_a1()}},
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}},
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}},
\code{\link[=DPprior_dual]{DPprior_dual()}},
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}},
\code{\link[=DPprior_fit]{DPprior_fit()}},
\code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
\concept{elicitation}
\concept{elicitation functions}
