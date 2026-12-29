% Please edit documentation in R/21_dual_anchor_hard.R
\name{DPprior_dual_hard}
\alias{DPprior_dual_hard}
\title{Fit a prior subject to a limit on a population weight}
\usage{
DPprior_dual_hard(
  fit,
  constraint = list(metric = "wsb_tail", threshold = 0.5, relation = "<=", bound = 0.3),
  constraint_tol = list(abs = 1e-06, rel = 1e-06),
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  log_bounds = .LOG_BOUNDS_DEFAULT,
  control = list(),
  allow_approximate = FALSE,
  ...,
  M_v = NULL
)
}
\arguments{
\item{fit}{The original count fit, for example from \code{\link[=DPprior_fit]{DPprior_fit()}}.
Use a complete, verified and usable A2 fit with positive Gamma shape
and rate. A fit with scope \code{"fit_only"} qualifies if all three flags
are true. A fit with failed diagnostics does not. Start each comparison
from the original count fit, even after a previous weight adjustment.}

\item{constraint}{A named list giving the \code{metric}, \code{relation} and
\code{bound}. By default a randomly drawn unit may have at most a 0.30
probability of belonging to a component with more than half the
population weight. See Details for the other choices.}

\item{constraint_tol}{A named list of absolute (\code{abs}) and relative
(\code{rel}) tolerances. Each ranges from 0 to \code{1e-6} and defaults to \code{1e-6}.}

\item{M}{Number of Gauss-Laguerre nodes for fitting, an integer from
10 to 256. The default is 80.}

\item{M_verify}{Number of nodes for verification, from
\code{max(2 * M, M + 40)} to 512. The default is this lower limit.}

\item{log_bounds}{Two increasing finite limits for both the log shape
and log rate. The defaults are -15 and 15. Both starting values
on the log scale must fall within these limits.}

\item{control}{Named list of optional settings for the search
(\code{maxit}, \code{scan_points}, \code{scan_keep}, \code{profile_starts}, \code{root_tol},
\code{optim_reltol}, \code{penalty}, \code{boundary_tol}). The remaining
settings control verification (\code{verification_abs_tol},
\code{verification_rel_tol}) and perturbation checks (\code{perturbation_step},
\code{perturbation_abs_tol}).}

\item{allow_approximate}{If \code{TRUE}, return an approximate solution for
inspection, including a feasible point for which the optimizer did
not establish convergence. It remains unusable. The default is to
signal an error for such a result.}

\item{...}{Must be empty. Supplying \code{lambda} here gives an input error.
For a trade-off, use \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}.}

\item{M_v}{Deprecated name for \code{M_verify}. Supply the order only once.}
}
\value{
A \code{DPprior_dual_hard} object inheriting from \code{DPprior_fit}.
The result uses \code{dpprior.result/2}. Compare \code{achieved$K} with
\code{target$K$implied} and read the fitted weight statistic in
\code{achieved$weight$value}. The \code{constraint} list
reports the direction, residual, tolerance and result of the check.
An error reporting infeasibility, uncertain feasibility or an
approximate solution carries the result in \code{condition$result}.
Failure to find a feasible point alone leaves feasibility unresolved.
}
\description{
Fit a Gamma prior for the concentration parameter under one weight
restriction. The fit seeks to keep the mean and variance of the occupied
cluster count as close as possible to their targets under the loss
described below.
}
\details{
The size-biased weight is the population share of the component to
which a randomly drawn unit belongs. The default concerns this share.
The largest share in a sample of \code{fit$J} units answers a different
question.

Use one of the following values for \code{metric}.
\itemize{
\item \code{"wsb_tail"} gives the probability that the size-biased weight exceeds
\code{threshold}.
\item \code{"wsb_mean"} gives the expected size-biased weight.
\item \code{"wsb_quantile"} gives its quantile at \code{probability} (or \code{prob}).
\item \code{"wmax_tail_upper"} uses the upper bound from \code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
for the probability that any component exceeds \code{threshold}.
This bound can establish only an upper limit on that probability.
Asking for a lower limit with this metric raises an error.
}

Use \code{"<="} or \code{"at_most"} for an upper limit and \code{">="} or \code{"at_least"}
for a lower limit. Give \code{bound} and any required \code{threshold} or
\code{probability} as single numbers between 0 and 1, inclusive.
Most of these statistics approach 0 and 1 without reaching them, so
\code{constraint_tol} must be positive when a lower limit is 1 or an upper
limit is 0.

The loss is the sum of the squared differences between the fitted
and target count moments. Before squaring, each difference is divided
by the larger of one and the absolute value of its target. These
scales stay fixed throughout the search.

With a small rate, Gauss-Laguerre quadrature can be too inaccurate for
this search. The function searches a second time if the two orders
disagree, an independent check of the count moments fails, or a
candidate with a smaller loss fails a numerical check. A numerical
Laplace transform then replaces the quadrature during the search, and
two separate integrals over the log concentration calculate and verify
the moments at the solution. \code{computation$resources$K_integration}
records the reason and the methods. It is absent when one search was
enough.
}
\section{Reading the constraint}{

For an upper limit the residual is the fitted value minus the bound.
For a lower limit the sign is reversed. The higher-order check sets
\code{constraint$satisfied} using the residual and the tolerance
\code{abs + rel * max(abs(bound), 1e-8)}. A residual at or below that
tolerance satisfies the inequality. The comparison uses double
precision, so it cannot resolve differences near 1e-16 when the
statistic is close to one.

Read \code{scope} in \code{as.data.frame()} along with \code{complete}, \code{verified}
and \code{usable}. A verified hard fit has scope \code{"sensitivity_only"}, even
when the constraint is inactive. Use it for sensitivity analysis to
see how the weight restriction changes the prior. Verification alone
does not justify adopting it as the primary prior.

When the fitted value is at the limit, \code{constraint$active} can be true
and \code{status} can be \code{"boundary"}.
If the search reaches a limit on the log shape or log rate, a scope
of \code{boundary_review} calls for reviewing those limits before refitting.
Such a result is unusable even if the inequality is satisfied.
}

\examples{
# A count fit without diagnostics can start this sensitivity analysis.
count <- DPprior_fit(J = 20, mu_K = 5, var_K = 8, check_diagnostics = FALSE)
# Use a short search for this example.
hard <- DPprior_dual_hard(
  count, control = list(scan_points = 5L, scan_keep = 2L, profile_starts = 1L)
)
hard$constraint[c("satisfied", "active", "residual")]
as.data.frame(hard)[c("scope", "status", "complete", "verified", "usable")]
# Compare the original target of five clusters with the fitted mean
# under the default probability limit of 0.30.
c(target = count$target$K$implied$mean, fitted = hard$achieved$K$mean)

}
\seealso{
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}}

Other elicitation functions:
\code{\link[=DPprior_a1]{DPprior_a1()}},
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}},
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}},
\code{\link[=DPprior_dual]{DPprior_dual()}},
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}},
\code{\link[=DPprior_fit]{DPprior_fit()}},
\code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
\concept{elicitation}
\concept{elicitation functions}
