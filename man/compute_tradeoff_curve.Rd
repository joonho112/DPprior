% Please edit documentation in R/22_dual_anchor_soft.R
\name{compute_tradeoff_curve}
\alias{compute_tradeoff_curve}
\title{Compare priors fitted with different weights on the cluster count}
\usage{
compute_tradeoff_curve(
  J,
  K_target,
  w1_target = NULL,
  lambda_seq = seq(0.1, 1, by = 0.1),
  max_iter = 100L,
  M = .QUAD_NODES_DEFAULT,
  verbose = FALSE,
  loss_type = NULL,
  target = NULL,
  M_verify = NULL,
  log_bounds = .LOG_BOUNDS_DEFAULT,
  control = list(),
  allow_approximate = TRUE
)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 2 to 500.
The target moments must identify a feasible Gamma prior. Two units
provide only one independent count probability.}

\item{K_target}{Named list with \code{mu_K} and \code{var_K}, the target mean
and variance of the number of occupied clusters among the \code{J} units.}

\item{w1_target}{Older spelling of a size-biased weight target, with
one of \code{prob}, \code{mean} or \code{quantile} as in \code{\link[=DPprior_dual]{DPprior_dual()}}. The curve
translates this to a two-sided target with fixed count scales.}

\item{lambda_seq}{Distinct positive numbers up to one. The default
uses ten values from 0.1 to 1 in increments of 0.1. At each point
\code{1 - lambda} must differ numerically from one.}

\item{max_iter}{Iteration limit for the first optimizer at each point,
from 1 to 100000. See \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}} for the second optimizer.}

\item{M}{Number of Gauss-Laguerre nodes for fitting, from 10 to 256.
The default is 80.}

\item{verbose}{If \code{TRUE}, report each value of \code{lambda} as it is fitted.}

\item{loss_type}{Deprecated. Only \code{NULL} is accepted.}

\item{target}{A named list specifying the weight statistic, relation
and value as in \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}. Supply exactly one of
\code{target} and \code{w1_target}.}

\item{M_verify}{Number of nodes for verification, from
\code{max(2 * M, M + 40)} to 512. The default is this lower limit.}

\item{log_bounds, control}{Log scale limits for the two Gamma parameters
and optional settings passed to \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}.}

\item{allow_approximate}{If \code{TRUE} (the default), allow an approximate
fit to be returned for inspection. An approximate fit cannot supply
starting values for a subsequent fit.}
}
\value{
A \code{dpprior_tradeoff_curve} data frame with one row per
requested \code{lambda} in increasing order. The columns \code{mu_K}, \code{var_K}
and \code{achieved_weight} report fitted values. Inspect \code{status},
\code{verified} and \code{usable} before comparing them. Failed points stay in
the table with \code{NA} for unavailable quantities. The \code{fits} and
\code{conditions} attributes are lists indexed by \code{point_id}. Check
\code{as.data.frame()} on an individual fit for its scope. The
\code{metadata} attribute includes the targets and evaluation order.
}
\description{
Fit the same count and population weight targets at several values
of \code{lambda}. Compare how much the count moments change as the fitted
weight statistic moves toward its target. The choice of \code{lambda}
depends on which departures matter in the study.
}
\details{
The function first fits the count moments with \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.
It evaluates the requested values from largest to smallest, using
the most recent verified and usable parameters as starting values.
The count target stays fixed. Changing the grid can change the
starting values, so a single fit at the same \code{lambda} can differ
slightly. Each fit is compared with a grid of other parameters as
described in \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}. No value is automatically selected.
}
\examples{
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.25)
path <- compute_tradeoff_curve(
  J = 50, K_target = list(mu_K = 5, var_K = 10), target = goal,
  lambda_seq = c(0.3, 0.5, 1)
)
path[c("lambda", "status", "verified", "usable")]
path[path$verified & path$usable,
     c("lambda", "mu_K", "var_K", "achieved_weight")]

}
\seealso{
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}}, \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}
}
