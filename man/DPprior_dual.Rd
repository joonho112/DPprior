% Please edit documentation in R/15_dual_anchor.R
\name{DPprior_dual}
\alias{DPprior_dual}
\title{Reproduce an earlier fit to count and weight targets}
\usage{
DPprior_dual(
  fit,
  w1_target,
  lambda = 0.5,
  max_iter = 100L,
  verbose = FALSE,
  M = .QUAD_NODES_DEFAULT,
  loss_type = c("relative", "adaptive", "absolute")
)
}
\arguments{
\item{fit}{The original A2 count fit, for example from \code{\link[=DPprior_fit]{DPprior_fit()}}.
It must be complete, verified and usable. This can include a fit
with scope \code{"fit_only"}.}

\item{w1_target}{A list specifying one target for the population
weight of the component containing a randomly drawn unit. For
example, \code{list(prob = list(threshold = 0.5, value = 0.25))} targets
a probability of 0.25 that this weight exceeds 0.5. Use
\code{list(mean = 0.4)} for a mean of 0.4 or
\code{list(quantile = list(prob = 0.5, value = 0.4))} for a median of
0.4. All inputs are numbers between zero and one, inclusive.}

\item{lambda}{Weight on the count loss, between 0 and 1. The default
is 0.5. At zero, only departures from the weight target count. At
one, the function returns the original Gamma parameters without
checking them again.}

\item{max_iter}{Positive integer giving the iteration limit for the
primary optimizer. The second optimizer can take twice as many
iterations.}

\item{verbose}{If \code{TRUE}, print progress during fitting.}

\item{M}{Number of Gauss-Laguerre nodes for computing moments, an
integer from 1 to 512. The default is 80.}

\item{loss_type}{With \code{"relative"} (the default), divide each error
in the count moments by its target before squaring. With
\code{"absolute"}, square the errors directly. With \code{"adaptive"},
rescale the relative count loss and the squared weight error
using the original count fit and a preliminary fit to the weight
target alone. Both relative and adaptive loss require a positive
target variance.}
}
\value{
A \code{DPprior_fit} object (\code{dpprior.result/2}) with mode
\code{"dual_legacy"} and status \code{"approximate"}. In \code{as.data.frame()},
\code{scope} is \code{"history_only"} and both \code{verified} and \code{usable} are
\code{FALSE}. This holds even if the optimizer converged. Inspect
\code{legacy$losses} for the losses and scales, \code{computation} for the
optimization and \code{provenance$legacy} for the deprecation details.
The \code{dual_anchor} field remains available for older code only.
}
\description{
Use this deprecated function to reproduce an analysis that used the
earlier loss. It penalizes departures on either side of the specified
weight target. A successful optimization gives no assurance that a
probability lies below a proposed limit. Each valid call issues a
\code{dpprior_dual_legacy_warning}.
}
\details{
For a new analysis, start again from the original count fit.
Use \code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}} to impose an inequality. To allow a
departure from the weight target, use \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}} with
a positive \code{lambda}. Its scales are fixed by the targets, so the
same \code{lambda} can give a different result. The example in
\code{\link[=dual_anchor_diagnostics]{dual_anchor_diagnostics()}} compares such a fit with its starting
point.
}
\examples{
# For a new comparison, use the current soft target and inspect its scope.
count <- DPprior_fit(J = 50, mu_K = 5, var_K = 10)
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.25)
soft <- DPprior_dual_soft(count, target = goal, lambda = 0.5)
as.data.frame(soft)[c("status", "scope", "verified", "usable")]

}
\seealso{
Other elicitation functions:
\code{\link[=DPprior_a1]{DPprior_a1()}},
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}},
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}},
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}},
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}},
\code{\link[=DPprior_fit]{DPprior_fit()}},
\code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
\concept{elicitation}
\concept{elicitation functions}
