% Please edit documentation in R/15_dual_anchor.R
\name{dual_anchor_diagnostics}
\alias{dual_anchor_diagnostics}
\title{Compare two priors for the cluster count and population weights}
\usage{
dual_anchor_diagnostics(fit_dual, fit_K_only = NULL, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{fit_dual}{A fit from \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}} or \code{\link[=DPprior_dual]{DPprior_dual()}}
with finite Gamma parameters. Hard constraints require a separate
check. See \code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}}.}

\item{fit_K_only}{The original count fit. By default the function
uses the count fit recorded in \code{fit_dual}. If supplied, the design
size, count target and Gamma parameters must match that fit exactly.}

\item{M}{Number of Gauss-Laguerre nodes for computing the moments
under both priors, an integer from 1 to 512. The default is 80.}
}
\value{
A seven-row data frame. \code{Metric} names the Gamma shape and
rate, the mean and variance of the occupied cluster count, the
probabilities that the size-biased weight exceeds 0.5 and 0.9,
and its mean. This weight is the population share of the component
containing a randomly drawn unit. The two thresholds are fixed
even if the fit used another threshold.

Compare \code{K_only} with \code{Dual_anchor} for each quantity. The remaining
columns give \code{dual_status}, \code{dual_scope}, \code{dual_verified} and
\code{dual_usable} for the adjusted fit. The \code{fit_state} attribute gives
the full assessment. A fit from \code{\link[=DPprior_dual]{DPprior_dual()}} retains scope
\code{"history_only"} after comparison.
}
\description{
Compare a prior fitted to the number of occupied clusters with one
that also takes a population weight target into account. The table
shows how much the mean and variance of the count changed as the
weight distribution changed.
}
\examples{
count <- DPprior_fit(J = 50, mu_K = 5, var_K = 10, M = 160)
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.25)
soft <- DPprior_dual_soft(count, goal, lambda = 0.5, M_fit = 160)
comparison <- dual_anchor_diagnostics(soft, M = 160)
comparison[1, c("dual_scope", "dual_verified", "dual_usable")]
# Compare the change in the tail probability with the change in mean count.
metrics <- c("E[K_J]", "P(W_SB > 0.5)")
comparison[comparison$Metric \%in\% metrics, c("Metric", "K_only", "Dual_anchor")]

}
