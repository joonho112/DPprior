% Please edit documentation in R/14_diagnostics.R
\name{DPprior_diagnostics}
\alias{DPprior_diagnostics}
\title{Check the prior implied by a fit}
\usage{
DPprior_diagnostics(
  fit,
  thresholds = c(0.5, 0.9),
  warning_policy = NULL,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  allow_approximate = FALSE
)
}
\arguments{
\item{fit}{A \code{DPprior_fit} object with a parameter pair. A plain
list is not accepted. For a version 1.1 fit, refit from the
original targets before running new diagnostics.}

\item{thresholds}{Keep \code{c(0.5, 0.9)} for the printed and tabulated
probabilities. For other cutoffs use \code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}}.}

\item{warning_policy}{By default, no rule is applied. To specify a
rule, supply a named list with exactly the following entries
in this order.
\itemize{
\item \code{estimand} is \code{"W_SB"} for the size-biased weight or \code{"W_max"}
for the largest population weight.
\item \code{direction} is \code{"above"} or \code{"below"}.
\item \code{weight_threshold} is a population weight strictly between
zero and one.
\item \code{action_threshold} is a probability from zero to one.
}}

\item{M_verify}{Number of nodes for verification, at least
\code{max(2 * M, M + 40)} and at most 512. Here \code{M} is the selected
order in the fit, or 80 for A1. By default the function reuses a
sufficient verification order from the fit or takes the minimum.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances.
Their defaults, \code{1e-10} and \code{1e-8}, are also their upper limits.}

\item{allow_approximate}{If \code{TRUE}, return an approximate result for
inspection when verification falls short. By default this raises
a \code{dpprior_diagnostics_approximation_error} with the result in the
condition's \code{result} field. Other errors can still stop the calculation.}
}
\value{
A \code{DPprior_diagnostics} object. Use \code{summary()} for a one-row
table. Check its \code{scope} as well as \code{complete}, \code{verified}, and
\code{usable}. A \code{"conditional_only"} result describes the supplied
parameters without establishing that the original fit succeeded.

In \code{diagnostics}, the components \code{alpha}, \code{K}, \code{weights}, and
\code{coclustering} give the four sets of checks. \code{K$pmf} starts at
one occupied cluster. With a rule, \code{policy_results[[1]]$outcome}
records the decision and \code{warnings} contains any warning text.
\code{computation$resources$diagnostic_evidence} records the original
checks, the methods used for calculation and verification, and
uncertainty in discrete summaries. Quadrature orders refer to
the requested Laguerre rules even when another method was used.
}
\description{
For the fitted Gamma prior, examine the concentration parameter,
the number of occupied clusters among \code{J} units, the weight of a
random unit's component, and the probability that two independent
draws share a component given the weights. The function recomputes
these quantities and checks the numerical results.
}
\details{
\code{\link[=upgrade_DPprior_object]{upgrade_DPprior_object()}} converts a version 1.1 fit for historical
inspection (\code{scope = "history_only"}). For A2-MN and A2-KL, the
converted fit has \code{parameters = NULL}, so this function stops with
an error. For A1, the \code{usable} column in \code{as.data.frame(fit)}
remains \code{FALSE} even if \code{recorded_usable} is \code{TRUE}. Diagnostics
on a retained A1 pair have scope \code{"conditional_only"}. A direct A1
fit without saved count moments also lacks a parameter pair after
conversion with \code{verify = FALSE}.

For \code{"W_SB"}, consider the probability that a random unit belongs
to a component whose population weight exceeds \code{weight_threshold}.
The function warns if this probability is strictly above or below
\code{action_threshold}, as specified by \code{direction}. Equality never
triggers a warning. Both directions use the same upper tail.

A \code{"W_max"} rule concerns the probability that any component
exceeds the weight threshold. Its outcome here is always
\code{"indeterminate"}, even if the other checks pass. For a separate
calculation, see \code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}}
or \code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}. Neither rule concerns the observed fraction
of units in the largest sample cluster.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
rule <- list(estimand = "W_SB", direction = "above",
             weight_threshold = 0.5, action_threshold = 0.3)
# The probability is about 0.48. Display the expected warning.
tryCatch(DPprior_diagnostics(fit, warning_policy = rule),
         dpprior_diagnostic_policy_warning = conditionMessage)

rule$estimand <- "W_max"
d <- DPprior_diagnostics(fit, warning_policy = rule)
d$diagnostics$policy_results[[1]]$outcome

}
\seealso{
\code{\link[=summary.DPprior_diagnostics]{summary.DPprior_diagnostics()}}, \code{\link[=print.DPprior_diagnostics]{print.DPprior_diagnostics()}}.

Other diagnostics:
\code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}},
\code{\link[=compute_error_landscape]{compute_error_landscape()}},
\code{\link[=compute_weight_diagnostics]{compute_weight_diagnostics()}}
}
\concept{diagnostics}
