% Please edit documentation in R/16_DPprior_fit.R
\name{DPprior_fit}
\alias{DPprior_fit}
\title{Fit a Gamma prior for the concentration parameter}
\usage{
DPprior_fit(
  J,
  mu_K = NULL,
  var_K = NULL,
  confidence = c("medium", "low", "high"),
  method = c("A2-MN", "A1", "A2-KL"),
  target_pmf = NULL,
  check_diagnostics = TRUE,
  warn_dominance = NULL,
  M = .QUAD_NODES_DEFAULT,
  verbose = FALSE,
  warning_policy = NULL,
  a1_projection = c("error", "nearest"),
  cv_K = NULL,
  K_interval = NULL,
  target_K = NULL,
  ...
)
}
\arguments{
\item{J}{Number of units to be clustered, up to 500. Use the same
\code{J} as in \code{target_K}. At least three units are needed to identify
both Gamma parameters from the cluster count.}

\item{mu_K, var_K}{Target mean and variance of the number of occupied
clusters. If only the mean is supplied, \code{confidence = "medium"}
determines the variance.}

\item{confidence}{One of \code{"low"}, \code{"medium"}, or \code{"high"}. These multiply
\code{mu_K - 1} by 5, 2.5, or 1.5, respectively, to obtain the target
variance. Omit this argument when specifying uncertainty another way.}

\item{method}{Use \code{"A2-MN"} to match moments, \code{"A1"} for approximate
starting values, or \code{"A2-KL"} to fit a distribution. If the target
contains a probability mass function, only \code{"A2-KL"} applies.}

\item{target_pmf}{Probabilities for counts 1 through \code{J}.
See \code{\link[=DPprior_target_K]{DPprior_target_K()}} for allowed forms.}

\item{check_diagnostics}{If \code{TRUE}, also check the implied distributions
of the concentration parameter, the count, and the weights.}

\item{warn_dominance}{Deprecated. Use \code{warning_policy} instead.}

\item{M}{Number of quadrature nodes, an integer of at least 10 (default
80). For either A2 method or when requesting diagnostics, use at most
256. Verification requires at least \code{max(2 * M, M + 40)} nodes and
allows at most 512. Specifying \code{M} disables the automatic retry below.}

\item{verbose}{If \code{TRUE}, print progress during fitting.}

\item{warning_policy}{Optional list with exactly four entries in this
order. Name them \code{estimand}, \code{direction}, \code{weight_threshold}, and
\code{action_threshold}. See \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}} for the allowed
values. The rule requires \code{check_diagnostics = TRUE}. For older
calls using \code{threshold} in place of \code{weight_threshold}, this function
accepts the four entries in any order. For the direction printed
in a warning, see Interpreting warnings below.}

\item{a1_projection}{For A1 only. The default \code{"error"} rejects an
infeasible target. For a variance at or below \code{mu_K - 1}, use
\code{"nearest"} with a directly specified \code{var_K} to allow an adjustment.
The adjusted variance must still be feasible for \code{J}.}

\item{cv_K}{Target standard deviation divided by the expected count.}

\item{K_interval}{List specifying an interval for the count. See
\code{\link[=DPprior_target_K]{DPprior_target_K()}} for the interpretation of each family.}

\item{target_K}{A target made by \code{\link[=DPprior_target_K]{DPprior_target_K()}}. When supplied,
omit all the other arguments that specify the count target.}

\item{...}{Must be empty.}
}
\value{
A \code{DPprior_fit} object. For a fit named \code{fit}, inspect
\code{as.data.frame(fit)}. The \code{status} column describes how the computation
ended. The \code{scope} column tells which part of the analysis the checks
cover. The \code{complete} flag indicates whether the request was completed.
The \code{verified} and \code{usable} flags refer to the result within that scope.

Before using a count fit in a model, look for \code{scope = "verified"}
and three true flags. An incomplete request cannot supply a checked
prior. A1 gives starting values (\code{"initialization_only"}).
With \code{check_diagnostics = FALSE}, an A2-MN or A2-KL fit can
have three true flags with scope \code{"fit_only"}. You can inspect the
calibration or use it as the starting point for \code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}}
or \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}. Repeat the count fit with diagnostics
before using its parameters in a model.

\code{fit$parameters$a} is the shape and \code{fit$parameters$b} is the rate.
Compare \code{fit$target$K$implied} with \code{fit$achieved$K} and inspect
\code{fit$residuals}. The fields \code{computation}, \code{verification}, and
\code{provenance} record attempts, checks, and how the target was obtained.
Use these nested fields in new code. If calibration signals a condition
caught as \code{e}, \code{e$result} may contain the target or a partial result.
}
\description{
Specify how many clusters the \code{J} units in a study might occupy.
With a target mean and variance, the default method (A2-MN) seeks
a Gamma prior that matches those moments at the specified \code{J}.
With a target distribution, the default method (A2-KL) minimizes
the Kullback-Leibler divergence from the target to the fitted
distribution numerically.
}
\details{
At a fixed \code{J}, choose one way to express uncertainty. For example,
\code{mu_K = 5} with medium confidence gives a variance of 10. To ask
for a variance of 8 instead, supply \code{var_K = 8} and omit \code{confidence}.
If the number of units changes, reconsider the target and repeat the
calibration. With just two units, the count takes only two values
and its mean determines its variance.

A1 gives an approximation. A2-MN refines the starting values at the
study's sample size. Output marked \code{"A2-MN+profile"} or \code{"A2-MN+NM"}
identifies the alternative numerical method used to match the same
moments. See \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.

If an A2-MN fit with low confidence passes its
checks but a subsequent diagnostic fails the numerical approximation
check, the function can retry once with 160 nodes and verify with 320.
This retry requires that \code{M} was omitted. If the result is named
\code{fit}, inspect the first attempt in \code{fit$request_state$previous}.

For A2-KL with a moment target, the function constructs a discrete
distribution from a scaled chi-squared variable. Convergence alone
does not establish a global minimum. Inspect the fitted probabilities
and the search limits, particularly when the objective is nearly flat.
See \code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}} for control of the search.
}
\section{Interpreting warnings}{

For \code{estimand = "W_SB"} the probability is always that the weight
\strong{exceeds} \code{weight_threshold}. The direction compares this probability
with \code{action_threshold}. With \code{direction = "below"}, the warning from
this function in version 3.0.0 prints the wrong sign inside the
probability. For example, at \code{J = 50}, \code{mu_K = 5} and \code{var_K = 8},
the probability of exceeding 0.5 is about 0.4815. A warning at an
action threshold of 0.5 means that 0.4815 is below 0.5.
Check the probability with \code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}}. For \code{"W_max"} the
policy here reports \code{"indeterminate"}. Use \code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}}
to examine that probability separately.
}

\examples{
fit <- DPprior_fit(J = 50, mu_K = 5)
as.data.frame(fit)[c("status", "scope", "complete", "verified", "usable")]
fit$parameters
fit$achieved$K[c("mean", "variance")]

target <- DPprior_target_K(J = 50, mu_K = 5, var_K = 8)
count <- DPprior_fit(50, target_K = target, check_diagnostics = FALSE)
as.data.frame(count)[c("scope", "complete", "verified", "usable")]

# At two sites the count cannot identify both parameters.
tryCatch(DPprior_fit(2L, 1.4, 0.24),
         dpprior_inverse_domain_error = function(e) e$code)
}
\seealso{
Other elicitation functions:
\code{\link[=DPprior_a1]{DPprior_a1()}},
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}},
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}},
\code{\link[=DPprior_dual]{DPprior_dual()}},
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}},
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}},
\code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
\concept{elicitation}
\concept{elicitation functions}
