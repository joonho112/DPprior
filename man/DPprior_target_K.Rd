% Please edit documentation in R/19_elicitation_targets.R
\name{DPprior_target_K}
\alias{DPprior_target_K}
\title{Specify a target for the number of occupied clusters}
\usage{
DPprior_target_K(
  J,
  mu_K = NULL,
  var_K = NULL,
  confidence = NULL,
  cv_K = NULL,
  K_interval = NULL,
  target_pmf = NULL,
  tolerance = 1e-09,
  root_control = NULL
)
}
\arguments{
\item{J}{Number of units to be clustered, a positive integer up to 500.}

\item{mu_K}{Expected number of occupied clusters. Supply this with
\code{var_K}, \code{confidence}, or \code{cv_K}. See below for intervals and distributions.}

\item{var_K}{Target variance of the count.}

\item{confidence}{One of \code{"low"}, \code{"medium"}, or \code{"high"}. At a given
mean, these give successively smaller variances. See \code{\link[=confidence_to_vif]{confidence_to_vif()}}.}

\item{cv_K}{Coefficient of variation of the count, its standard deviation
divided by \code{mu_K}.}

\item{K_interval}{A named list with inclusive integer endpoints \code{lower}
and \code{upper} in \code{1:J}, a \code{type} and a \code{family}. For a probability interval
include \code{coverage} strictly between zero and one. See Details.}

\item{target_pmf}{Numeric vector of probabilities for counts 1 through
\code{J}, summing to one. A vector of length \code{J + 1} must start with a zero
for count zero. Any supplied mean or variance must agree with this
distribution.}

\item{tolerance}{Positive numerical tolerance for checking the constructed target.
For an interval it must be at most \code{1e-9}.}

\item{root_control}{Optional named list with \code{root_tol} and \code{max_iterations}
for the interval calculation. Use a tolerance between
\code{.Machine$double.eps} and \code{1e-12} and an iteration limit from 1
to 1,000 (the default).}
}
\value{
A \code{dpprior_K_target} object. \code{request} records the inputs, \code{used}
the values used to construct the target, and \code{implied} the target
moments. For a distributional target, \code{pmf} gives the probabilities
for counts 1 through \code{J}. Pass the object unchanged as \code{target_K}
to \code{\link[=DPprior_fit]{DPprior_fit()}}.
}
\description{
Describe how many clusters the \code{J} units in a study might occupy.
The target can specify two moments or a distribution on \code{1:J}.
Use this function to inspect the target before passing it to
\code{\link[=DPprior_fit]{DPprior_fit()}}. A valid target need not be attainable under a Gamma
prior for the concentration parameter.
}
\details{
Choose one way to specify uncertainty. When using this function directly,
supply the uncertainty even if the desired confidence is \code{"medium"}.

For \code{type = "central_mass"}, \code{coverage} is the probability assigned to
the interval. For \code{"equal_tail"} the remaining probability is split
equally between the two tails. Give the mean as \code{mu_K} either in the
list or as a separate argument when a mean is required.

The interval family determines what the fit will try to reproduce.
\itemize{
\item \code{"normal_proxy"} converts a central interval to a variance by dividing
its width by twice the corresponding standard normal quantile and
squaring the result. The width must be positive. If the mean is
omitted, the midpoint is used.
\item \code{"maxent_moments"} uses the mean and variance of a discrete
maximum-entropy distribution for the probability interval.
\item \code{"maxent"} retains that distribution as the target. It also accepts
\code{type = "hard_bounds"} without \code{coverage} to restrict the target's
support. The fitted distribution can still place mass outside the bounds.
}

For a central interval, any specified mean must lie between the endpoints,
inclusive. Both maximum-entropy families require this mean for a central
interval. It is optional for equal tails and for hard bounds.

By default \code{\link[=DPprior_fit]{DPprior_fit()}} uses A2-MN for a moment target and A2-KL
for a distribution. A fit can fail its checks even when the target is
valid. Check the fitted interval probability in either case. In the
example, matching the
normal approximation's moments puts about 0.87 of the probability on
counts 3 through 10, compared with the requested 0.80.
}
\examples{
target <- DPprior_target_K(J = 50, mu_K = 5, var_K = 8)
target$used[c("mu_K", "var_K")]
fit <- DPprior_fit(
  J = 50, target_K = target, check_diagnostics = FALSE
)

band <- list(lower = 3L, upper = 10L, type = "central_mass",
             coverage = 0.8, family = "normal_proxy")
target <- DPprior_target_K(100L, mu_K = 6.5, K_interval = band)
fit <- DPprior_fit(100L, target_K = target)
p <- pmf_K_marginal(fit$J, fit$parameters$a, fit$parameters$b,
                    compute_log_stirling(fit$J), M = 160L,
                    M_verify = 320L, strict = TRUE)
# This marginal PMF begins at K = 0. A target PMF begins at K = 1.
sum(p[(band$lower:band$upper) + 1L])

}
\seealso{
Other elicitation functions:
\code{\link[=DPprior_a1]{DPprior_a1()}},
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}},
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}},
\code{\link[=DPprior_dual]{DPprior_dual()}},
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}},
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}},
\code{\link[=DPprior_fit]{DPprior_fit()}}
}
\concept{elicitation}
\concept{elicitation functions}
