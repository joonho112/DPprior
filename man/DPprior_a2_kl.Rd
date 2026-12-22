% Please edit documentation in R/12_a2_kl.R
\name{DPprior_a2_kl}
\alias{DPprior_a2_kl}
\title{Fit a Gamma prior to a distribution of cluster counts by KL divergence}
\usage{
DPprior_a2_kl(
  J,
  target,
  method = c("pmf", "chisq"),
  max_iter = 100L,
  tol = 1e-06,
  M = .QUAD_NODES_DEFAULT,
  verbose = FALSE,
  ...
)
}
\arguments{
\item{J}{Number of units, an integer from 3 to 500. With two units
the count has only one free probability, so the two Gamma
parameters cannot be identified.}

\item{target}{For \code{"pmf"}, a vector of probabilities as in
\code{\link[=kl_divergence_K]{kl_divergence_K()}}. Divide relative weights by their sum first.
For \code{"chisq"}, a list with exactly two named elements, \code{mu_K}
and \code{var_K}, giving the requested mean and variance.}

\item{method}{Use \code{"pmf"} (the default) for a specified distribution
or \code{"chisq"} to construct one with \code{\link[=discretize_chisq]{discretize_chisq()}}.}

\item{max_iter}{Positive integer giving the iteration limit for
L-BFGS-B. The default is 100.}

\item{tol}{Positive optimizer tolerance, at most \code{1e-6} (the default).}

\item{M}{Number of quadrature nodes, from 10 to 256. The default is 80.}

\item{verbose}{If \code{TRUE}, print the target, starting values and
optimization results.}

\item{...}{Optional named controls. The tolerances below can be
tightened. Their defaults are also their upper limits.
\itemize{
\item \code{log_bounds} gives the lower and upper limits on both log shape
and log rate. Supply two increasing finite values. The default
is \code{c(-15, 15)}. A log parameter within \code{boundary_tol} of a limit
counts as being on the boundary (default \code{1e-6}).
\item \code{M_verify} sets the second quadrature order. It must be at least
\code{max(2 * M, M + 40)} (the default) and at most 512.
\item \code{pmf_abs_tol} and \code{pmf_rel_tol} set the absolute and relative
tolerances for numerical integration (defaults \code{1e-10} and \code{1e-8}).
Both can be zero.
\item \code{kl_tol}, \code{l1_tol}, \code{mean_scaled_tol} and \code{var_scaled_tol} set
the largest acceptable discrepancies from the target. Their
defaults are 0.015, 0.11, 0.01 and 0.065, respectively.
\item \code{fallback_max_iter} limits the iterations of \code{nlminb}. The
default is \code{max(100, max_iter)}. Iteration limits are positive
integers. All tolerances except the two for integration must
be positive.
}}
}
\value{
A \code{DPprior_fit} object. For a result named \code{fit}, inspect
\code{as.data.frame(fit)}. Look for scope \code{"verified"} with \code{complete},
\code{verified} and \code{usable} all true. Even then, convergence does not
establish a local or global minimum. If the divergence changes
little over a wide range of parameters, inspect the fitted
probabilities. Compare the log shape and log rate with the limits
in \code{computation$used$controls$log_bounds}.

A fit with status \code{"boundary"} has scope \code{"boundary_review"}.
To see which limit the
fit reached, look for \code{boundary_reason} in \code{computation$termination}.
Reconsider
the bounds before refitting. An \code{"approximate"} result can help
diagnose a poor fit. Neither result supplies a verified prior.
An infeasible request or failure to obtain a finite candidate
can raise an error.
\itemize{
\item \code{parameters$a} and \code{parameters$b} give the shape and rate.
\code{target$K$implied} gives the target moments. With \code{"chisq"} it
retains the original request. The example retrieves the discrete
distribution used for the comparison.
\item \code{achieved$K} gives the fitted mean, variance and probabilities
(\code{pmf}, starting at count 1).
\item \code{residuals$distribution} gives KL,
L1 and the fitted mean and variance minus their discrete targets.
\item \code{computation} records the controls, attempts, trace and stopping
reason. \code{verification$verifier_snapshot} holds the separate check
at the same parameter values. The reported fit uses the selected
calculation. Read \code{parameters$a} and \code{parameters$b} directly
in new code. The older \code{a} and \code{b} names are retained for
compatibility.
}
}
\description{
Specify the probabilities of occupying 1 through \code{J} clusters among
\code{J} units. A2-KL searches for a Gamma prior on the concentration
parameter that comes close to these probabilities. If the aim is
to match just the mean and variance, use \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.
}
\details{
Write \eqn{p^*(k)} for the target probability of \eqn{k} occupied
clusters and \eqn{p_{a,b}(k)}{p_(a,b)(k)} for the corresponding probability under
a Gamma prior with shape \eqn{a} and rate \eqn{b}. Following Dorazio
(2009), the quantity to minimize is the divergence from the target
to the fitted distribution,
\deqn{D_{\mathrm{KL}}(p^* \parallel p_{a,b}) =
      \sum_{k:p^*(k)>0} p^*(k)\log\frac{p^*(k)}{p_{a,b}(k)}.}{D_KL(p* || p_(a,b)) = sum(k with p*(k) > 0) p*(k) * log(p*(k)/p_(a,b)(k)).}
The target probabilities weight the log ratios. Zero probabilities
are handled as in \code{\link[=kl_divergence_pmf]{kl_divergence_pmf()}}. Lee (in press, online
supplement) discusses this criterion alongside moment matching.

With \code{"pmf"}, a distribution can serve as a target even when no
Gamma prior reproduces its moments exactly. With \code{"chisq"}, the
function first checks whether the requested moments are feasible
for a finite Gamma prior. It then uses the probabilities of the
discretized variable for the comparison. Its moments can differ
from the requested values. In the example, a mean of 5 and variance
of 8 give a discrete target with mean 5.015 and variance 8.031.

The search starts from A2-MN when possible, then tries \code{\link[=DPprior_a1]{DPprior_a1()}}
or a simple estimate from the moments if needed. It uses L-BFGS-B
on the log scale. If the search fails or increases the divergence
beyond numerical tolerance, \code{nlminb} can try the same objective and
bounds. Retaining the starting values alone cannot establish
convergence.

The function checks numerical integration separately from agreement
with the target. At both orders it checks the KL divergence, the sum
of absolute probability differences (L1) and two scaled errors. For
a discrete target with variance \eqn{v}, it divides the absolute
errors in the mean and variance by \eqn{\max(1,\sqrt{v})}{max(1,sqrt(v))} and
\eqn{\max(1,v)}{max(1,v)}, respectively.
}
\examples{
# Compare two ways of using the same judgments about 10 sites.
fit <- DPprior_a2_kl(10, list(mu_K = 3, var_K = 2), method = "chisq", M = 40)
as.data.frame(fit)[c("status", "scope", "complete", "verified", "usable")]
mn <- DPprior_a2_newton(10, mu_K = 3, var_K = 2, M = 40)
info <- fit$target$K$derivation$request_to_normalized$evidence
p <- info$A2_KL_objective$pmf
m <- sum((1:10) * p)
moments <- function(x) unlist(x$achieved$K[c("mean", "variance")])
rbind(requested = c(mean = 3, variance = 2),
      discrete = c(m, sum(((1:10) - m)^2 * p)),
      A2_KL = moments(fit), A2_MN = moments(mn))
fit$residuals$distribution
rbind(A2_KL = unlist(fit$parameters[c("a", "b")]),
      A2_MN = unlist(mn$parameters[c("a", "b")]))

# A binomial target conditional on at least one occupied cluster.
w <- stats::dbinom(1:10, size = 10, prob = 0.3)
custom <- DPprior_a2_kl(10, w / sum(w), M = 40)
as.data.frame(custom)[c("status", "scope", "complete", "verified", "usable")]
c(target = sum(w[1:3]) / sum(w), fitted = sum(custom$achieved$K$pmf[1:3]))

}
\references{
Dorazio, R. M. (2009). On selecting a prior for the precision parameter
of Dirichlet process mixture models. \emph{Journal of Statistical
Planning and Inference}, 139(9), 3384--3390.
\doi{10.1016/j.jspi.2009.03.009}

Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=kl_divergence_K]{kl_divergence_K()}}, \code{\link[=discretize_chisq]{discretize_chisq()}}

Other elicitation functions:
\code{\link[=DPprior_a1]{DPprior_a1()}},
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}},
\code{\link[=DPprior_dual]{DPprior_dual()}},
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}},
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}},
\code{\link[=DPprior_fit]{DPprior_fit()}},
\code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
\concept{elicitation}
\concept{elicitation functions}
