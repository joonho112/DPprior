% Please edit documentation in R/11_a2_newton.R
\name{DPprior_a2_newton}
\alias{DPprior_a2_newton}
\title{Match the mean and variance of the cluster count by Newton's method}
\usage{
DPprior_a2_newton(
  J,
  mu_K,
  var_K,
  a0 = NULL,
  b0 = NULL,
  tol_F = .TOL_NEWTON,
  tol_rel = 1e-08,
  tol_step = 1e-10,
  max_iter = 20L,
  damping = TRUE,
  use_fallback = TRUE,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  verification_abs_tol = 1e-10,
  verification_rel_tol = 1e-08,
  verbose = FALSE
)
}
\arguments{
\item{J}{Number of units to cluster, from 3 to 500. With two units,
the mean determines the variance, so the count cannot identify
both Gamma parameters.}

\item{mu_K}{Target mean, strictly between 1 and \code{J}.}

\item{var_K}{Target variance. See Details for its range at a given mean.}

\item{a0, b0}{Starting values for the shape and rate. Supply both as
positive numbers with natural logs in \verb{[-15, 15]}, or omit both.}

\item{tol_F, tol_rel}{Absolute and relative tolerances for matching
each moment. The first must be positive and the second nonnegative.
Both default to \code{1e-8}.}

\item{tol_step}{Positive stopping tolerance for the size of a Newton
step, by default \code{1e-10}.}

\item{max_iter}{Positive integer limit on Newton iterations, by
default 20. A value below 20 also disables the profile search.}

\item{damping}{If \code{TRUE}, shorten a Newton step by backtracking when
the full step does not give sufficient improvement.}

\item{use_fallback}{If \code{TRUE}, allow a Nelder-Mead search on the log
scale and, when needed, the profile search described below.}

\item{M}{Number of quadrature nodes for fitting, by default 80.
Use an integer from 10 to 256 to allow verification.}

\item{M_verify}{Number of nodes for the second calculation. By
default this is \code{max(2 * M, M + 40)}, also the minimum allowed.
The maximum is 512.}

\item{verification_abs_tol, verification_rel_tol}{Nonnegative absolute
and relative tolerances for agreement between quadrature orders.
At least one must be positive.}

\item{verbose}{If \code{TRUE}, print progress during fitting.}
}
\value{
A \code{DPprior_fit} object. Read \code{method} to see which search
supplied the result (\code{"A2-MN"}, \code{"A2-MN+NM"} or \code{"A2-MN+profile"}).
Compare \code{target$K$implied}, \code{achieved$K} and \code{residuals$K}. The
Gamma shape and rate are \code{parameters$a} and \code{parameters$b}.

Check \code{status}, \code{scope}, \code{complete}, \code{verified} and \code{usable} in
\code{as.data.frame()}. Review a \code{"boundary"} fit against the search
limits. An \code{"approximate"} fit can contain parameter values even
though the fit failed a check. See \code{computation} for attempts,
stopping reasons and the iteration trace, \code{verification} for the
final checks and \code{inverse} for a profile search. A trace row's
\code{derivative_status} applies to that iteration. A new derivative
calculation at the solution can remain uncertain even when the
two moments pass their checks.

For \code{M} from 257 to 512, the required second order is unavailable.
A \code{dpprior_a2_no_candidate} error carries a failed fit in its
\code{result} field without usable parameters. Refit with \code{M <= 256}.
}
\description{
Find a Gamma shape and rate for which the prior mean and variance of
the number of occupied clusters match the two targets at sample size
\code{J}. For a fit that also checks the implied prior distributions,
use \code{\link[=DPprior_fit]{DPprior_fit()}}.
}
\details{
For a given mean, consider the fixed concentration that gives this
mean. The target variance must exceed the variance at that concentration
and be less than \code{(mu_K - 1) * (J - mu_K)}. Near the lower limit,
numerical precision may prevent a decision about feasibility.

The default starting values come from \code{\link[=DPprior_a1]{DPprior_a1()}}. A variance
adjustment at this step affects only the starting values. If no
suitable start is available, the function tries a fixed grid of log
shapes and rates. The original targets apply throughout the fit.

In the second stage of two-stage moment matching (Lee, in press,
online supplement C), let \eqn{F} be the vector of fitted minus
target moments. Write \eqn{D} for its derivative with respect to
shape and rate. The Newton update solves
\deqn{D\,\mathrm{diag}(a,b)\,\Delta=-F}{D * diag(a,b) * Delta = -F}
for the change in log shape and log rate. See \code{\link[=moments_with_jacobian]{moments_with_jacobian()}}
for the score identities. A small step can stop the iterations even
when the moments still miss their targets.

The fit checks each absolute residual against
\code{tol_F + tol_rel * max(abs(target), 1)}. For the Newton and Nelder-Mead
solutions the checks include both quadrature orders at the same
parameter values, stability across orders and a separate integral.
Version 3 can also search over shapes, solving for the rate at the
requested mean at each shape. This profile solution has its own
integration checks. Failure to find a checked solution does not
establish that the targets are infeasible.
}
\examples{
fit <- DPprior_a2_newton(J = 50, mu_K = 5, var_K = 8)
as.data.frame(fit)[c("status", "scope", "complete", "verified", "usable")]
fit$residuals$K
# Repeat the integration at the fitted shape and rate.
m <- exact_K_moments(50, fit$parameters$a, fit$parameters$b,
                     M = 160, M_verify = 320, strict = TRUE)
c(mean = m$mean, variance = m$var)

# Examine the stopping reason after allowing just one Newton step.
short <- DPprior_a2_newton(50, 5, 8, max_iter = 1, use_fallback = FALSE)
as.data.frame(short)[c("status", "scope", "usable")]
short$computation$termination

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=exact_K_moments]{exact_K_moments()}}, \code{\link[=compare_a1_a2]{compare_a1_a2()}}.

Other elicitation functions:
\code{\link[=DPprior_a1]{DPprior_a1()}},
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}},
\code{\link[=DPprior_dual]{DPprior_dual()}},
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}},
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}},
\code{\link[=DPprior_fit]{DPprior_fit()}},
\code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
\concept{elicitation}
\concept{elicitation functions}
