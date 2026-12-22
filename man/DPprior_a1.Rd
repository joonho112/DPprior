% Please edit documentation in R/10_a1_mapping.R
\name{DPprior_a1}
\alias{DPprior_a1}
\title{Initial Gamma parameters from an approximate cluster count model}
\usage{
DPprior_a1(
  J,
  mu_K,
  var_K,
  scaling = c("log", "harmonic", "digamma"),
  epsilon = .TOL_PROJECTION_BUFFER,
  projection = c("error", "nearest")
)
}
\arguments{
\item{J}{Number of units to cluster, an integer of at least 2.
With two units no variance satisfies both bounds below. The
subsequent fit with \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}} allows at most 500 units.}

\item{mu_K}{Target mean number of occupied clusters, a single number
strictly between 1 and \code{J}.}

\item{var_K}{Target variance of the cluster count, a single finite,
positive number. It must be at most \code{(mu_K - 1) * (J - mu_K)}.
To use A1 without projection it must also exceed \code{mu_K - 1}.
When \code{mu_K >= J - 1}, no variance satisfies both bounds,
even with \code{projection = "nearest"}.}

\item{scaling}{Choice of multiplier for the Poisson mean. See
\code{\link[=compute_scaling_constant]{compute_scaling_constant()}} for \code{"log"} (the default),
\code{"harmonic"} and \code{"digamma"}.}

\item{epsilon}{Positive, finite number controlling the size of a
projection and the check for proximity to either bound. The
default is \code{1e-6}. See Details.}

\item{projection}{With \code{"error"} (the default), the function stops
if the variance is at or below \code{mu_K - 1}. With \code{"nearest"},
it raises such a variance to a value just above that bound and
issues one projection warning. The mean stays fixed. Neither
option can correct a variance above the upper bound.}
}
\value{
A \code{DPprior_fit} object (\code{dpprior.result/1}). Read the initial
shape and rate in \code{parameters$a} and \code{parameters$b}. The original
and used targets are in \code{target$K$request} and \code{target$K$used}.
The projection rule, change and distance are in \code{proxy$projection}.
See \code{computation$scaling} for the multiplier used. Older names
such as \code{cJ} remain available for compatibility.

The moments in \code{achieved$K} and the differences in \code{residuals$K}
refer to the approximation. The check in \code{proxy$mapping_verification}
substitutes the parameters back into the approximate formulas.
A stored \code{usable} value of \code{TRUE} applies only to that calculation.
In \code{as.data.frame()} the scope is \code{"initialization_only"}, the
status is \code{"approximate"} and both \code{verified} and \code{usable} are
\code{FALSE}. Use \code{\link[=exact_K_moments]{exact_K_moments()}} to see what the initial parameters
imply at the given \code{J}.
}
\description{
Calculate starting values for the shape and rate of a Gamma prior on
the Dirichlet process concentration. A1 matches the mean and variance
of an approximate count distribution. Use \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}} to
match the moments for the actual number of units and check the fit.
}
\details{
Let \eqn{K_J} be the number of occupied clusters. In the first
stage of two-stage moment matching, we approximate the number
beyond the first by
\deqn{K_J-1\mid\alpha \approx \mathrm{Poisson}(\alpha c_J).}{K_J - 1 given alpha is approximately Poisson(alpha * c_J).}
With Gamma shape \eqn{a} and rate \eqn{b} for \eqn{\alpha}{alpha}, this
gives a negative binomial distribution for \eqn{K_J-1} with size
\eqn{a} and probability \eqn{b/(b+c_J)}.

Write \eqn{m=\mu_K-1}{m=mu_K-1} and \eqn{D=\sigma_K^2-m}{D=sigma_K^2-m}, where \eqn{\sigma_K^2}{sigma_K^2}
is the variance after any requested projection. Matching the two
moments gives
\deqn{a=m^2/D,\qquad b=m c_J/D.}{a = m^2/D, b = m*c_J/D.}
These formulas require \eqn{D>0}. A smaller variance may still be
possible under the Dirichlet process for the given \code{J}. When
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}} adjusts a variance to obtain starting values,
it retains the original target for the numerical fit.

For example, \code{DPprior_a1(50, 5, 3, projection = "nearest")} warns
that the variance changes from 3 to 4.000017. The preferred increase
above \eqn{m} is \eqn{\epsilon(1+m^2)}{epsilon * (1+m^2)}. The function caps this amount
at half the available gap, allowing for numerical precision. It stops
if no representable variance lies above \eqn{m} and at or below the
upper bound. A variance already in this range is left unchanged.

If your inputs come from a named numeric vector, extract each
value with \code{[[}. For example, use \code{x[["mean"]]} or \code{unname(x["mean"])}
for \code{mu_K}. In version 3.0.0 a name on \code{J}, \code{mu_K} or \code{var_K} can cause
a direct call to \code{DPprior_a1()} to fail.
}
\examples{
initial <- DPprior_a1(J = 50, mu_K = 5, var_K = 10)
as.data.frame(initial)[c("scope", "status", "verified", "usable")]

# How close are the moments for 50 units to the targets of 5 and 10?
pars <- initial$parameters
actual <- exact_K_moments(50, a = pars$a, b = pars$b, M = 160)
initial$achieved$K[c("mean", "variance")]
actual[c("mean", "var")]

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=vif_to_variance]{vif_to_variance()}}, \code{\link[=confidence_to_vif]{confidence_to_vif()}}, \code{\link[=cv_alpha_to_variance]{cv_alpha_to_variance()}},
\code{\link[=print.DPprior_fit]{print.DPprior_fit()}}

Other elicitation functions:
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}},
\code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}},
\code{\link[=DPprior_dual]{DPprior_dual()}},
\code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}},
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}},
\code{\link[=DPprior_fit]{DPprior_fit()}},
\code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
\concept{elicitation}
\concept{elicitation functions}
