% Please edit documentation in R/05_moments_marginal.R
\name{exact_K_moments}
\alias{exact_K_moments}
\title{Mean and variance of the cluster count under a Gamma prior}
\usage{
exact_K_moments(
  J,
  a,
  b,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{a, b}{Positive shape and rate of the Gamma prior for the
concentration parameter \eqn{\alpha}{alpha}.}

\item{M}{Number of quadrature nodes, from 1 to 512. The default is 80.}

\item{M_verify}{Optional second order, at least \code{max(2 * M, M + 40)}
and at most 512. Omit it for a single, unchecked calculation.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for numerical comparisons.}

\item{strict}{If \code{TRUE}, require \code{M_verify} and stop if verification fails.}
}
\value{
A list with \code{mean}, \code{var}, \code{sd} and \code{cv} (standard deviation
divided by the mean). In \code{decomposition}, \code{within_alpha} and
\code{between_alpha} give the two terms in the variance.
The \code{status} is \code{"converged"} after successful verification and
\code{"approximate"} otherwise. See \code{quadrature} for the integration
method, node counts, discrepancies, tolerances and checks.
}
\description{
Average over the concentration parameter to find the prior mean and
variance of \eqn{K_J}, the number of clusters occupied by \code{J} units.
The calculation uses the finite-sample distribution. The integration
is numerical.
}
\details{
Write \eqn{\mu_J(\alpha)}{mu_J(alpha)} and \eqn{v_J(\alpha)}{v_J(alpha)} for the mean and
variance at a fixed concentration, as in \code{\link[=moments_K_given_alpha]{moments_K_given_alpha()}}.
The mean under the prior is \eqn{E[\mu_J(\alpha)]}{E[mu_J(alpha)]}, which lies between
1 and \code{J}. The variance has two parts,
\deqn{\mathrm{Var}(K_J) = E[v_J(\alpha)] +
       \mathrm{Var}[\mu_J(\alpha)].}{Var(K_J) = E[v_J(alpha)] + Var[mu_J(alpha)].}
The second term measures how much the conditional mean varies across
values of \eqn{\alpha}{alpha}. Adding it can bring the variance above the
mean. In the example both priors give \eqn{E[\alpha]=2}{E[alpha]=2}, but only the
more dispersed prior gives a count variance above the count mean.

With \code{M_verify} the function compares two Gauss-Laguerre rules and
checks both against integration over log concentration. Agreement
between the two orders alone can miss an error common to both.
If necessary, the calculation can use a separate integral checked
by a second integration method. For \code{M > 256} no second order is
available. In that case leave \code{M_verify} unset and \code{strict = FALSE}.
}
\examples{
wide <- exact_K_moments(50, 1.5, 0.75, M_verify = 160, strict = TRUE)
narrow <- exact_K_moments(50, 20, 10, M_verify = 160, strict = TRUE)
c(wide = wide$var / wide$mean, narrow = narrow$var / narrow$mean)
wide$decomposition
sum(unlist(wide$decomposition)) - wide$var

}
\references{
Antoniak, C. E. (1974). Mixtures of Dirichlet processes with applications
to Bayesian nonparametric problems. \emph{The Annals of Statistics},
2(6), 1152--1174. \doi{10.1214/aos/1176342871}
}
\seealso{
\code{\link[=K_moments]{K_moments()}}, \code{\link[=pmf_K_marginal]{pmf_K_marginal()}}, \code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}},
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}. For the conditional count distribution,
see Antoniak (1974, p. 1161).

Other marginal count functions:
\code{\link[=K_moments]{K_moments()}},
\code{\link[=cdf_K_marginal]{cdf_K_marginal()}},
\code{\link[=mode_K_marginal]{mode_K_marginal()}},
\code{\link[=pmf_K_marginal]{pmf_K_marginal()}},
\code{\link[=quantile_K_marginal]{quantile_K_marginal()}},
\code{\link[=summary_K_marginal]{summary_K_marginal()}}
}
\concept{marginal count functions}
\concept{marginal_K}
