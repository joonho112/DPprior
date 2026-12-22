% Please edit documentation in R/03_moments_conditional.R
\name{mean_K_given_alpha}
\alias{mean_K_given_alpha}
\title{Expected number of occupied clusters at a fixed concentration}
\usage{
mean_K_given_alpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{One or more finite, positive concentration parameters.}
}
\value{
A numeric vector of conditional means, one for each value
of \code{alpha} in the order supplied.
}
\description{
Under a Dirichlet process prior, how many clusters do we expect
among \code{J} units if the concentration parameter is fixed at \code{alpha}?
}
\details{
The first unit starts a cluster. Given \eqn{\alpha}{alpha}, unit \eqn{i}
starts a new cluster with probability \eqn{\alpha/(\alpha+i-1)}{alpha/(alpha+i-1)}.
Summing these probabilities gives the mean of the count \eqn{K_J},
\deqn{\mu_J(\alpha) = \sum_{i=1}^{J}\frac{\alpha}{\alpha+i-1}
= \alpha\{\psi(\alpha+J)-\psi(\alpha)\},}{mu_J(alpha) = sum(i=1,...,J) alpha/(alpha+i-1) = alpha * [psi(alpha+J)-psi(alpha)],}
where \eqn{\psi}{psi} is the digamma function.

The mean approaches one as \eqn{\alpha}{alpha} approaches zero from above
and \eqn{J} as \eqn{\alpha}{alpha} increases without bound. When \code{J = 1}
the mean is always one.

The function evaluates the sum directly. For \code{alpha <= J} it adds
the remaining probabilities to one. For larger values it subtracts
their complements from \code{J}. This avoids subtracting nearly equal
digamma values and does not require a cutoff near zero.
}
\examples{
# How does the expected number of clusters change for the same 50 sites?
alpha <- c(0.5, 1, 2, 5)
data.frame(alpha, mean = mean_K_given_alpha(50, alpha))
mean_K_given_alpha(50, c(1e-10, 1e6))

}
\seealso{
Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}},
\code{\link[=log_pmf_K_given_alpha]{log_pmf_K_given_alpha()}},
\code{\link[=mode_K_given_alpha]{mode_K_given_alpha()}},
\code{\link[=moments_K_given_alpha]{moments_K_given_alpha()}},
\code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}},
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
