% Please edit documentation in R/03_moments_conditional.R
\name{var_K_given_alpha}
\alias{var_K_given_alpha}
\title{Variance of the number of occupied clusters at a fixed concentration}
\usage{
var_K_given_alpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{One or more finite, positive concentration parameters.}
}
\value{
A numeric vector of conditional variances, one for each
value of \code{alpha} in the order supplied.
}
\description{
Compute the variance of the cluster count \eqn{K_J} under a
Dirichlet process prior with concentration parameter \code{alpha}.
}
\details{
At fixed \eqn{\alpha}{alpha}, the indicators that successive units start
new clusters are independent. Summing their variances gives
\deqn{v_J(\alpha) = \sum_{i=1}^{J}\frac{\alpha(i-1)}{(\alpha+i-1)^2}
= \mu_J(\alpha)-\alpha^2\{\psi_1(\alpha)-\psi_1(\alpha+J)\},}{v_J(alpha) = sum(i=1,...,J) alpha*(i-1)/(alpha+i-1)^2 = mu_J(alpha) - alpha^2 * [psi_1(alpha)-psi_1(alpha+J)],}
where \eqn{\mu_J(\alpha)}{mu_J(alpha)} is the conditional mean and \eqn{\psi_1}{psi_1}
is the trigamma function. The calculation uses nonnegative ratios
in the sum to avoid losing precision at small or large \code{alpha}.

The variance is less than the conditional mean. It is positive
for \code{J > 1} and zero for \code{J = 1}. It approaches zero both as
\eqn{\alpha}{alpha} approaches zero from above and as it increases without
bound. When \eqn{\alpha}{alpha} is random, the variation in the conditional
mean also contributes to the variance. See \code{\link[=exact_K_moments]{exact_K_moments()}}.
}
\examples{
alpha <- c(0.5, 1, 2, 5)
v <- var_K_given_alpha(50, alpha)
v
v < mean_K_given_alpha(50, alpha)
var_K_given_alpha(1, alpha)

}
\seealso{
Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}},
\code{\link[=log_pmf_K_given_alpha]{log_pmf_K_given_alpha()}},
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}},
\code{\link[=mode_K_given_alpha]{mode_K_given_alpha()}},
\code{\link[=moments_K_given_alpha]{moments_K_given_alpha()}},
\code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
