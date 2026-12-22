% Please edit documentation in R/10_a1_mapping.R
\name{cv_alpha_to_variance}
\alias{cv_alpha_to_variance}
\title{Count variance implied by the prior variation in concentration}
\usage{
cv_alpha_to_variance(mu_K, cv_alpha)
}
\arguments{
\item{mu_K}{One or more finite target means of the cluster count,
each greater than one.}

\item{cv_alpha}{One or more positive, finite ratios of the prior
standard deviation of \eqn{\alpha}{alpha} to its prior mean.}
}
\value{
A numeric vector of approximate count variances. R recycles
the shorter input in the usual way. The conversion does not check
feasibility for a particular number of units.
}
\description{
Use the A1 approximation to convert the coefficient of variation
of the Dirichlet process concentration \eqn{\alpha}{alpha} into a target
variance for the number of occupied clusters.
}
\details{
For Gamma shape \eqn{a}, \eqn{\mathrm{CV}(\alpha)=1/\sqrt{a}}{CV(alpha) = 1/sqrt(a)}.
With \eqn{m=\mu_K-1}{m=mu_K-1}, A1 gives
\eqn{\mathrm{CV}(\alpha)=\sqrt{\sigma_K^2-m}/m}{CV(alpha) = sqrt(sigma_K^2-m)/m}. Solving for the
count variance gives
\deqn{\sigma_K^2=m+\{m\,\mathrm{CV}(\alpha)\}^2.}{sigma_K^2 = m + (m * CV(alpha))^2.}

The \code{cv_K} argument of \code{\link[=DPprior_target_K]{DPprior_target_K()}} concerns the count
itself. With that specification the variance is \code{(mu_K * cv_K)^2}.
For a target mean of five, a coefficient of variation of 0.5 for
the concentration gives an A1 variance of 8. The same coefficient
for the count gives a variance of 6.25.
}
\examples{
v <- cv_alpha_to_variance(mu_K = 5, cv_alpha = 0.5)
v
initial <- DPprior_a1(50, 5, var_K = v)
1 / sqrt(initial$parameters$a)
DPprior_target_K(50, mu_K = 5, cv_K = 0.5)$implied$variance

}
\seealso{
\code{\link[=vif_to_variance]{vif_to_variance()}}, \code{\link[=DPprior_a1]{DPprior_a1()}}
}
