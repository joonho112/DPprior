% Please edit documentation in R/03_moments_conditional.R
\name{cv_K_given_alpha}
\alias{cv_K_given_alpha}
\title{Coefficient of variation of the conditional cluster count}
\usage{
cv_K_given_alpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{One or more finite, positive concentration parameters.}
}
\value{
A numeric vector of ratios, one per value of \code{alpha}.
For \code{J = 1} each ratio is zero.
}
\description{
Divide the standard deviation of the number of occupied clusters
by its mean, holding the Dirichlet process concentration fixed.
}
\examples{
alpha <- c(0.5, 1, 2)
cv_K_given_alpha(50, alpha)

}
\seealso{
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}} uses the variance in the numerator.

Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}},
\code{\link[=log_pmf_K_given_alpha]{log_pmf_K_given_alpha()}},
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}},
\code{\link[=mode_K_given_alpha]{mode_K_given_alpha()}},
\code{\link[=moments_K_given_alpha]{moments_K_given_alpha()}},
\code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}},
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
