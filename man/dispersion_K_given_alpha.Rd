% Please edit documentation in R/03_moments_conditional.R
\name{dispersion_K_given_alpha}
\alias{dispersion_K_given_alpha}
\title{Variance-to-mean ratio of the conditional cluster count}
\usage{
dispersion_K_given_alpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{One or more finite, positive concentration parameters.}
}
\value{
A numeric vector of ratios in \eqn{[0,1)}, one per value
of \code{alpha}. The ratio is zero for \code{J = 1}.
}
\description{
Divide the variance of the number of occupied clusters by its
mean, holding the Dirichlet process concentration fixed. At any
fixed concentration the variance is smaller than the mean. This
inequality need not hold after averaging over a prior on \code{alpha}.
}
\examples{
dispersion_K_given_alpha(50, c(0.5, 1, 2))

}
\seealso{
Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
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
