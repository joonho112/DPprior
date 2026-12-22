% Please edit documentation in R/03_moments_conditional.R
\name{moments_K_given_alpha}
\alias{moments_K_given_alpha}
\title{Mean and variance of the cluster count at a fixed concentration}
\usage{
moments_K_given_alpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{One or more finite, positive concentration parameters.}
}
\value{
For one value of \code{alpha}, a numeric vector with elements
\code{mean} and \code{var}. For several values, a numeric matrix with these
two column names and one row per value of \code{alpha} in input order.
}
\description{
Compute both moments of the number of occupied clusters under a
Dirichlet process prior. Each value of \code{alpha} gives a separate
distribution for the same number of units.
}
\examples{
moments_K_given_alpha(50, 2)
alpha <- c(0.5, 1, 2, 5)
cbind(alpha, moments_K_given_alpha(50, alpha))

}
\seealso{
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}} and \code{\link[=var_K_given_alpha]{var_K_given_alpha()}} give the
formulas. Use \code{\link[=exact_K_moments]{exact_K_moments()}} for a Gamma prior on \code{alpha}.

Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}},
\code{\link[=log_pmf_K_given_alpha]{log_pmf_K_given_alpha()}},
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}},
\code{\link[=mode_K_given_alpha]{mode_K_given_alpha()}},
\code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}},
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
