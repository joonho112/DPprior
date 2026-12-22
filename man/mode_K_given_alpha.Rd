% Please edit documentation in R/04_pmf_conditional.R
\name{mode_K_given_alpha}
\alias{mode_K_given_alpha}
\title{Most probable cluster count at a fixed concentration}
\usage{
mode_K_given_alpha(J, alpha, logS)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive Dirichlet process concentration.}

\item{logS}{The matrix returned by \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J}
or a larger number of units.}
}
\value{
One integer between 1 and \code{J}. If several counts have the
same largest computed probability, the function returns the
smallest of them.
}
\description{
Find the number of occupied clusters with the largest conditional
probability under a Dirichlet process prior.
}
\examples{
# With two units and alpha = 1, one and two clusters are equally likely.
logS <- compute_log_stirling(2)
pmf_K_given_alpha(2, 1, logS)
mode_K_given_alpha(2, 1, logS)

}
\seealso{
Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}},
\code{\link[=log_pmf_K_given_alpha]{log_pmf_K_given_alpha()}},
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}},
\code{\link[=moments_K_given_alpha]{moments_K_given_alpha()}},
\code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}},
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
