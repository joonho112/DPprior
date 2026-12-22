% Please edit documentation in R/04_pmf_conditional.R
\name{cdf_K_given_alpha}
\alias{cdf_K_given_alpha}
\title{Cumulative probabilities of the cluster count at a fixed concentration}
\usage{
cdf_K_given_alpha(J, alpha, logS)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive Dirichlet process concentration.}

\item{logS}{The matrix returned by \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J}
or a larger number of units.}
}
\value{
A nondecreasing numeric vector of length \code{J + 1}. Element
\code{k + 1} gives \eqn{P(K_J\leq k\mid\alpha)}{P(K_J <= k | alpha)}. The first element is
zero and the last is one.
}
\description{
Compute the probability of at most \eqn{k} occupied clusters under a
Dirichlet process prior for each count from zero through \code{J}.
}
\examples{
logS <- compute_log_stirling(50)
cdf <- cdf_K_given_alpha(50, 2, logS)
mass <- pmf_K_given_alpha(50, 2, logS)
# Two ways to find the probability of at most five clusters.
cdf[5 + 1]
sum(mass[1:6])

}
\seealso{
Other conditional counts:
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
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
