% Please edit documentation in R/04_pmf_conditional.R
\name{quantile_K_given_alpha}
\alias{quantile_K_given_alpha}
\title{Quantiles of the cluster count at a fixed concentration}
\usage{
quantile_K_given_alpha(p, J, alpha, logS)
}
\arguments{
\item{p}{One or more probabilities between zero and one, inclusive.}

\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive Dirichlet process concentration.}

\item{logS}{The matrix returned by \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J}
or a larger number of units.}
}
\value{
An integer vector with one count for each probability, in
the order supplied. For \code{p = 0} the answer is one, the smallest
possible count. For \code{p = 1} it is \code{J}, even if a cumulative
probability rounded to one at a smaller count.
}
\description{
Find the smallest number of occupied clusters \eqn{k} from one
through \code{J} for which \eqn{P(K_J\leq k\mid\alpha)\geq p}{P(K_J <= k | alpha) >= p}. The
median corresponds to \code{p = 0.5}.
}
\examples{
logS <- compute_log_stirling(50)
quantile_K_given_alpha(c(0, 0.25, 0.5, 0.75, 1), 50, 2, logS)
# The median is the first count with cumulative probability at least 0.5.
k <- quantile_K_given_alpha(0.5, 50, 2, logS)
cdf <- cdf_K_given_alpha(50, 2, logS)
c(below = cdf[k], through = cdf[k + 1])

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
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
