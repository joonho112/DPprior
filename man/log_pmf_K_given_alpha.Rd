% Please edit documentation in R/04_pmf_conditional.R
\name{log_pmf_K_given_alpha}
\alias{log_pmf_K_given_alpha}
\title{Log probabilities of the cluster count at a fixed concentration}
\usage{
log_pmf_K_given_alpha(J, alpha, logS)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive Dirichlet process concentration.}

\item{logS}{The matrix returned by \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J}
or a larger number of units.}
}
\value{
A numeric vector of length \code{J + 1}. Element \code{k + 1} gives
\eqn{\log P(K_J=k\mid\alpha)}{log P(K_J=k | alpha)}. At least one cluster is occupied,
so the first element, for zero clusters, is \code{-Inf}.
}
\description{
Compute the natural logarithm of the probability of each possible
number of occupied clusters. The log probabilities remain useful
when a probability is too small to represent on its original scale.
}
\details{
For \eqn{k=1,\ldots,J}{k=1,...,J}, the Antoniak distribution gives
\deqn{\log P(K_J=k\mid\alpha) =
\log |s(J,k)| + k\log\alpha - \log\{(\alpha)_J\},}{log P(K_J=k | alpha) = log |s(J,k)| + k * log(alpha) - log((alpha)_J),}
where \eqn{|s(J,k)|} is an unsigned Stirling number of the first
kind and \eqn{(\alpha)_J}{(alpha)_J} is the rising factorial.

The first two terms give the log weights. The function uses the
log-sum-exp formula to normalize them over counts from 1 to \code{J}.
This avoids overflow at large \code{J} and the loss of precision from
subtracting two log gamma values at large \code{alpha}.
}
\examples{
logS <- compute_log_stirling(50)
lp <- log_pmf_K_given_alpha(50, 1e-8, logS)
# Zero clusters are impossible. Fifty are possible but very unlikely.
lp[c(1, 51)]
exp(lp[c(1, 51)])
sum(exp(lp))

}
\seealso{
\code{\link[=compute_log_stirling]{compute_log_stirling()}}

Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}},
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}},
\code{\link[=mode_K_given_alpha]{mode_K_given_alpha()}},
\code{\link[=moments_K_given_alpha]{moments_K_given_alpha()}},
\code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}},
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
