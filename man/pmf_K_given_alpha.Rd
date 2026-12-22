% Please edit documentation in R/04_pmf_conditional.R
\name{pmf_K_given_alpha}
\alias{pmf_K_given_alpha}
\title{Probabilities of the cluster count at a fixed concentration}
\usage{
pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive Dirichlet process concentration.}

\item{logS}{The matrix returned by \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J}
or a larger number of units.}

\item{normalize}{If \code{TRUE} (the default), divide the probabilities
by their sum after exponentiating the log probabilities. If \code{FALSE},
skip this final adjustment. In both cases the log probabilities
have already been normalized.}
}
\value{
A numeric vector of length \code{J + 1} that sums to one up to
rounding error. Element \code{k + 1} gives \eqn{P(K_J=k\mid\alpha)}{P(K_J=k | alpha)}.
The first element is zero because at least one cluster is occupied.
}
\description{
Compute the probability of each number of occupied clusters among
\code{J} units under a Dirichlet process prior with fixed \code{alpha}.
}
\details{
The Antoniak distribution gives the probability of \eqn{k} clusters
for \eqn{k=1,\ldots,J}{k=1,...,J},
\deqn{P(K_J=k\mid\alpha) = |s(J,k)|\frac{\alpha^k}{(\alpha)_J},}{P(K_J=k | alpha) = |s(J,k)| * alpha^k / (alpha)_J,}
where \eqn{|s(J,k)|} is an unsigned Stirling number of the first
kind and \eqn{(\alpha)_J=\alpha(\alpha+1)\cdots(\alpha+J-1)}{(alpha)_J = alpha * (alpha+1) * ... * (alpha+J-1)} is
the rising factorial.

As \eqn{\alpha}{alpha} approaches zero from above, the probability of a
single cluster approaches one. As \eqn{\alpha}{alpha} increases without
bound, the probability of \code{J} distinct clusters approaches one.
Every count from one to \code{J} has positive probability for finite
positive \code{alpha}. A very small probability may round to zero.
Use \code{\link[=log_pmf_K_given_alpha]{log_pmf_K_given_alpha()}} to examine such probabilities.
}
\examples{
J <- 50
logS <- compute_log_stirling(J)
mass <- pmf_K_given_alpha(J, alpha = 2, logS = logS)
mass[5 + 1]  # Probability of exactly five occupied clusters

# Compare moments computed from the probabilities with the finite sums.
k <- 0:J
mu <- sum(k * mass)
c(mean = mu, var = sum((k - mu)^2 * mass))
moments_K_given_alpha(J, 2)

}
\references{
Antoniak, C. E. (1974). Mixtures of Dirichlet Processes with Applications
to Bayesian Nonparametric Problems. \emph{The Annals of Statistics},
2(6), 1152-1174.
}
\seealso{
\code{\link[=mode_K_given_alpha]{mode_K_given_alpha()}}, \code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}}. Use \code{\link[=pmf_K_marginal]{pmf_K_marginal()}} for a Gamma
prior on \code{alpha}.

Other conditional counts:
\code{\link[=cdf_K_given_alpha]{cdf_K_given_alpha()}},
\code{\link[=cv_K_given_alpha]{cv_K_given_alpha()}},
\code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}},
\code{\link[=log_pmf_K_given_alpha]{log_pmf_K_given_alpha()}},
\code{\link[=mean_K_given_alpha]{mean_K_given_alpha()}},
\code{\link[=mode_K_given_alpha]{mode_K_given_alpha()}},
\code{\link[=moments_K_given_alpha]{moments_K_given_alpha()}},
\code{\link[=quantile_K_given_alpha]{quantile_K_given_alpha()}},
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}
}
\concept{conditional counts}
\concept{conditional_K}
