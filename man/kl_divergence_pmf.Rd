% Please edit documentation in R/12_a2_kl.R
\name{kl_divergence_pmf}
\alias{kl_divergence_pmf}
\title{Kullback-Leibler divergence from one discrete distribution to another}
\usage{
kl_divergence_pmf(p, q, eps = NULL)
}
\arguments{
\item{p}{Target probabilities, in order of outcome.}

\item{q}{Comparison probabilities in the same order. Both vectors
must have the same positive length, contain finite nonnegative
values and sum to one within \code{1e-10}.}

\item{eps}{Deprecated. Leave this argument \code{NULL}. Any other value
gives an error.}
}
\value{
A single nonnegative number, possibly \code{Inf}. For exactly
normalized distributions the mathematical divergence is zero
only when the distributions agree. Small negative values within
the allowance for rounding and the tolerance on the sums are
reported as zero.
}
\description{
Compare two probability mass functions on the same outcomes. The
first distribution supplies the weights in the comparison. Reversing
the arguments can change the result.
}
\details{
With natural logarithms, the divergence from \eqn{p} to \eqn{q} is
\deqn{D_{\mathrm{KL}}(p \parallel q) =
      \sum_{k:p_k>0} p_k \log(p_k/q_k).}{D_KL(p || q) = sum(k with p_k > 0) p_k * log(p_k/q_k).}
An outcome with zero probability under \code{p} contributes nothing. An
outcome with positive probability under \code{p} and zero probability under
\code{q} gives infinite divergence. The function uses both vectors as
supplied, without rescaling or smoothing.
}
\examples{
p <- c(0.2, 0.5, 0.3)
q <- c(0.3, 0.4, 0.3)
kl_divergence_pmf(p, p)
c(forward = kl_divergence_pmf(p, q), reverse = kl_divergence_pmf(q, p))

# Only the second comparison assigns zero probability to a target outcome.
kl_divergence_pmf(c(1, 0), c(0.5, 0.5))
kl_divergence_pmf(c(0.5, 0.5), c(1, 0))

}
\seealso{
\code{\link[=kl_divergence_K]{kl_divergence_K()}} for the distribution of the cluster count.
}
