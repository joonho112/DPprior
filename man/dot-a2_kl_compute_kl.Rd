% Please edit documentation in R/12_a2_kl.R
\name{.a2_kl_compute_kl}
\alias{.a2_kl_compute_kl}
\title{Compute Kullback-Leibler divergence from target to fitted probabilities}
\usage{
.a2_kl_compute_kl(target_pmf, induced_pmf)
}
\arguments{
\item{target_pmf}{Target probabilities in a nonempty numeric vector.}

\item{induced_pmf}{Fitted probabilities for the same outcomes in the
same order. Both vectors must have equal length, contain finite
nonnegative values and sum to one within \code{1e-10}.}
}
\value{
A single nonnegative number. A fitted probability of zero
where the target assigns positive probability gives \code{Inf}. Small
negative results within the allowance for rounding and the
tolerance on the sums are set to zero.
}
\description{
For each outcome with positive target probability, weight the natural
logarithm of the ratio of target to fitted probability by the target
probability. See \code{\link[=kl_divergence_pmf]{kl_divergence_pmf()}} for the formula.
}
\keyword{internal}
