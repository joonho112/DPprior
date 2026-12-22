% Please edit documentation in R/04_pmf_conditional.R
\name{mean_K_from_pmf}
\alias{mean_K_from_pmf}
\title{Conditional mean from the cluster count probabilities}
\usage{
mean_K_from_pmf(J, alpha, logS)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}

\item{logS}{The matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J} or a
larger number of units.}
}
\value{
One conditional mean, \eqn{E(K_J\mid\alpha)}{E(K_J | alpha)}.
}
\description{
Weight each count by its conditional probability.
The probabilities from \code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}} correspond to counts
\code{0:J}. The first probability is zero.
}
\examples{
\dontrun{
logS <- compute_log_stirling(50)
c(probabilities = DPprior:::mean_K_from_pmf(50, 2, logS),
  finite_sum = mean_K_given_alpha(50, 2))
}
}
\keyword{internal}
