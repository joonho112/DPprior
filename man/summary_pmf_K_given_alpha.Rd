% Please edit documentation in R/04_pmf_conditional.R
\name{summary_pmf_K_given_alpha}
\alias{summary_pmf_K_given_alpha}
\title{Summarize the cluster count distribution at a fixed concentration}
\usage{
summary_pmf_K_given_alpha(J, alpha, logS)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}

\item{logS}{The matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for \code{J} or a
larger number of units.}
}
\value{
A list with \code{J} and \code{alpha}, the conditional \code{mean}, \code{var}
and \code{sd}, the \code{mode}, \code{median} and the three \code{quantiles} named
\code{q25}, \code{q50} and \code{q75}. A tie for the mode gives the smaller count.
Element \code{k + 1} of \code{pmf} gives the probability of exactly \code{k}
clusters. The same element of \code{cdf} gives the probability of at
most \code{k} clusters. Both vectors start with zero.
}
\description{
Compute the moments and quantiles from the conditional probabilities
of the number of occupied clusters.
}
\examples{
\dontrun{
logS <- compute_log_stirling(50)
s <- DPprior:::summary_pmf_K_given_alpha(50, 2, logS)
s[c("mean", "var", "mode", "quantiles")]
k <- s$median
c(below = s$cdf[k], through = s$cdf[k + 1])
}
}
\keyword{internal}
