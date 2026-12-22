% Please edit documentation in R/04_pmf_conditional.R
\name{verify_pmf_all}
\alias{verify_pmf_all}
\title{Check the conditional count distribution over a grid}
\usage{
verify_pmf_all(
  J_values = c(10, 50, 100),
  alpha_values = c(0.5, 1, 2, 5),
  verbose = TRUE
)
}
\arguments{
\item{J_values}{One or more integer design sizes from 1 to 500.
The default checks 10, 50 and 100 units. A single Stirling table
for the largest design serves all the comparisons.}

\item{alpha_values}{Finite, positive concentrations to check. The
default checks 0.5, 1, 2 and 5.}

\item{verbose}{If \code{TRUE} (the default), print the results for each
combination and the overall result.}
}
\value{
A single logical value, invisibly. If every combination
passes, the result is \code{TRUE}. An empty concentration vector runs
no comparisons and also gives \code{TRUE}.
}
\description{
For each combination of design size and concentration, check the
sum of the probabilities, the probability of zero clusters, the
first two moments and the cumulative probabilities. A failed check
skips the remaining comparisons for that combination.
}
\examples{
\dontrun{
DPprior:::verify_pmf_all()
}
}
\keyword{internal}
