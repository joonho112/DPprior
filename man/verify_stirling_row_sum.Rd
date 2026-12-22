% Please edit documentation in R/01_stirling.R
\name{verify_stirling_row_sum}
\alias{verify_stirling_row_sum}
\title{Check row sums of unsigned Stirling numbers}
\usage{
verify_stirling_row_sum(
  logS,
  J_values = 2:10,
  tolerance = 1e-10,
  verbose = TRUE
)
}
\arguments{
\item{logS}{Square matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}}.}

\item{J_values}{Positive integer sizes to check, by default \code{2:10}.}

\item{tolerance}{Absolute tolerance on the log scale (default \code{1e-10}).}

\item{verbose}{If \code{TRUE}, report each comparison and any skipped row.}
}
\value{
\code{TRUE} if each absolute difference is strictly less than
\code{tolerance}. Sizes beyond the table are skipped. The result is
also \code{TRUE} when no rows were checked.
}
\description{
Each permutation of \eqn{J} elements has a unique number of cycles.
Adding the counts over all possible cycle counts therefore gives
\deqn{\sum_{k=1}^{J} |s(J,k)| = J!.}{sum(k=1,...,J) |s(J,k)| = J!.}
The comparison uses \code{\link[=logsumexp_vec]{logsumexp_vec()}} for the log of the sum and
adds the logarithms of the integers from one to \code{J} for the log
factorial.
}
\examples{
\dontrun{
logS <- compute_log_stirling(15)
DPprior:::verify_stirling_row_sum(logS, J_values = 2:10)
}
}
\keyword{internal}
