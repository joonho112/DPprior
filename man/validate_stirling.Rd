% Please edit documentation in R/01_stirling.R
\name{validate_stirling}
\alias{validate_stirling}
\title{Check selected entries in a log Stirling table}
\usage{
validate_stirling(logS, verbose = TRUE)
}
\arguments{
\item{logS}{A matrix returned by \code{\link[=compute_log_stirling]{compute_log_stirling()}}.}

\item{verbose}{If \code{TRUE} (the default), report which checks passed,
failed, or were skipped.}
}
\value{
\code{TRUE} if all entries checked agree. The function skips
entries beyond the size of the table. For \code{J_max < 4} it returns
\code{TRUE} without checking any entries. An input that is not a square
matrix returns \code{FALSE}.
}
\description{
Compare up to four unsigned Stirling numbers of the first kind
with their known values. A table through \code{J = 10} includes all
four checks.
}
\details{
After exponentiating and rounding each available entry, the function
checks \eqn{|s(4,2)| = 11}, \eqn{|s(5,3)| = 35},
\eqn{|s(6,3)| = 225}, and \eqn{|s(10,5)| = 269325}.
}
\examples{
logS <- compute_log_stirling(10)
validate_stirling(logS)
validate_stirling(compute_log_stirling(4))  # Only the first check applies

}
