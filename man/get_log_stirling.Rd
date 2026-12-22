% Please edit documentation in R/01_stirling.R
\name{get_log_stirling}
\alias{get_log_stirling}
\title{Look up a log Stirling number for a cluster count}
\usage{
get_log_stirling(J, k, logS)
}
\arguments{
\item{J}{Number of units, a nonnegative integer.}

\item{k}{Integer count of occupied clusters.}

\item{logS}{Square matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}}.}
}
\value{
The natural logarithm \eqn{\log |s(J,k)|}{log |s(J,k)|} for \verb{1 <= k <= J}.
A missing row for such a count raises an error. Other integer
counts give \code{-Inf}, including \code{k = 0} when \code{J = 0}. The table itself
stores zero in its first cell.
}
\description{
Use row \code{J + 1} and column \code{k + 1} in the table of unsigned Stirling
numbers of the first kind.
}
\examples{
\dontrun{
logS <- compute_log_stirling(10)
exp(DPprior:::get_log_stirling(4, 2, logS))  # 11
DPprior:::get_log_stirling(4, 5, logS)
DPprior:::get_log_stirling(4, 0, logS)
}
}
\seealso{
\code{\link[=compute_log_stirling]{compute_log_stirling()}}.
}
\keyword{internal}
