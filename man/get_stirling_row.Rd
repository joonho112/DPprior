% Please edit documentation in R/01_stirling.R
\name{get_stirling_row}
\alias{get_stirling_row}
\title{Extract the log Stirling numbers for one sample size}
\usage{
get_stirling_row(J, logS)
}
\arguments{
\item{J}{Positive integer size covered by the table.}

\item{logS}{Square matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}}.}
}
\value{
A numeric vector of length \code{J}. Element \code{k} contains
\eqn{\log |s(J,k)|}{log |s(J,k)|} for \eqn{k = 1,\ldots,J}{k = 1,...,J}. An unavailable
row raises an error.
}
\description{
Read row \code{J + 1} of the table, omitting the first column for
zero cycles and any columns beyond \code{J} cycles.
}
\examples{
\dontrun{
logS <- compute_log_stirling(10)
log_s_row <- DPprior:::get_stirling_row(5, logS)
exp(log_s_row)  # Counts for one through five cycles
}
}
\keyword{internal}
