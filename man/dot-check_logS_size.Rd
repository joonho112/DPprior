% Please edit documentation in R/04_pmf_conditional.R
\name{.check_logS_size}
\alias{.check_logS_size}
\title{Check the Stirling table for one cluster count distribution}
\usage{
.check_logS_size(J, logS)
}
\arguments{
\item{J}{A previously validated number of units from 1 to 500.}

\item{logS}{A square numeric matrix from \code{\link[=compute_log_stirling]{compute_log_stirling()}}.}
}
\value{
\code{TRUE}, invisibly. A missing, nonsquare or undersized table
or a nonfinite entry in the required part of the row raises an
error. This check does not recompute the Stirling numbers.
}
\description{
Check the table before using its row for \code{J} units. Entries in
row \code{J + 1} and columns 2 through \code{J + 1} must be finite. These
columns correspond to the possible counts 1 through \code{J}.
}
\keyword{internal}
