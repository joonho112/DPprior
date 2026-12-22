% Please edit documentation in R/01_stirling.R
\name{.stirling_cache_info}
\alias{.stirling_cache_info}
\title{Inspect the Stirling table retained in this session}
\usage{
.stirling_cache_info()
}
\value{
A list with the storage rule (\code{policy}), largest size
(\code{max_J}), counts of requests served from the table (\code{hits})
or requiring a new table (\code{misses}), and the number of tables
(\code{entries}) and their size in \code{bytes}. An empty cache has
\code{entries = 0} and \code{max_J = -1}.
}
\description{
\code{\link[=compute_log_stirling]{compute_log_stirling()}} keeps the largest table computed so far.
A request for the same or a smaller size uses its leading rows
and columns. A larger request replaces the table.
}
\keyword{internal}
