% Please edit documentation in R/01_stirling.R
\name{.clear_stirling_cache}
\alias{.clear_stirling_cache}
\title{Discard the Stirling table for this session}
\usage{
.clear_stirling_cache()
}
\value{
\code{TRUE}, invisibly.
}
\description{
Reset the stored table and both request counters before timing a
fresh call to \code{\link[=compute_log_stirling]{compute_log_stirling()}}. Previously returned matrices
remain available to their callers.
}
\keyword{internal}
