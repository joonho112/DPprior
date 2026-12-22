% Please edit documentation in R/00_constants.R
\name{assert_valid_k}
\alias{assert_valid_k}
\title{Check a single occupied cluster count}
\usage{
assert_valid_k(k, J)
}
\arguments{
\item{k}{One integer from 1 to \code{J}.}

\item{J}{Number of units, already checked by the caller.}
}
\value{
\code{TRUE} invisibly when the input meets these conditions.
Otherwise the function stops with an error.
}
\description{
Check a single occupied cluster count
}
\keyword{internal}
