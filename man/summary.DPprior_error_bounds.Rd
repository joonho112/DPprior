% Please edit documentation in R/13_error_bounds.R
\name{summary.DPprior_error_bounds}
\alias{summary.DPprior_error_bounds}
\title{Inspect the conditional A1 bounds at several concentrations}
\usage{
\method{summary}{DPprior_error_bounds}(object, ...)
}
\arguments{
\item{object}{A result from \code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}}.}

\item{...}{Ignored.}
}
\value{
The original object, invisibly. For the unrounded table use
\code{object$tv_bounds$conditional}.
}
\description{
Print the moment comparison followed by the conditional bounds.
Use the table to see how the two sources of approximation error
vary with the concentration. The total column is an upper bound.
}
\examples{
x <- DPprior_error_bounds(10, a = 2, b = 8)
summary(x)
}
