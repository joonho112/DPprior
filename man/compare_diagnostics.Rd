% Please edit documentation in R/14_diagnostics.R
\name{compare_diagnostics}
\alias{compare_diagnostics}
\title{Compare prior diagnostics across fitted models}
\usage{
compare_diagnostics(..., M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{...}{One or more fits. If any name is missing, the function
labels all rows \code{Fit_1}, \code{Fit_2} and so on.}

\item{M}{Retained for older calls. Leave it at 80. Each fit supplies
its own quadrature order.}
}
\value{
A data frame with the fit name followed by the columns from
\code{\link[=summary.DPprior_diagnostics]{summary.DPprior_diagnostics()}}, one row per fit.
}
\description{
Recompute \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}} for each fit using weight
thresholds 0.5 and 0.9.
}
\keyword{internal}
