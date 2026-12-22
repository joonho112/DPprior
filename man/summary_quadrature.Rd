% Please edit documentation in R/02_quadrature.R
\name{summary_quadrature}
\alias{summary_quadrature}
\title{Inspect the range of Gamma quadrature nodes and weights}
\usage{
summary_quadrature(a, b, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{a}{Positive, finite Gamma shape.}

\item{b}{Positive, finite Gamma rate.}

\item{M}{Number of quadrature nodes, an integer from 1 to 512
(default 80).}
}
\value{
A list giving the node count (\code{n_nodes}), ranges of
transformed nodes (\code{alpha_range}) and normalized weights
(\code{weight_range}), and the Gamma mean (\code{gamma_mean}) and standard
deviation (\code{gamma_sd}). The two values in \code{coverage} are distances
from the mean to the extreme nodes in standard deviations.
They do not measure probability mass.
}
\description{
The session keeps up to 16 Laguerre rules, indexed by order and
exponent \code{a - 1}. Changing only the rate \code{b} allows reuse of the
rule. \code{\link[=build_gamma_quadrature]{build_gamma_quadrature()}} divides its nodes by the new rate.
}
\examples{
\dontrun{
DPprior:::summary_quadrature(2.5, 1.5, M = 80)
}
}
\keyword{internal}
