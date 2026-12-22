% Please edit documentation in R/07_jacobian.R
\name{.QUAD_NODES_VERIFICATION}
\alias{.QUAD_NODES_VERIFICATION}
\title{Starting order for the score and Jacobian checks}
\usage{
.QUAD_NODES_VERIFICATION
}
\description{
The score check uses 200 nodes by default. \code{\link[=verify_jacobian]{verify_jacobian()}}
starts at 200 and compares derivatives at 400 nodes when using
its defaults. The logarithm in the shape score can slow convergence.
}
\keyword{internal}
