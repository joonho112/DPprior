% Please edit documentation in R/06_pmf_marginal.R
\name{mean_K_from_marginal_pmf}
\alias{mean_K_from_marginal_pmf}
\title{Compute the mean from the marginal count probabilities}
\usage{
mean_K_from_marginal_pmf(J, a, b, logS, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{logS}{Log Stirling table from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, by default 80.}
}
\value{
The mean \eqn{\sum_{k=1}^J k p_k}{sum(k=1,...,J) k * p_k}.
For a comparison of integration orders, use \code{\link[=summary_K_marginal]{summary_K_marginal()}}
with \code{M_verify}.
}
\description{
Use a single call to \code{\link[=pmf_K_marginal]{pmf_K_marginal()}} at order \code{M}. The first
entry represents count zero and has probability zero.
}
\examples{
\dontrun{
logS <- compute_log_stirling(50)
DPprior:::mean_K_from_marginal_pmf(50, 1.5, 0.5, logS)
}
}
\keyword{internal}
