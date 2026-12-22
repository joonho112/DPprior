% Please edit documentation in R/12_a2_kl.R
\name{.a2_kl_induced_pmf}
\alias{.a2_kl_induced_pmf}
\title{Compute the count probabilities implied by a Gamma prior}
\usage{
.a2_kl_induced_pmf(J, a, b, logS, M)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{a, b}{Positive Gamma shape and rate, respectively.}

\item{logS}{Log Stirling table from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, an integer from 1 to 512.}
}
\value{
An unnamed vector of \code{J} probabilities starting at one
cluster. The function drops the initial zero from \code{\link[=pmf_K_marginal]{pmf_K_marginal()}}
and checks the resulting probability vector. It uses a single
quadrature order, so this check cannot establish the accuracy of
the integral.
}
\description{
Average the conditional probabilities of occupying each possible
number of clusters over the Gamma prior on the concentration.
}
\keyword{internal}
