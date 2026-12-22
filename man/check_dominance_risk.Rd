% Please edit documentation in R/14_diagnostics.R
\name{check_dominance_risk}
\alias{check_dominance_risk}
\title{Check a size-biased weight probability (deprecated)}
\usage{
check_dominance_risk(a, b, threshold = 0.5, risk_level = 0.3)
}
\arguments{
\item{a, b}{Positive Gamma shape and rate, respectively.}

\item{threshold}{Population weight strictly between zero and one
(default 0.5).}

\item{risk_level}{Probability from zero to one (default 0.3).}
}
\value{
A single logical value. The function issues a
\code{dpprior_deprecated_warning} and returns \code{TRUE} only if the
exceedance probability is strictly greater than \code{risk_level}.
It neither evaluates the largest weight nor assigns a risk category.
}
\description{
Use \code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}} for the probability that a randomly drawn
unit belongs to a component whose population weight exceeds
\code{threshold}. Use \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}} to request a warning based
on that probability.
}
\examples{
# The same comparison, using the current function
prob_wsb_exceeds(threshold = 0.5, a = 2, b = 1) > 0.3

}
