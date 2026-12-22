% Please edit documentation in R/18_visualization.R
\name{.dpprior_compute_summary}
\alias{.dpprior_compute_summary}
\title{Collect prior summaries for the plotting functions}
\usage{
.dpprior_compute_summary(
  fit = NULL,
  a = NULL,
  b = NULL,
  J = NULL,
  ci_level = 0.95
)
}
\arguments{
\item{fit}{A \code{DPprior_fit} object with retained Gamma parameters.
When supplied, its parameters and design size take precedence.}

\item{a}{Positive Gamma shape, required when \code{fit} is \code{NULL}.}

\item{b}{Positive Gamma rate, required when \code{fit} is \code{NULL}.}

\item{J}{Number of units from 1 to 500. With direct parameter input
the default is 50.}

\item{ci_level}{Probability in the central prior interval for the
concentration, between zero and one. The default is 0.95.}
}
\value{
A list containing \code{a}, \code{b}, \code{J} and three summaries. The
\code{alpha} list gives the mean, coefficient of variation and prior
interval. The \code{K} list gives probabilities for counts 1 through
\code{J}, cumulative probabilities, moments, mode and numerical checks.
The \code{w1} list gives the mean, median and upper tail probabilities
at 0.5 and 0.9 for the size-biased weight.

With a fit, \code{target} and \code{achieved} give the recorded count
moments. These can differ from the fresh calculation in \code{K}.
The top-level status and scope describe the fit. With direct
parameters, the target moments are \code{NA} and the achieved moments
come from the computed count distribution.
}
\description{
Compute the distribution of the cluster count and summarize the
concentration and the weight of a random unit's component.
}
\keyword{internal}
