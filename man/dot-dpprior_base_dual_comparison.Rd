% Please edit documentation in R/18_visualization.R
\name{.dpprior_base_dual_comparison}
\alias{.dpprior_base_dual_comparison}
\title{Draw the comparison of two priors with base graphics}
\usage{
.dpprior_base_dual_comparison(dual, title)
}
\arguments{
\item{dual}{The comparison prepared by \code{.dpprior_visualization_dual_view()}
from a hard or soft fit and its recorded count fit.}

\item{title}{A single title. Use \code{NULL} or an empty string to omit it.}
}
\value{
\code{NULL}. The function restores the previous graphics settings.
}
\description{
Draw four panels on the current device. The first two compare
densities of the concentration and the first size-biased weight.
The others summarize the hard constraint or soft losses and the
changes in weight and count summaries. This path works without
\code{ggplot2} or \code{gtable}.
}
\details{
Reductions in the mean size-biased weight and its upper tail
probability at 0.5 are percentages of the original values. A
negative reduction indicates an increase. The displayed count
moments are recomputed from each prior's Gamma parameters.
}
\keyword{internal}
