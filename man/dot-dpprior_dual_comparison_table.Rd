% Please edit documentation in R/18_visualization.R
\name{.dpprior_dual_comparison_table}
\alias{.dpprior_dual_comparison_table}
\title{Tabulate a count fit and its adjustment for a weight target}
\usage{
.dpprior_dual_comparison_table(dual, summ_K, summ_dual, base_size = 11)
}
\arguments{
\item{dual}{The comparison prepared by \code{.dpprior_visualization_dual_view()}
from a hard or soft fit and its recorded count fit.}

\item{summ_K}{Plotting summary for the original count fit, from
\code{.dpprior_compute_summary()}.}

\item{summ_dual}{Corresponding summary for the adjusted prior. Each
summary supplies the concentration mean, mean size-biased weight
and upper tail probabilities at 0.5 and 0.9.}

\item{base_size}{Base font size in points for the theme. Default 11.}
}
\value{
A \code{ggplot} table with columns \code{Metric}, \code{K_only} and \code{Dual}.
For a hard constraint it gives the bound, achieved statistic,
residual, satisfaction and feasibility. For a soft fit it gives
the target, achieved statistic, \code{lambda}, both losses, total loss
and whether the fit is at the endpoint.
}
\description{
Use \code{ggplot2} to compare the original and adjusted priors. The
Gamma parameters, achieved count moments and fit status come from
the two fits. The separate \verb{K PMF verified} row reports checks on
the count probabilities computed for the plot.
}
\keyword{internal}
