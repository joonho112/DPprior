% Please edit documentation in R/18_visualization.R
\name{.dpprior_summary_table_plot}
\alias{.dpprior_summary_table_plot}
\title{Build the prior dashboard's summary table}
\usage{
.dpprior_summary_table_plot(fit, base_size = 11, ci_level = 0.95)
}
\arguments{
\item{fit}{A \code{DPprior_fit} object with retained Gamma parameters.}

\item{base_size}{Base font size in points for the theme. Default 11.}

\item{ci_level}{Probability in the central prior interval for the
concentration, between zero and one. The default is 0.95.}
}
\value{
A \code{ggplot} object. Its data contain \code{Metric} and \code{Value}
labels and a row number. The \code{Mode} row identifies the fitting
approach. A historical dual fit has an additional caution.
}
\description{
Use \code{ggplot2} to display the fit status and scope, the Gamma prior
and its concentration summary, the target count mean, the recorded
count mean and variance, and the quantities those moments describe.
The last weight rows give the mean size-biased weight and its upper
tail probabilities at 0.5 and 0.9.
}
\keyword{internal}
