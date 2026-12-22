% Please edit documentation in R/20_elicitation_sensitivity.R
\name{.dpprior_run_elicitation_sensitivity}
\alias{.dpprior_run_elicitation_sensitivity}
\title{Compare priors across elicitation scenarios}
\usage{
.dpprior_run_elicitation_sensitivity(
  J,
  scenarios,
  method = NULL,
  M = .QUAD_NODES_DEFAULT,
  check_diagnostics = TRUE,
  weight_thresholds = c(0.5, 0.9),
  .fit_fun = DPprior_fit,
  .key_fun = .dp_sensitivity_content_key
)
}
\arguments{
\item{J}{Common number of units, an integer from 1 to 500.}

\item{scenarios}{A nonempty list of named input lists or a data frame
with one row per scenario.}

\item{method}{Common fitting method (\code{"A2-MN"}, \code{"A1"} or \code{"A2-KL"}),
or \code{NULL} to leave the choice to individual scenarios and their defaults.}

\item{M}{Common quadrature order, an integer from 10 to 256.}

\item{check_diagnostics}{If \code{TRUE}, request diagnostics for the fits.}

\item{weight_thresholds}{The two cutoffs 0.5 and 0.9 for weight probabilities.}

\item{.fit_fun}{Function to fit one scenario. Defaults to \code{\link[=DPprior_fit]{DPprior_fit()}}.}

\item{.key_fun}{Function that identifies a scenario from its standardized inputs.}
}
\value{
A \code{dpprior_elicitation_sensitivity} object with inputs, outcomes and prior summaries
for the scenarios.
}
\description{
Check all scenarios before fitting any of them. Each fit uses the same
number of units. The comparisons describe how a change in the inputs
affects the prior. They do not measure sensitivity of a posterior analysis.
}
\keyword{internal}
