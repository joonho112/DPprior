% Please edit documentation in R/13_error_bounds.R
\name{print.DPprior_error_bounds}
\alias{print.DPprior_error_bounds}
\title{Print the A1 moment errors and bounds}
\usage{
\method{print}{DPprior_error_bounds}(x, ...)
}
\arguments{
\item{x}{A result from \code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}}.}

\item{...}{Ignored.}
}
\value{
The original object \code{x}, invisibly. Use its stored values
for calculations that need more digits.
}
\description{
Display the moment errors as percentages, the total variation bounds
and the result of the search over sample sizes. The conditional row
uses the tabulated concentration closest to the prior mean, when
available. Use \code{\link[=summary.DPprior_error_bounds]{summary.DPprior_error_bounds()}} to see the actual
concentrations.
}
\examples{
x <- DPprior_error_bounds(10, a = 2, b = 8)
print(x)
}
