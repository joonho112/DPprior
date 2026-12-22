% Please edit documentation in R/09_weights_rho.R
\name{print.rho_summary}
\alias{print.rho_summary}
\title{Print a summary of the probability of sharing a cluster}
\usage{
\method{print}{rho_summary}(x, digits = 4, ...)
}
\arguments{
\item{x}{A result from \code{\link[=summary_rho]{summary_rho()}}.}

\item{digits}{Decimal places for the marginal mean and standard
deviation of \eqn{\rho}{rho} and the conditional mean and variance.
The default is four. The Gamma parameters, concentration mean
and standard deviation always use four decimal places. Both
coefficients of variation are percentages with one decimal place.}

\item{...}{Unused.}
}
\value{
\code{x}, invisibly. The stored coefficients of variation are
ratios and all values retain their original precision.
}
\description{
Display the numerical checks and compare the marginal distribution
of \eqn{\rho}{rho} with its distribution at the prior mean concentration.
}
\examples{
s <- summary_rho(a = 2, b = 1)
print(s, digits = 2)
s$cv

}
