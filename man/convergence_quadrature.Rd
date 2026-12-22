% Please edit documentation in R/02_quadrature.R
\name{convergence_quadrature}
\alias{convergence_quadrature}
\title{Compare Gamma expectations across quadrature orders}
\usage{
convergence_quadrature(
  f,
  a,
  b,
  M_values = c(10, 20, 50, 80, 100),
  true_value = NULL
)
}
\arguments{
\item{f}{Function of one node returning one finite number.}

\item{a}{Positive, finite Gamma shape.}

\item{b}{Positive, finite Gamma rate.}

\item{M_values}{Integer orders from 1 to 512 in the order to compare.
The default is \code{c(10, 20, 50, 80, 100)}.}

\item{true_value}{Optional known expectation for comparison.}
}
\value{
A data frame with the order \code{M} and its \code{estimate}. The
signed \code{change} subtracts the preceding estimate. \code{relative_change}
divides the absolute change by the absolute preceding estimate.
Both are \code{NA} in the first row. Supplying \code{true_value} adds the
absolute \code{error} and \code{relative_error}, which divides that error
by \code{abs(true_value)}. A zero denominator can give \code{Inf} or \code{NaN}.
}
\description{
Evaluate \code{\link[=integrate_gamma]{integrate_gamma()}} at each requested order. A small
change between estimates does not guarantee a small integration
error.
}
\examples{
\dontrun{
DPprior:::convergence_quadrature(identity, 2.5, 1.5,
                       M_values = c(10, 20, 50, 80, 100),
                       true_value = 2.5 / 1.5)
}
}
\keyword{internal}
