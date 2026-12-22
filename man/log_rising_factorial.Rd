% Please edit documentation in R/04_pmf_conditional.R
\name{log_rising_factorial}
\alias{log_rising_factorial}
\title{Logarithm of the rising factorial}
\usage{
log_rising_factorial(alpha, J)
}
\arguments{
\item{alpha}{A single finite, positive concentration.}

\item{J}{Number of factors, an integer from 1 to 500.}
}
\value{
A single number, \eqn{\log\{(\alpha)_J\}}{log((alpha)_J)}.
}
\description{
Compute the natural logarithm of the rising factorial (Pochhammer
symbol) \eqn{(\alpha)_J=\alpha(\alpha+1)\cdots(\alpha+J-1)}{(alpha)_J = alpha * (alpha+1) * ... * (alpha+J-1)}.
}
\details{
The identity
\deqn{\log\{(\alpha)_J\}=\log\Gamma(\alpha+J)-\log\Gamma(\alpha)}{log((alpha)_J) = log Gamma(alpha+J) - log Gamma(alpha)}
can lose precision when evaluated by subtraction at large \code{alpha}.
Instead the calculation sums logarithms. For \code{alpha >= J} it
factors \code{alpha} out of each term and uses \code{log1p(r / alpha)} for
\code{r} from 1 to \code{J - 1}. Otherwise it factors out \code{r} and uses
\code{log1p(alpha / r)}. A single factor gives \code{log(alpha)}.
}
\examples{
\dontrun{
exp(DPprior:::log_rising_factorial(2, 3))  # 2 * 3 * 4
exp(DPprior:::log_rising_factorial(1, 5))
factorial(5)
}
}
\keyword{internal}
