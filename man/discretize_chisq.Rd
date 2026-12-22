% Please edit documentation in R/12_a2_kl.R
\name{discretize_chisq}
\alias{discretize_chisq}
\title{Construct a cluster count distribution from a scaled chi-squared variable}
\usage{
discretize_chisq(J, df, scale = 1)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{df}{Positive degrees of freedom.}

\item{scale}{Positive multiplier of the chi-squared variable. The
default is 1.}
}
\value{
A vector of \code{J} probabilities starting at count 1. The
\code{"dpprior_pmf_provenance"} attribute reports the probability kept
before rescaling (\code{retained_mass_before_normalization}) and the
probability excluded (\code{omitted_mass}). If the retained probability
is numerically zero, the function stops with an error.
}
\description{
Round a scaled chi-squared variable to the nearest integer and
condition on the rounded value being between 1 and \code{J}. This is
the target distribution used by \code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}} with
\code{method = "chisq"}.
}
\details{
Let \eqn{Y = s X}, where \eqn{s} is \code{scale} and \eqn{X} has a
chi-squared distribution with \eqn{d} degrees of freedom. The mean
of \eqn{Y} is \eqn{s\,d}{s * d} and its variance is \eqn{2s^2d}. To give
\eqn{Y} mean \eqn{\mu}{mu} and variance \eqn{v}, set
\eqn{s = v/(2\mu)}{s = v/(2*mu)} and \eqn{d = 2\mu^2/v}{d = 2*mu^2/v}.

For each count \eqn{k} from 1 through \code{J}, the probability is
\deqn{p_k = \frac{\Pr(k-0.5 < Y \le k+0.5)}
                     {\Pr(0.5 < Y \le J+0.5)}.}{p_k = Pr(k-0.5 < Y <= k+0.5) / Pr(0.5 < Y <= J+0.5).}
Rounding and omitting the two tails can change both moments.
Compare the moments of the resulting distribution with the values
used to set \code{df} and \code{scale}.
}
\examples{
mu <- 5
v <- 8
p <- discretize_chisq(50, df = 2 * mu^2 / v, scale = v / (2 * mu))
k <- seq_along(p)
m <- sum(k * p)
rbind(continuous = c(mean = mu, variance = v),
      discrete = c(mean = m, variance = sum((k - m)^2 * p)))
attr(p, "dpprior_pmf_provenance")$omitted_mass

}
\seealso{
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}}
}
