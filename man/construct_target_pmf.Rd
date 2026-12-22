% Please edit documentation in R/12_a2_kl.R
\name{construct_target_pmf}
\alias{construct_target_pmf}
\title{Construct a target distribution for the occupied cluster count}
\usage{
construct_target_pmf(J, target)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{target}{A numeric vector of probabilities or a list with
entries \code{mu_K} and \code{var_K}. Probabilities for counts 1 through
\code{J} must be finite, nonnegative and sum to one within \code{1e-10}.
An optional leading entry for count zero must be exactly zero.
For a list, supply a mean strictly between 1 and \code{J} and a
positive variance no greater than \code{(mu_K - 1) * (J - mu_K)}.}
}
\value{
A list with \code{pmf}, a vector of \code{J} probabilities starting at
count 1, and \code{mu_K} and \code{var_K}. For a supplied vector these are
its mean and variance. The probabilities are used without rescaling.
For a list these are the requested moments. In that case \code{df} and
\code{scale} describe the continuous distribution and \code{mu_K_discrete}
and \code{var_K_discrete} give the moments of \code{pmf}. The field
\code{input_provenance} records the original vector length and sum or
the mass kept and omitted when discretizing.
}
\description{
Supply probabilities for each possible count or use a mean and
variance to specify a scaled chi-squared distribution. With the
second approach, compare the requested moments with those of the
resulting count distribution.
}
\details{
For requested mean \eqn{\mu}{mu} and variance \eqn{v}, set the scale
\eqn{s = v/(2\mu)}{s = v/(2*mu)} and degrees of freedom \eqn{d = 2\mu^2/v}{d = 2*mu^2/v}.
These give the requested moments to the continuous variable
\eqn{s X}, where \eqn{X} has a chi-squared distribution with
\eqn{d} degrees of freedom. Rounding and conditioning on counts
1 through \code{J} can change both moments.

Constructing the target does not establish that a Gamma prior can
attain the requested moments. For example, with \code{J = 30} and a mean
of 3, this function can construct a target from a variance of 1.5.
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}} rejects that request before fitting.
}
\examples{
\dontrun{
uniform <- DPprior:::construct_target_pmf(50, rep(1 / 50, 50))
uniform$mu_K  # 25.5

target <- DPprior:::construct_target_pmf(50, list(mu_K = 5, var_K = 8))
target[c("df", "scale")]  # 6.25 and 0.8
target[c("mu_K", "var_K")]
target[c("mu_K_discrete", "var_K_discrete")]  # About 5.015 and 8.031
}
}
\seealso{
\code{\link[=discretize_chisq]{discretize_chisq()}}, \code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}}
}
\keyword{internal}
