% Please edit documentation in R/12_a2_kl.R
\name{kl_divergence_K}
\alias{kl_divergence_K}
\title{Compare target and prior probabilities for the cluster count}
\usage{
kl_divergence_K(target_pmf, a, b, J, M = .QUAD_NODES_DEFAULT)
}
\arguments{
\item{target_pmf}{Nonnegative probabilities for counts 1 through \code{J},
summing to one within \code{1e-10}. A vector of length \code{J + 1} must have
an initial zero for count zero. The function drops this entry and
leaves the remaining probabilities unchanged.}

\item{a, b}{Positive shape and rate of the Gamma prior.}

\item{J}{Number of units, an integer from 1 to 500.}

\item{M}{Number of quadrature nodes, from 10 to 256. The default is 80.}
}
\value{
A single nonnegative divergence, as in \code{\link[=kl_divergence_pmf]{kl_divergence_pmf()}}.
An unavailable verification order raises a
\code{dpprior_marginal_verification_error}. Failure of the numerical
check raises a \code{dpprior_marginal_convergence_error}.
}
\description{
For a proposed Gamma prior on the concentration parameter, calculate
the Kullback-Leibler divergence from the target distribution of
\eqn{K_J} to the distribution implied by the prior. Here \eqn{K_J}
counts the clusters occupied by \code{J} units.
}
\details{
The comparison uses the marginal probabilities in \code{\link[=pmf_K_marginal]{pmf_K_marginal()}}
on the log scale. A very small probability may round to zero when
exponentiated. Using its logarithm avoids treating such an outcome
as impossible. The calculation checks the distribution at a second
order, \code{max(2 * M, M + 40)}, and by separate numerical integration.
}
\examples{
# Give each possible number of clusters the same target probability.
J <- 50
p <- rep(1 / J, J)
kl_divergence_K(p, a = 2, b = 1, J = J)
kl_divergence_K(c(0, p), a = 2, b = 1, J = J)

}
\seealso{
\code{\link[=DPprior_a2_kl]{DPprior_a2_kl()}} to search over the Gamma parameters.
}
