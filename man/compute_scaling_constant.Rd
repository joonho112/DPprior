% Please edit documentation in R/10_a1_mapping.R
\name{compute_scaling_constant}
\alias{compute_scaling_constant}
\title{Scale for the Poisson approximation to the cluster count}
\usage{
compute_scaling_constant(
  J,
  scaling = c("log", "harmonic", "digamma"),
  mu_K = NULL
)
}
\arguments{
\item{J}{Number of units to cluster, an integer of at least 2.}

\item{scaling}{Use \code{"log"} (the default), \code{"harmonic"} or \code{"digamma"}.}

\item{mu_K}{Target mean number of occupied clusters, strictly between
1 and \code{J}. Required only for \code{"digamma"} and otherwise ignored.}
}
\value{
A single number, \eqn{c_J}.
}
\description{
The first unit occupies one cluster. In the A1 approximation, the
number of additional clusters among \code{J} units is Poisson with mean
\eqn{\alpha c_J}{alpha c_J} at concentration \eqn{\alpha}{alpha}. This function computes
the multiplier \eqn{c_J} used by \code{\link[=DPprior_a1]{DPprior_a1()}}.
}
\details{
The default uses \eqn{\log J}{log J}, the leading term for large \eqn{J}.
The harmonic choice uses
\eqn{H_{J-1}=\sum_{i=1}^{J-1}1/i=\psi(J)+\gamma}{H_(J-1) = sum(i=1,...,J-1) 1/i = psi(J) + gamma}, where \eqn{\psi}{psi}
is the digamma function and \eqn{\gamma}{gamma} is Euler's constant.

The digamma choice uses
\eqn{\psi(\tilde{\alpha}+J)-\psi(\tilde{\alpha})}{psi(alpha_tilde+J) - psi(alpha_tilde)}, with
\eqn{\tilde{\alpha}=(\mu_K-1)/\log J}{alpha_tilde = (mu_K-1)/log J}. Values of \eqn{\tilde{\alpha}}{alpha_tilde}
below machine precision are set to \code{.Machine$double.eps}.

For fixed count targets, changing the multiplier changes the initial
Gamma rate and leaves the shape unchanged. Compare the resulting
count moments at the intended \code{J} with \code{\link[=exact_K_moments]{exact_K_moments()}}.
}
\examples{
compute_scaling_constant(50)
compute_scaling_constant(50, "harmonic")
compute_scaling_constant(50, "digamma", mu_K = 5)

}
