% Please edit documentation in R/11_a2_newton.R
\name{compare_a1_a2}
\alias{compare_a1_a2}
\title{Compare the moment errors before and after Newton refinement}
\usage{
compare_a1_a2(J, mu_K, var_K, verbose = TRUE)
}
\arguments{
\item{J}{Number of units to cluster, from 3 to 500.}

\item{mu_K, var_K}{Mean and variance of the occupied cluster count.
The pair must be suitable for both methods. In particular,
\code{var_K} must exceed \code{mu_K - 1} for the A1 calculation.}

\item{verbose}{If \code{TRUE}, print a table comparing the two fits.}
}
\value{
Invisibly, a list with \code{a1} and \code{a2}, each giving shape \code{a},
rate \code{b}, fitted \code{mean} and \code{var}, and \code{residual}. The
\code{improvement_ratio} divides the first residual by the larger
of the second residual and \code{1e-15}.
}
\description{
Evaluate the two Gamma priors at the same sample size. The first
uses the starting values from \code{\link[=DPprior_a1]{DPprior_a1()}}. The second uses the
fit from \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.
}
\details{
For each fit the residual is the Euclidean length of the two moment
errors in their original units. The A1 moments are evaluated with a
single quadrature order. Use \code{\link[=exact_K_moments]{exact_K_moments()}} with \code{M_verify}
to check them. The ratio can be very large when the second residual
is close to zero. Inspect the two errors separately before deciding
whether the improvement matters.
}
\examples{
comparison <- compare_a1_a2(50, 5, 8, verbose = FALSE)
rbind(initial = unlist(comparison$a1[c("mean", "var")]),
      refined = unlist(comparison$a2[c("mean", "var")]))

}
