% Please edit documentation in R/03_moments_conditional.R
\name{verify_underdispersion}
\alias{verify_underdispersion}
\title{Check the conditional variance against the conditional mean}
\usage{
verify_underdispersion(
  J,
  alpha_values = c(0.1, 0.5, 1, 2, 5, 10),
  verbose = TRUE
)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha_values}{A vector of finite, positive concentrations to
check. The default checks 0.1, 0.5, 1, 2, 5 and 10.}

\item{verbose}{If \code{TRUE} (the default), print the mean, variance,
variance-to-mean ratio and result of each check.}
}
\value{
A single logical value, returned invisibly. It is \code{TRUE} if
every comparison passes and \code{FALSE} otherwise. An empty vector
runs no checks and returns \code{TRUE}.
}
\description{
For each specified Dirichlet process concentration, check that the
computed variance of the occupied cluster count is nonnegative and
less than its mean. With one unit the variance is zero.
}
\examples{
verify_underdispersion(50)
ok <- verify_underdispersion(1, c(0.1, 1, 10), verbose = FALSE)
ok

}
\seealso{
\code{\link[=var_K_given_alpha]{var_K_given_alpha()}}, \code{\link[=dispersion_K_given_alpha]{dispersion_K_given_alpha()}}
}
