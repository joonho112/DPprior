% Please edit documentation in R/10_a1_mapping.R
\name{vif_to_variance}
\alias{vif_to_variance}
\title{Set the count variance as a multiple of the shifted mean}
\usage{
vif_to_variance(mu_K, vif)
}
\arguments{
\item{mu_K}{One or more finite target means, each greater than one.}

\item{vif}{One or more finite variance inflation factors, each at
least one. Smaller factors are rejected.}
}
\value{
A numeric vector of target variances, \code{(mu_K - 1) * vif}.
R recycles the shorter vector in the usual way.
}
\description{
The variance inflation factor (VIF) expresses the target variance
of the number of occupied clusters relative to the expected number
of clusters beyond the first.
}
\details{
A factor of one gives the Poisson variance for the shifted count
\eqn{K_J-1}. This function accepts one, but \code{\link[=DPprior_a1]{DPprior_a1()}} requires
a factor strictly greater than one to use the target unchanged.
Because the conversion takes no design size, it cannot check the
upper bound on the variance for a given number of units.
}
\examples{
# For an expected five clusters, the shifted mean is four.
vif_to_variance(5, c(1, 2))
DPprior_a1(50, 5, var_K = vif_to_variance(5, 2))$parameters

}
\seealso{
\code{\link[=confidence_to_vif]{confidence_to_vif()}}, \code{\link[=cv_alpha_to_variance]{cv_alpha_to_variance()}}
}
