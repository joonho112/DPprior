% Please edit documentation in R/16_DPprior_fit.R
\name{vif_to_variance_fit}
\alias{vif_to_variance_fit}
\title{Calculate the target variance of the cluster count}
\usage{
vif_to_variance_fit(mu_K, vif)
}
\arguments{
\item{mu_K}{Target mean number of occupied clusters. One finite number.}

\item{vif}{One finite multiplier. If it is at most 1, the function warns
and uses 1.01.}
}
\value{
The target variance, \code{vif * (mu_K - 1)}, after any substitution.
}
\description{
The multiplier applies to the mean count in excess of one.
For example, a mean of 5 and a multiplier of 2.5 give a variance of 10.
}
\keyword{internal}
