% Please edit documentation in R/03_moments_conditional.R
\name{summary_K_given_alpha}
\alias{summary_K_given_alpha}
\title{Summarize the cluster count at one fixed concentration}
\usage{
summary_K_given_alpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{A single finite, positive concentration.}
}
\value{
A list containing \code{J}, \code{alpha}, the conditional \code{mean},
variance \code{var}, standard deviation \code{sd} and the derivative
\code{dmean_dalpha}. The ratios \code{cv} and \code{dispersion} divide the
standard deviation and variance, respectively, by the mean.
}
\description{
Compute the conditional count moments and the change in the
conditional mean per unit change in concentration.
}
\examples{
\dontrun{
s <- DPprior:::summary_K_given_alpha(50, 2)
s[c("mean", "var", "cv", "dispersion", "dmean_dalpha")]
}
}
\keyword{internal}
