% Please edit documentation in R/03_moments_conditional.R
\name{dmean_dalpha}
\alias{dmean_dalpha}
\title{Derivative of the mean cluster count with respect to concentration}
\usage{
dmean_dalpha(J, alpha)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{alpha}{One or more finite, positive concentrations.}
}
\value{
A numeric vector with one derivative per concentration.
The derivative is zero for one unit and positive for larger designs.
}
\description{
Differentiate the conditional mean \eqn{\mu_J(\alpha)=E(K_J\mid\alpha)}{mu_J(alpha)=E(K_J | alpha)}
with the number of units held fixed.
}
\details{
Differentiating the mean gives
\deqn{\frac{d\mu_J}{d\alpha}=\psi(\alpha+J)-\psi(\alpha)
+\alpha\{\psi_1(\alpha+J)-\psi_1(\alpha)\},}{d mu_J/d alpha = psi(alpha+J) - psi(alpha) + alpha * [psi_1(alpha+J)-psi_1(alpha)],}
where \eqn{\psi}{psi} and \eqn{\psi_1}{psi_1} are the digamma and trigamma
functions. The calculation uses the equivalent sum
\eqn{\sum_{r=1}^{J-1}r/(\alpha+r)^2}{sum(r=1,...,J-1) r/(alpha+r)^2}. As \eqn{\alpha}{alpha} approaches
zero from above, the derivatives of both the conditional mean and
the conditional variance approach the harmonic sum \eqn{H_{J-1}}{H_(J-1)}.
}
\examples{
\dontrun{
J <- 50
alpha <- 2
eps <- 1e-6
fd <- (mean_K_given_alpha(J, alpha + eps) -
       mean_K_given_alpha(J, alpha - eps)) / (2 * eps)
abs(fd - DPprior:::dmean_dalpha(J, alpha)) < 1e-5
}
}
\keyword{internal}
