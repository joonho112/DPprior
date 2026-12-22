% Please edit documentation in R/13_error_bounds.R
\name{compute_poissonization_bound}
\alias{compute_poissonization_bound}
\title{Bound the error of a Poisson approximation with the same mean}
\usage{
compute_poissonization_bound(J, alpha, raw = FALSE)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{alpha}{One or more positive finite concentration parameters.}

\item{raw}{If \code{TRUE}, return the sum of squared probabilities alone.}
}
\value{
One upper bound per value of \code{alpha}, capped at one unless
\code{raw = TRUE}. Both versions give zero for \code{J = 1}.
}
\description{
At fixed \eqn{\alpha}{alpha}, approximate the number of clusters after the first,
\eqn{S_J = K_J - 1}, by a Poisson variable with mean
\eqn{\lambda = E(S_J \mid \alpha)}{lambda = E(S_J | alpha)}. The Chen-Stein bound limits the
total variation distance between these distributions.
}
\details{
The independent indicators of new clusters have probabilities
\eqn{p_i = \alpha/(\alpha+i-1)}{p_i = alpha/(alpha+i-1)} for \eqn{i = 2,\ldots,J}{i = 2,...,J}. Then
\eqn{\lambda = \sum_{i=2}^J p_i}{lambda = sum(i=2,...,J) p_i} and
\deqn{d_{\mathrm{TV}}(\mathcal{L}(S_J \mid \alpha),
  \mathrm{Poisson}(\lambda)) \le
  \frac{1-e^{-\lambda}}{\lambda} \sum_{i=2}^J p_i^2.}{d_TV(Law(S_J | alpha), Poisson(lambda)) <= (1-exp(-lambda))/lambda * sum(i=2,...,J) p_i^2.}
The multiplier tends to one as \eqn{\lambda}{lambda} tends to zero. For positive
\eqn{\lambda}{lambda} it is at most \eqn{\min(1,1/\lambda)}{min(1,1/lambda)}, the multiplier in
equation (D.5) of Lee's online supplement.
}
\examples{
\dontrun{
alpha <- c(0.5, 1, 2, 5)
cbind(alpha, bound = DPprior:::compute_poissonization_bound(50, alpha),
      raw = DPprior:::compute_poissonization_bound(50, alpha, raw = TRUE))
}
}
\references{
Le Cam, L. (1960). An approximation theorem for the Poisson binomial
distribution. \emph{Pacific Journal of Mathematics}, 10(4), 1181-1197.

Chen, L. H. Y. (1975). Poisson approximation for dependent trials.
\emph{The Annals of Probability}, 3(3), 534-545.

Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=compute_sum_p_squared]{compute_sum_p_squared()}}, \code{\link[=compute_linearization_bound]{compute_linearization_bound()}}
}
\keyword{internal}
