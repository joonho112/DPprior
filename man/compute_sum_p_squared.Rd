% Please edit documentation in R/13_error_bounds.R
\name{compute_sum_p_squared}
\alias{compute_sum_p_squared}
\title{Sum of squared probabilities of starting a new cluster}
\usage{
compute_sum_p_squared(J, alpha)
}
\arguments{
\item{J}{Number of units, an integer from 1 to 500.}

\item{alpha}{One or more positive finite concentration parameters.}
}
\value{
One sum per value of \code{alpha}. The sum is zero for \code{J = 1} and
can exceed one for larger samples.
}
\description{
Given \eqn{\alpha}{alpha}, the first unit starts a cluster. The remaining units
start new clusters independently with probabilities
\eqn{p_i = \alpha/(\alpha+i-1)}{p_i = alpha/(alpha+i-1)}. Thus the mean of \eqn{S_J = K_J - 1}
exceeds its variance by \eqn{\sum_{i=2}^J p_i^2}{sum(i=2,...,J) p_i^2}.
}
\details{
With \eqn{\psi_1}{psi_1} denoting the trigamma function,
\deqn{\sum_{i=2}^J p_i^2 =
  \alpha^2 \{\psi_1(\alpha+1) - \psi_1(\alpha+J)\}.}{sum(i=2,...,J) p_i^2 = alpha^2 * [psi_1(alpha+1) - psi_1(alpha+J)].}
The function sums the squares directly. For large \eqn{\alpha}{alpha}, the two
trigamma values can be nearly equal.
}
\examples{
\dontrun{
DPprior:::compute_sum_p_squared(J = 50, alpha = c(0.5, 1, 2))
}
}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=compute_poissonization_bound]{compute_poissonization_bound()}}
}
\keyword{internal}
