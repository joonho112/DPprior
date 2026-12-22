% Please edit documentation in R/13_error_bounds.R
\name{compute_error_landscape}
\alias{compute_error_landscape}
\title{Tabulate upper bounds on A1 error for a grid of designs}
\usage{
compute_error_landscape(J_seq, alpha_seq, cJ_fun = log)
}
\arguments{
\item{J_seq}{Integer sample sizes from 1 to 500.}

\item{alpha_seq}{Positive values of the concentration parameter.}

\item{cJ_fun}{Function of one sample size returning a finite
nonnegative scale. The default is the natural logarithm.}
}
\value{
A data frame with one row per combination of \code{J} and \code{alpha}.
The columns \code{lambda_exact} and \code{lambda_approx} give the conditional
mean of \eqn{K_J-1} and its approximation \eqn{\alpha c_J}{alpha c_J}.
\code{pois_raw} is the sum of squares above. The columns \code{pois_bound}
and \code{lin_bound} bound the two errors, and \code{total_tv} is their sum
capped at one. None of these columns measures the actual distance.
}
\description{
At each sample size and fixed concentration, bound the total
variation distance between the cluster count distribution and its
shifted Poisson approximation.
}
\details{
Let \eqn{\lambda}{lambda} denote the mean count beyond the first cluster.
For the first bound, the implementation multiplies the sum of the
squared new-cluster probabilities after the first unit by
\eqn{(1-\exp(-\lambda))/\lambda}{(1-exp(-lambda))/lambda}, with limiting value one for the
multiplier at zero. This gives a tighter bound than the multiplier
in Lee (in press, online supplement, equation D.5). The second bound
uses the divergence between the two Poisson distributions and
Pinsker's inequality (equation D.8 for the default scale).
}
\examples{
grid <- compute_error_landscape(c(25, 50, 100), c(0.5, 1, 2, 5))
grid[grid$alpha == 1, c("J", "pois_bound", "lin_bound", "total_tv")]

}
\seealso{
\code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}} for the marginal bound and reference.

Other diagnostics:
\code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}},
\code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}},
\code{\link[=compute_weight_diagnostics]{compute_weight_diagnostics()}}
}
\concept{diagnostics}
