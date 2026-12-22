% Please edit documentation in R/14_diagnostics.R
\name{compute_weight_diagnostics}
\alias{compute_weight_diagnostics}
\title{Summarize the weight of a randomly drawn unit's component}
\usage{
compute_weight_diagnostics(
  a,
  b,
  thresholds = c(0.3, 0.5, 0.7, 0.9),
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08
)
}
\arguments{
\item{a, b}{Positive Gamma shape and rate, respectively.}

\item{thresholds}{One or more population weights strictly between zero
and one. The defaults are 0.3, 0.5, 0.7, and 0.9.}

\item{M}{Number of quadrature nodes for the mean, from 1 to 512
(default 80).}

\item{M_verify}{Number of nodes for the second calculation. The default,
\code{max(2 * M, M + 40)}, is the smallest permitted order. Verification
is unavailable if this exceeds 512.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances for
comparing means. Defaults are \code{1e-10} and \code{1e-8}.}
}
\value{
A list. \code{size_biased} gives the mean, median, quantiles,
\code{thresholds}, and corresponding \code{tail_probability}, along with the
checks on the mean. The top-level \code{mean}, \code{median}, \code{quantiles}, and
\code{prob_exceeds} also refer to the size-biased weight.

The function does not estimate the largest weight. The entry
\code{maximum} records \code{requested = FALSE} and \code{status = "failed"}.
This entry has no bearing on verification of the size-biased mean.
For the probability that any component exceeds a threshold, see
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}} or \code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}.
}
\description{
A random unit is more likely to belong to a component with a large
population weight. The weight of its component therefore has the
size-biased distribution. Calculate its mean, quantiles, and probability
of exceeding each threshold under a Gamma prior for the concentration
parameter.
}
\details{
The function checks the quadrature results against a Laplace integral.
If it uses the latter for the mean, the integral must also agree with
a separate calculation on the log concentration scale. See
\code{size_biased$provenance$evidence} for the original checks. An unverified
mean produces a warning. The tail probabilities have a closed form.
}
\examples{
w <- compute_weight_diagnostics(a = 2, b = 1, thresholds = c(0.5, 0.9))
w$size_biased$verified
w$size_biased$tail_probability

}
\seealso{
Other diagnostics:
\code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}},
\code{\link[=DPprior_error_bounds]{DPprior_error_bounds()}},
\code{\link[=compute_error_landscape]{compute_error_landscape()}}
}
\concept{diagnostics}
