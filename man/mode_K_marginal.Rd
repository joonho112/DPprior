% Please edit documentation in R/06_pmf_marginal.R
\name{mode_K_marginal}
\alias{mode_K_marginal}
\title{Most likely cluster count under a Gamma prior}
\usage{
mode_K_marginal(
  J,
  a,
  b,
  logS,
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{a, b}{Positive shape and rate of the Gamma prior for the
concentration parameter \eqn{\alpha}{alpha}.}

\item{logS}{Log Stirling numbers from \code{\link[=compute_log_stirling]{compute_log_stirling()}} for
at least \code{J} units.}

\item{M}{Number of quadrature nodes, from 1 to 512. The default is 80.}

\item{M_verify}{Optional second order, at least \code{max(2 * M, M + 40)}
and at most 512. Omit it for a single, unchecked calculation.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for numerical comparisons.}

\item{strict}{If \code{TRUE}, require \code{M_verify} and stop if verification fails.}
}
\value{
One integer between 1 and \code{J}. Inspect \code{status} in the
\code{"marginal_metadata"} attribute. If the check cannot resolve the
mode, the function retains the first mode as \code{"approximate"}
or signals an error when \code{strict = TRUE}.

After a check that found a tie, the element
\code{discrete_verification$mode$tied} of the attribute lists all the
tied counts.
}
\description{
Find the most probable number of clusters among \code{J} units. If the
largest computed probability occurs at several counts, the function
takes the smallest of them.
}
\details{
With \code{M_verify}, the function also checks the mode. Usually both
calculations must give the same mode, and an independent integral must
separate its probability from the next largest one. Two or more counts
can also share the largest probability. If their probabilities are equal
within a small calculation error, each calculation may pick any of them
and the function returns the smallest. Without \code{M_verify} there is no
check, and rounding error decides which of the tied counts is returned.
}
\examples{
logS <- compute_log_stirling(50)
k <- mode_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
p <- pmf_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
c(mode = as.integer(k), probability = p[k + 1L])

}
\seealso{
Other marginal count functions:
\code{\link[=K_moments]{K_moments()}},
\code{\link[=cdf_K_marginal]{cdf_K_marginal()}},
\code{\link[=exact_K_moments]{exact_K_moments()}},
\code{\link[=pmf_K_marginal]{pmf_K_marginal()}},
\code{\link[=quantile_K_marginal]{quantile_K_marginal()}},
\code{\link[=summary_K_marginal]{summary_K_marginal()}}
}
\concept{marginal count functions}
\concept{marginal_K}
