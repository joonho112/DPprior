% Please edit documentation in R/06_pmf_marginal.R
\name{summary_K_marginal}
\alias{summary_K_marginal}
\title{Summarize the prior distribution of the cluster count}
\usage{
summary_K_marginal(
  J,
  a,
  b,
  logS,
  M = .QUAD_NODES_DEFAULT,
  probs = c(0.05, 0.25, 0.5, 0.75, 0.95),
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

\item{probs}{Probabilities for the quantiles, each in \verb{[0, 1]}.
The median is reported separately even when 0.5 is omitted.}

\item{M_verify}{Optional second order, at least \code{max(2 * M, M + 40)}
and at most 512. Omit it for a single, unchecked calculation.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for numerical comparisons.}

\item{strict}{If \code{TRUE}, require \code{M_verify} and stop if verification fails.}
}
\value{
A list containing \code{J}, \code{a}, \code{b}, \code{mean}, \code{var}, \code{sd}, \code{cv},
\code{mode}, \code{median}, \code{quantiles} and the full vectors \code{pmf} and \code{cdf}
indexed from count zero. The integer \code{quantiles} follow the order
of \code{probs}. Their names round percentages to whole numbers.
Use \code{metadata$quantiles} for the original probabilities,
\code{previous_cdf} and \code{achieved_cdf}. See \code{metadata$status} for the
overall check. When the check of the mode finds a tie, \code{mode} is the
smallest tied count and \code{metadata$discrete_verification$mode$tied}
lists them all. Without \code{M_verify}, or if that check fails, \code{mode} is
the count from the first calculation.
}
\description{
Calculate moments, quantiles and the mode of the number of clusters
occupied by \code{J} units. The moments use \code{\link[=pmf_K_marginal]{pmf_K_marginal()}}. For a
calculation from the conditional moments, see
\code{\link[=exact_K_moments]{exact_K_moments()}}.
}
\details{
Discrete quantiles can cover more probability than requested. To see
how much, compare each requested probability with the cumulative
probabilities immediately before and at the corresponding count.
When \code{M_verify} is supplied, the checks include the median, every
requested quantile and the mode. An unresolved comparison gives
status \code{"approximate"} or an error when \code{strict = TRUE}.
}
\examples{
logS <- compute_log_stirling(50)
s <- summary_K_marginal(50, 1.5, 0.5, logS, probs = c(0.025, 0.975),
                        M_verify = 160, strict = TRUE)
s[c("mean", "var", "mode", "median")]
as.data.frame(s$metadata$quantiles)
lo <- s$quantiles[[1]]
hi <- s$quantiles[[2]]
sum(s$pmf[(lo:hi) + 1L])

}
\seealso{
Other marginal count functions:
\code{\link[=K_moments]{K_moments()}},
\code{\link[=cdf_K_marginal]{cdf_K_marginal()}},
\code{\link[=exact_K_moments]{exact_K_moments()}},
\code{\link[=mode_K_marginal]{mode_K_marginal()}},
\code{\link[=pmf_K_marginal]{pmf_K_marginal()}},
\code{\link[=quantile_K_marginal]{quantile_K_marginal()}}
}
\concept{marginal count functions}
\concept{marginal_K}
