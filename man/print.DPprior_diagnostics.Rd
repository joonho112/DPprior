% Please edit documentation in R/14_diagnostics.R
\name{print.DPprior_diagnostics}
\alias{print.DPprior_diagnostics}
\title{Print the prior checks for a fit}
\usage{
\method{print}{DPprior_diagnostics}(x, ...)
}
\arguments{
\item{x}{An object returned by \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}}.}

\item{...}{Unused.}
}
\value{
\code{x}, invisibly.
}
\description{
Read the scope and numerical checks alongside the prior summaries
for the concentration parameter, occupied cluster count, size-biased
weight, and probability of two draws sharing a component.
}
\details{
The two weight probabilities refer to the component containing a
randomly drawn unit. The largest population weight is unavailable
here. If a rule was requested, the printout counts recorded decisions.
Read \code{x$diagnostics$policy_results[[1]]$outcome} to see the decision.

When a calculation was replaced, the display names the method used
and its independent check. Use \code{\link[=summary.DPprior_diagnostics]{summary.DPprior_diagnostics()}} to
obtain the tabulated values at their stored precision.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
d <- DPprior_diagnostics(fit)
print(d)
summary(d)[c("scope", "E_K_J", "SD_K_J")]
as.data.frame(d)[c("P_W_SB_gt_50", "W_max_available")]

}
