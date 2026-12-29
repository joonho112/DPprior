% Please edit documentation in R/14_diagnostics.R
\name{summary.DPprior_diagnostics}
\alias{summary.DPprior_diagnostics}
\title{Extract numerical summaries of a prior}
\usage{
\method{summary}{DPprior_diagnostics}(object, ...)
}
\arguments{
\item{object}{An object returned by \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}}.}

\item{...}{Unused.}
}
\value{
A one-row data frame.
\itemize{
\item Check \code{scope}, \code{complete}, \code{verified}, and \code{usable} before drawing
conclusions. \code{status}, \code{message}, and \code{method} describe the checks.
\code{schema} and \code{migrated} identify the format and any conversion.
\item \code{a} and \code{b} are the Gamma shape and rate. \code{E_alpha} and \code{CV_alpha}
are the mean and coefficient of variation of the concentration
parameter.
\item \code{E_K_J}, \code{SD_K_J}, and \code{Mode_K_J} describe the number of occupied
clusters among \code{J} units. The mode is \code{NA} if the count
distribution is missing or unverified. If several counts share
the largest probability, \code{Mode_K_J} is the smallest of them and
\code{Mode_K_J_tied} is \code{TRUE}. The printed diagnostics name the others.
\item \code{E_W_SB} is the mean population weight of the component containing
a random unit. \code{P_W_SB_gt_50} and \code{P_W_SB_gt_90} give the
probabilities that this weight exceeds 0.5 and 0.9. \code{E_rho} is
the prior probability that two draws share a component.
\item \code{alpha_available}, \code{K_available}, \code{weights_available}, and
\code{coclustering_available} indicate which summaries are present.
\code{W_max_available} is always false. The largest-weight probabilities
\code{P_W_max_gt_50} and \code{P_W_max_gt_90} are \code{NA}. See \code{W_max_guidance}
for how to obtain bounds.
\item \code{n_policy_warnings} counts warnings. Zero is possible even when
a requested comparison was indeterminate.
}
}
\description{
Examine the cluster count and population weights under the same
Gamma prior. The summary gives the quantities at their stored
precision, including the probabilities reported by
\code{\link[=print.DPprior_diagnostics]{print.DPprior_diagnostics()}}.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
d <- DPprior_diagnostics(fit)
s <- summary(d)
s[c("scope", "complete", "verified", "usable")]
s[c("E_W_SB", "E_rho")]

}
\seealso{
\code{\link[=as.data.frame.DPprior_diagnostics]{as.data.frame.DPprior_diagnostics()}}, \code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}.
}
