% Please edit documentation in R/17_s3_methods.R
\name{as.data.frame.DPprior_fit}
\alias{as.data.frame.DPprior_fit}
\title{Tabulate one fit and its scope}
\usage{
\method{as.data.frame}{DPprior_fit}(x, row.names = NULL, optional = FALSE, ...)
}
\arguments{
\item{x}{A \code{DPprior_fit} object.}

\item{row.names}{Optional name for the single row.}

\item{optional}{Ignored. Column names are fixed.}

\item{...}{Unused.}
}
\value{
A one-row data frame.
\itemize{
\item \code{scope}, \code{complete}, \code{verified}, \code{usable}, \code{status}, \code{message},
and \code{guidance} describe the current result. \code{recorded_status},
\code{recorded_verified}, and \code{recorded_usable} refer to the original
calculation, which can precede further checks.
\item \code{J} is the number of units. Compare \code{mu_K} and \code{var_K}, the
target moments used, with \code{achieved_mu_K} and \code{achieved_var_K}.
For A1 these last two describe the approximation.
\item \code{candidate_available} indicates whether a parameter pair is
available. With no pair, Gamma shape \code{a}, rate \code{b}, the mean
\code{mean_alpha}, and coefficient of variation \code{cv_alpha} are \code{NA}.
\item \code{weight_metric} identifies the quantity measured by
\code{weight_target_value} and \code{weight_achieved_value}, if applicable.
\item \code{schema} and \code{migrated} identify the format and whether the fit
was converted. \code{mode}, \code{method}, \code{converged}, and \code{iterations}
describe the calculation. \code{scaling} gives the A1 scaling method.
}
}
\description{
Put the target, fitted moments, and checks in one row. The method
validates the fit before extracting values and leaves the fit unchanged.
}
\details{
For a new count fit with diagnostics, look for \code{scope = "verified"}
and \code{TRUE} in \code{complete}, \code{verified}, and \code{usable}. These indicate
whether the request was completed, the numerical checks passed, and
the result can be used within its scope. Also judge whether the
implied prior makes sense for the study.

All three can be true under \code{"fit_only"}. In that case diagnostics
were omitted. Repeat \code{\link[=DPprior_fit]{DPprior_fit()}} with \code{check_diagnostics = TRUE}
to include them. An A1 approximation supplies starting values only.
A verified hard constraint allows sensitivity analysis only. An
active constraint can count as convergence. A numerical search
boundary calls for review of the parameter limits. Refit a
\code{"history_only"} result before reuse.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8, check_diagnostics = FALSE)
as.data.frame(fit)[c("scope", "complete", "verified", "usable")]

}
\seealso{
\code{\link[=DPprior_fit]{DPprior_fit()}}, \code{\link[=summary.DPprior_fit]{summary.DPprior_fit()}}.
}
