% Please edit documentation in R/17_s3_methods.R
\name{summary.DPprior_fit}
\alias{summary.DPprior_fit}
\title{Compare the requested and fitted cluster counts}
\usage{
\method{summary}{DPprior_fit}(object, print_output = TRUE, ...)
}
\arguments{
\item{object}{A \code{DPprior_fit} object.}

\item{print_output}{Print the summary? Set to \code{FALSE} to collect the
results silently.}

\item{...}{Unused.}
}
\value{
A list of class \code{summary.DPprior_fit}, returned invisibly.
Its main components are
\itemize{
\item \code{target} gives the requested \code{mu_K} and \code{var_K} when supplied and
otherwise the moments implied by the target. \code{var_K_used} is the
variance used for fitting.
\item \code{achieved} gives the fitted moments and, when available, the
largest absolute moment residual. \code{errors} gives absolute errors
relative to the moments used for fitting, in the original units
and as percentages of positive target values.
\item \code{gamma_prior} contains shape \code{a} and rate \code{b}. \code{alpha_summary}
contains the mean, variance, standard deviation, and coefficient
of variation of the concentration parameter. If \code{candidate_available}
is false, these values are \code{NA}, even for a converted fit.
\item \code{weight} identifies the quantity compared and gives its target
and fitted values, when applicable. \code{diagnostics} contains any
checks stored with the fit.
\item \code{schema}, \code{mode}, \code{method}, and \code{iterations} describe the calculation.
Read \code{status}, \code{complete}, \code{verified}, and \code{usable} in light of
\code{scope}, \code{message}, and \code{guidance}.
}
}
\description{
Summarize the Gamma prior for the concentration parameter and the
discrepancies between target and fitted moments of the number of
occupied clusters.
}
\details{
The method checks the fit before extracting values. Check \code{scope}
before interpreting the comparison. In particular, A1 reports
moments under the approximation used to obtain starting values.
A close match there need not hold for the specified number of units.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
s <- summary(fit, print_output = FALSE)
s$scope
c(target = s$target$var_K_used, fitted = s$achieved$var_K)
s$errors$var_K_abs

}
\seealso{
For printed summaries, see \code{\link[=print.DPprior_fit]{print.DPprior_fit()}} and
\code{\link[=print.summary.DPprior_fit]{print.summary.DPprior_fit()}}. Use \code{\link[=as.data.frame.DPprior_fit]{as.data.frame.DPprior_fit()}} for a
single row and \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}} for prior implications.
}
