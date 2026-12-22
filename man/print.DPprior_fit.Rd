% Please edit documentation in R/17_s3_methods.R
\name{print.DPprior_fit}
\alias{print.DPprior_fit}
\title{Print the target and fitted prior}
\usage{
\method{print}{DPprior_fit}(x, digits = 4, ...)
}
\arguments{
\item{x}{A \code{DPprior_fit} object.}

\item{digits}{Decimal places for the Gamma shape and rate, by default
four. The fitted count moments use two more decimal places. The
target moments always use four.}

\item{...}{Unused.}
}
\value{
\code{x}, invisibly.
}
\description{
Compare the target mean and variance of the cluster count with the
values reported by the fit. For a fit with a weight target, the
output also compares the target and fitted weight summaries.
}
\details{
Read the scope and status before using a parameter pair. A fit can
retain values for inspection even when the numerical checks fail.
The method checks the fit before printing it and gives guidance when
the parameters are unavailable. For an old fit that needs conversion,
keep the original file and see \code{\link[=upgrade_DPprior_object]{upgrade_DPprior_object()}}.

For calculations, use the stored \code{x$parameters$a} (shape) and
\code{x$parameters$b} (rate). Changing \code{digits} affects only the display.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
print(fit, digits = 2)
fit$parameters$a / fit$parameters$b  # Prior mean of alpha

}
\seealso{
\code{\link[=as.data.frame.DPprior_fit]{as.data.frame.DPprior_fit()}} for the scope of a fit,
\code{\link[=summary.DPprior_fit]{summary.DPprior_fit()}}, \code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}, \code{\link[=DPprior_fit]{DPprior_fit()}}.
}
