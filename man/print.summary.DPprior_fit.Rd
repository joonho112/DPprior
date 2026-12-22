% Please edit documentation in R/17_s3_methods.R
\name{print.summary.DPprior_fit}
\alias{print.summary.DPprior_fit}
\title{Print a fit summary with optional diagnostics}
\usage{
\method{print}{summary.DPprior_fit}(x, diagnostics = FALSE, max_trace = 10L, ...)
}
\arguments{
\item{x}{A summary returned by \code{\link[=summary.DPprior_fit]{summary.DPprior_fit()}}.}

\item{diagnostics}{If \code{TRUE}, also print any diagnostics in \code{x}.
The default is \code{FALSE}. This option does not run new checks.}

\item{max_trace}{Retained for compatibility. No trace is printed.}

\item{...}{Unused.}
}
\value{
\code{x}, invisibly.
}
\description{
A fit with prior diagnostics includes checks on the cluster count
and the weights. When those checks were omitted, the summary can
still contain details of the numerical method.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
s <- summary(fit, print_output = FALSE)
print(s)
names(s$diagnostics)  # Inspect what diagnostics = TRUE would print

}
