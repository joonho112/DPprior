% Please edit documentation in R/14_diagnostics.R
\name{as.data.frame.DPprior_diagnostics}
\alias{as.data.frame.DPprior_diagnostics}
\title{Put prior diagnostics in one row}
\usage{
\method{as.data.frame}{DPprior_diagnostics}(x, row.names = NULL, optional = FALSE, ...)
}
\arguments{
\item{x}{An object returned by \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}}.}

\item{row.names}{Must be \code{NULL}. To label a row, assign a name
after conversion.}

\item{optional}{A single logical value. It has no effect on column names.}

\item{...}{Passed to the summary method, which ignores them.}
}
\value{
The one-row data frame returned by \code{summary(x)}, including
the status of the checks and the prior summaries. The example in
\code{\link[=print.DPprior_diagnostics]{print.DPprior_diagnostics()}} shows all three methods for one fit.
}
\description{
Use the same columns as \code{\link[=summary.DPprior_diagnostics]{summary.DPprior_diagnostics()}} to compare
prior checks across fits. Keep the scope of each result in the table.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
d <- DPprior_diagnostics(fit)
tab <- as.data.frame(d)
row.names(tab) <- "50 sites"
tab[c("scope", "J", "E_K_J", "P_W_SB_gt_50")]

}
