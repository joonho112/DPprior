% Please edit documentation in R/24_schema_upgrade.R
\name{upgrade_DPprior_object}
\alias{upgrade_DPprior_object}
\title{Check a saved DPprior object or convert a version 1.1 result}
\usage{
upgrade_DPprior_object(x, verify = TRUE, M_verify = NULL, allow_legacy = FALSE)
}
\arguments{
\item{x}{A saved result, count target or weight target in a supported
format, or a fit or diagnostics object from DPprior 1.1.}

\item{verify}{For a 1.1 fit, check the stored parameter values without
fitting a new prior. For 1.1 diagnostics, \code{TRUE} is required to
recompute the diagnostics from the shape, rate and number of units.}

\item{M_verify}{Optional quadrature order for these new calculations.}

\item{allow_legacy}{If \code{TRUE}, conversion can set \code{recorded_usable}
in \code{as.data.frame(fit)} to \code{TRUE} for a 1.1 A1 approximation
without attached diagnostics. The achieved count moments must
be available from the saved fit or from recomputation. The
\code{usable} column remains \code{FALSE}.}
}
\value{
The checked object or a converted fit or diagnostics object.
The function leaves \code{x} unchanged. If it cannot recognize, validate
or convert the object, it signals an error. An unsupported format
gives a \code{dpprior_serialization_error}.
}
\description{
Use this function to inspect a previous analysis. Keep the original
binary file, the call that produced it, and the R and package versions.
For a new analysis, rerun the call with the current package and check
the fit again.
}
\details{
The function checks results marked \code{dpprior.result/1} or
\code{dpprior.result/2} and targets marked \code{dpprior.target/1} or
\code{dpprior.weight-target/1}. It returns valid objects in these formats
unchanged. For a fit from 2.0.0, read \code{as.data.frame(fit)$scope}.
A fit recorded as converged can have scope \code{"history_only"}. An
incomplete fit remains unsuitable for use.

For version 1.1, pass the whole fit when available. A separate
diagnostics object can fail conversion even when recomputation
succeeds. Inspect 1.1 dual-anchor fits in the original environment.

Every converted 1.1 fit remains an unverified approximation. In
\code{as.data.frame(fit)}, \code{scope} is \code{"history_only"} and \code{complete},
\code{verified} and \code{usable} are all \code{FALSE}. A fresh calculation can
check a stored parameter pair without establishing how it was
chosen. For A2-MN and A2-KL, the converted fit has \code{parameters = NULL}
and \code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}} cannot use it. The same holds for an
A1 fit without saved count moments if \code{verify = FALSE}. Diagnostics
on a retained A1 pair have scope \code{"conditional_only"}.
Refit from the original
targets and run the diagnostics on the new fit.

When moving an analysis between systems, save the object with
\code{saveRDS()} in binary form. Text conversion can round a stored quantity.
The last digits of a calculation can differ between systems, and such
differences are accepted. If a numerical check still fails, leave the
original unchanged, refit from the original inputs, and compare the
results before using them.
}
\examples{
target <- DPprior_target_K(J = 50, mu_K = 5, var_K = 10)
identical(upgrade_DPprior_object(target), target)

}
\seealso{
\code{\link[=DPprior_fit]{DPprior_fit()}}, \code{\link[=DPprior_target_K]{DPprior_target_K()}}
}
