% Please edit documentation in R/09_weights_rho.R
\name{verify_rho_conditional_variance}
\alias{verify_rho_conditional_variance}
\title{Check the variance of the pair probability at fixed concentrations}
\usage{
verify_rho_conditional_variance(alpha, tol = 1e-12)
}
\arguments{
\item{alpha}{One or more finite, positive concentrations.}

\item{tol}{Absolute tolerance for each difference. The default is \code{1e-12}.}
}
\value{
A logical vector with one result per concentration. Each
entry is \code{TRUE} if the absolute difference is less than \code{tol}.
}
\description{
Compare \code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}} with the difference
\eqn{E(\rho^2\mid\alpha)-E(\rho\mid\alpha)^2}{E(rho^2 | alpha)-E(rho | alpha)^2}. The latter calculation
can lose precision when the two terms are close.
}
\keyword{internal}
