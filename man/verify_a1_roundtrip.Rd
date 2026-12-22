% Please edit documentation in R/10_a1_mapping.R
\name{verify_a1_roundtrip}
\alias{verify_a1_roundtrip}
\title{Recover the approximate count moments from an A1 fit}
\usage{
verify_a1_roundtrip(fit, tol = 1e-08, verbose = TRUE)
}
\arguments{
\item{fit}{A fit from \code{\link[=DPprior_a1]{DPprior_a1()}}. A different method prompts
a warning and may lack the required scaling information.}

\item{tol}{Relative tolerance for each target (default \code{1e-8}).}

\item{verbose}{If \code{TRUE}, print the targets, recovered values,
and relative errors.}
}
\value{
A logical value, returned invisibly. Both absolute relative
errors must be strictly below \code{tol} for \code{TRUE}.
}
\description{
Use the fitted Gamma shape \eqn{a}, rate \eqn{b}, and recorded
scale \eqn{c_J} to reconstruct the moments of the A1 approximation.
If the variance was adjusted, the comparison uses the adjusted
target.
}
\details{
Under A1, \eqn{K_J - 1} has a negative binomial distribution with
size \eqn{a} and probability \eqn{p = b/(b+c_J)}. The implied mean
of \eqn{K_J} is \eqn{1+a(1-p)/p} and its variance is
\eqn{a(1-p)/p^2}. Agreement checks the algebra of the approximation.
Use \code{\link[=exact_K_moments]{exact_K_moments()}} to assess the same parameters at finite \code{J}.
}
\examples{
\dontrun{
fit <- DPprior_a1(J = 50, mu_K = 5, var_K = 8)
DPprior:::verify_a1_roundtrip(fit)
}
}
\keyword{internal}
