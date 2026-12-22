% Please edit documentation in R/13_error_bounds.R
\name{DPprior_error_bounds}
\alias{DPprior_error_bounds}
\title{Assess the A1 approximation at a given sample size}
\usage{
DPprior_error_bounds(
  J,
  a,
  b,
  cJ = log(J),
  M = .QUAD_NODES_DEFAULT,
  M_verify = NULL,
  abs_tol = 1e-10,
  rel_tol = 1e-08,
  strict = FALSE
)
}
\arguments{
\item{J}{Number of units to cluster, an integer from 1 to 500.}

\item{a, b}{Positive shape and rate of the Gamma prior on the
concentration parameter.}

\item{cJ}{Nonnegative scale in the approximate mean for one fewer
than the cluster count. The default is \code{log(J)}.}

\item{M}{Number of quadrature nodes, from 1 to 512. The default is 80.}

\item{M_verify}{Second quadrature order. When available the default
is \code{max(2 * M, M + 40)}, also the minimum allowed. The maximum
is 512. For \code{M > 256} no such order is available.}

\item{abs_tol, rel_tol}{Nonnegative absolute and relative tolerances
for the numerical comparisons.}

\item{strict}{If \code{TRUE}, require the moments, all points examined
in the search over sample sizes, and the marginal bound to pass
their numerical checks.}
}
\value{
A \code{DPprior_error_bounds} object with the inputs \code{J}, \code{a}, \code{b}
and \code{cJ}, the \code{moment_errors}, the conditional and marginal
\code{tv_bounds}, and the \code{recommendation}.

The separate search for \code{threshold_J} uses \code{log(J)} at each of
10, 20, ..., 500, even when the call specifies a different \code{cJ}.
It stops at the first point meeting both cutoffs and returns \code{NA}
if none qualifies. This search leaves intermediate sizes unexamined.
See \code{verification$adequacy_threshold$scan} for the rows checked.

The fields \code{status}, \code{verified} and \code{usable} refer to the numerical
error analysis. A verified calculation can show a large error in
A1. The \code{verification} list gives the checks for each calculation,
and \code{provenance$theorem_crosswalk} identifies the bounds used.
}
\description{
Compare the mean and variance under A1 with the corresponding
finite-sample moments. A separate upper bound limits how much the
probability of any event involving the count can differ under the
two distributions.
}
\details{
The recommendation uses the two percentage errors from
\code{\link[=a1_moment_error]{a1_moment_error()}}. The result is \code{"A1_sufficient"} if the mean
error is below 5 percent and the variance error is below 10 percent.
Otherwise it is \code{"A2_recommended"}. These cutoffs describe accuracy
in the two moments. They do not constrain other features of the
distribution or turn starting values into a verified fit.

At a fixed concentration, two approximations contribute to the
total variation bound. First, a Poisson variable replaces the number
of clusters beyond the first. Second, its mean is replaced by
\eqn{\alpha c_J}{alpha c_J}. See \code{\link[=compute_error_landscape]{compute_error_landscape()}} for the two terms.
Averaging the bound over the same Gamma prior bounds the marginal
distance (Lee, in press, online supplement, equation D.4).

The marginal bound allows for the entire Gamma probability outside
the integration range. This can matter for small shape parameters.
To find this probability, look for \code{omitted_probability} in
\code{verification$marginal_tv$adaptive_selected}.
A Gauss-Laguerre calculation checks the adaptive integral. The latter
supplies the reported bound.
}
\examples{
bounds <- DPprior_error_bounds(50, a = 1.6, b = 1.2, strict = TRUE)
bounds[c("verified", "recommendation", "threshold_J")]
bounds$moment_errors[c("error_mean_rel", "error_var_rel")]
as.numeric(bounds$tv_bounds$marginal)
}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=DPprior_a1]{DPprior_a1()}}, \code{\link[=DPprior_a2_newton]{DPprior_a2_newton()}}.

Other diagnostics:
\code{\link[=DPprior_diagnostics]{DPprior_diagnostics()}},
\code{\link[=compute_error_landscape]{compute_error_landscape()}},
\code{\link[=compute_weight_diagnostics]{compute_weight_diagnostics()}}
}
\concept{diagnostics}
