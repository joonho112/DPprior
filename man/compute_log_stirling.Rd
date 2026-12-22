% Please edit documentation in R/01_stirling.R
\name{compute_log_stirling}
\alias{compute_log_stirling}
\title{Tabulate unsigned Stirling numbers of the first kind on the log scale}
\usage{
compute_log_stirling(J_max)
}
\arguments{
\item{J_max}{Largest size to include, an integer from 0 to 500.}
}
\value{
A numeric matrix with \code{J_max + 1} rows and as many columns.
Entry \verb{[J + 1, k + 1]} gives the natural logarithm of the count.
The first row represents \code{J = 0} and the first column represents
\code{k = 0}. The diagonal, including \verb{[1, 1]}, is zero because each
count is one. Counts above the diagonal and below the first
entry of the first column are zero, represented by \code{-Inf}.
}
\description{
The number \eqn{|s(J,k)|} counts permutations of \eqn{J} elements
with exactly \eqn{k} disjoint cycles. These numbers enter the
distribution of the number of occupied clusters at a fixed
concentration parameter. The table includes all sizes from zero
through \code{J_max}.
}
\details{
Write \eqn{L_{J,k} = \log |s(J,k)|}{L_(J,k) = log |s(J,k)|}. For \eqn{1 \le k < J}{1 <= k < J}, the
recursion adds two counts on the log scale using \code{\link[=logsumexp]{logsumexp()}}.
\deqn{L_{J,k} = \mathrm{logsumexp}\left(
  L_{J-1,k-1}, \log(J-1) + L_{J-1,k}\right).}{L_(J,k) = logsumexp(L_(J-1,k-1), log(J-1) + L_(J-1,k)).}

Computing a new table takes time and space proportional to the
square of \code{J_max}. Each session keeps only the largest table
computed so far and reuses it for smaller requests.
}
\examples{
logS <- compute_log_stirling(5)
exp(logS[5, 3])                # 11 permutations of 4 elements with 2 cycles
exp(logS[6, 4])                # 35 permutations of 5 elements with 3 cycles
sum(exp(logS[5, ]))            # All 4! permutations

}
\references{
Antoniak, C. E. (1974). Mixtures of Dirichlet Processes with Applications
to Bayesian Nonparametric Problems. \emph{The Annals of Statistics},
2(6), 1152-1174.
}
\seealso{
\code{\link[=validate_stirling]{validate_stirling()}}, \code{\link[=pmf_K_given_alpha]{pmf_K_given_alpha()}}.
}
