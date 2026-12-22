% Please edit documentation in R/09_weights_rho.R
\name{rho_conditional_grid}
\alias{rho_conditional_grid}
\title{Compare the probability of sharing a cluster across concentrations}
\usage{
rho_conditional_grid(alpha_grid = seq(0.1, 10, length.out = 100))
}
\arguments{
\item{alpha_grid}{One or more finite, positive concentrations.
The default gives 100 equally spaced values from 0.1 to 10.}
}
\value{
A data frame with one row per concentration in the order
supplied. The column \code{alpha} gives the concentration. The columns
\code{mean}, \code{var} and \code{sd} give the conditional mean, variance and
standard deviation of \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2}.
}
\description{
For each fixed concentration, summarize how the probability that
two independent draws share a cluster varies across draws of the
Dirichlet process weights.
}
\examples{
rho_conditional_grid(c(0.5, 1, 2))
g <- rho_conditional_grid()
plot(g$alpha, g$mean, type = "l", xlab = expression(alpha),
     ylab = "Probability that two units share a cluster")

}
\seealso{
\code{\link[=mean_rho_given_alpha]{mean_rho_given_alpha()}}, \code{\link[=var_rho_given_alpha]{var_rho_given_alpha()}}
}
