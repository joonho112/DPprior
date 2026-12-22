% Please edit documentation in R/18_visualization.R
\name{plot_alpha_prior}
\alias{plot_alpha_prior}
\title{Plot the Gamma prior for the concentration parameter}
\usage{
plot_alpha_prior(
  fit = NULL,
  a = NULL,
  b = NULL,
  engine = c("ggplot2", "base"),
  base_size = 11,
  ci_level = 0.95,
  n_grid = 500,
  show = TRUE
)
}
\arguments{
\item{fit}{A fitted object from \code{\link[=DPprior_fit]{DPprior_fit()}} or a related function
with Gamma parameters and a reported cluster count result. If supplied,
the fit determines the parameters.}

\item{a, b}{Positive Gamma shape and rate when \code{fit} is omitted.}

\item{engine}{Use \code{"ggplot2"} (the default) or \code{"base"}. If ggplot2
is unavailable the function uses base graphics.}

\item{base_size}{Base font size in points for ggplot2.}

\item{ci_level}{Probability in the central interval, between 0 and 1.
The default is 0.95.}

\item{n_grid}{Number of points on the density curve. The default is 500.}

\item{show}{If \code{TRUE} (the default), draw the plot.}
}
\value{
With ggplot2, a \code{ggplot} object. Set \code{show = FALSE} to
modify it before printing. Base graphics return \code{NULL} invisibly
and draw nothing if \code{show = FALSE}.
}
\description{
The horizontal axis gives the concentration parameter \eqn{\alpha}{alpha}
and the vertical axis its prior density. The dashed line marks the
prior mean \eqn{a/b}. The dotted lines mark the endpoints of the
equal-tailed prior interval. The label "CI" refers to the central
probability interval under this prior.
}
\details{
The curve uses a finite grid starting at 0.001. In particular,
for a shape less than one the density increases without bound as
\eqn{\alpha}{alpha} approaches zero. The interval uses Gamma quantiles
calculated independently of the grid.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
alpha_plot <- plot_alpha_prior(fit, ci_level = 0.90)
plot_alpha_prior(a = 1.6, b = 1.2, engine = "base")

}
\seealso{
\code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}

Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_K_prior]{plot_K_prior()}},
\code{\link[=plot_dual_comparison]{plot_dual_comparison()}},
\code{\link[=plot_dual_dashboard]{plot_dual_dashboard()}},
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}},
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}},
\code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}},
\code{\link[=plot_w1_prior]{plot_w1_prior()}},
\code{\link[=theme_DPprior]{theme_DPprior()}}
}
\concept{plots}
\concept{visualization}
