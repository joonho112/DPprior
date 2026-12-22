% Please edit documentation in R/18_visualization.R
\name{plot_w1_prior}
\alias{plot_w1_prior}
\title{Plot the prior density of the first size-biased weight}
\usage{
plot_w1_prior(
  fit = NULL,
  a = NULL,
  b = NULL,
  engine = c("ggplot2", "base"),
  base_size = 11,
  thresholds = c(0.5, 0.9),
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

\item{thresholds}{Two increasing shares strictly between 0 and 1.
The default is \code{c(0.5, 0.9)}.}

\item{n_grid}{Number of points on the density curve. The default is 500.}

\item{show}{If \code{TRUE} (the default), draw the plot.}
}
\value{
With ggplot2, a \code{ggplot} object. Set \code{show = FALSE} to
modify it before printing. Base graphics return \code{NULL} invisibly
and draw nothing if \code{show = FALSE}.
}
\description{
The horizontal axis gives the population share of the component
containing a randomly drawn unit. The vertical axis gives the prior
density of this share. To ask whether any component exceeds a given
share, see \code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}}.
}
\details{
Dashed lines mark both thresholds. Shading starts at the first.
The curve is evaluated on a grid just inside the unit interval.
The density can rise sharply near one, and the ggplot2 display may
clip this peak. Read the reported tail probabilities or use
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}} for the probability above either threshold.
These probabilities come from the distribution function.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
weight_plot <- plot_w1_prior(fit, thresholds = c(0.4, 0.5))
prob_wsb_exceeds(c(0.4, 0.5), fit$parameters$a, fit$parameters$b)
direct_plot <- plot_w1_prior(a = 1.6, b = 1.2)

}
\seealso{
\code{\link[=density_w1]{density_w1()}}, \code{\link[=summary_w1]{summary_w1()}}, \code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}

Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_K_prior]{plot_K_prior()}},
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}},
\code{\link[=plot_dual_comparison]{plot_dual_comparison()}},
\code{\link[=plot_dual_dashboard]{plot_dual_dashboard()}},
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}},
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}},
\code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}},
\code{\link[=theme_DPprior]{theme_DPprior()}}
}
\concept{plots}
\concept{visualization}
