% Please edit documentation in R/18_visualization.R
\name{plot_tradeoff_dashboard}
\alias{plot_tradeoff_dashboard}
\title{Compare weight probabilities and count moments across fits}
\usage{
plot_tradeoff_dashboard(
  tradeoff_data,
  w1_target_prob = NULL,
  engine = c("ggplot2", "base"),
  base_size = 10,
  title = NULL,
  show = TRUE
)
}
\arguments{
\item{tradeoff_data}{The complete \code{dpprior_tradeoff_curve} returned
by \code{\link[=compute_tradeoff_curve]{compute_tradeoff_curve()}}. Keep the original rows and the
saved fits and conditions attached to the object.}

\item{w1_target_prob}{Optional reference probability for the first
panel, marked by a dashed line. The threshold stays at 0.5.}

\item{engine}{Use \code{"ggplot2"} (the default) or \code{"base"}. If ggplot2
is unavailable the function uses base graphics.}

\item{base_size}{Base font size in points for ggplot2.}

\item{title}{Optional overall title for the ggplot2 display.
Base graphics ignore this argument.}

\item{show}{If \code{TRUE} (the default), draw the four panels. Use a wide
graphics window to leave room for the labels.}
}
\value{
With ggplot2, a \code{gtable} object. To draw a saved dashboard
named \code{board}, use \code{grid::grid.draw(board)}. If gtable or grid
is unavailable, the function returns a list of plots invisibly
and shows them separately when \code{show = TRUE}. Base graphics return
\code{NULL} invisibly and draw nothing if \code{show = FALSE}.
}
\description{
The four panels share a horizontal axis, the weight \eqn{\lambda}{lambda}
on the cluster count loss. Read the probability that the first
size-biased weight exceeds 0.5 and its mean in the top row. Read
the fitted mean and variance of the count in the bottom row.
}
\details{
The same checks apply as in \code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}}. A cross marks
a value from a fit that did not pass all checks. Missing values
leave gaps. To inspect the loss in matching the two count moments,
plot \code{metric = "K_loss"} with \code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}}.
}
\examples{
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.30)
path <- compute_tradeoff_curve(
  J = 20, K_target = list(mu_K = 5, var_K = 8), target = goal,
  lambda_seq = c(0.25, 0.5, 1)
)
# Compare the fitted probabilities with a study limit of 0.35.
plot_tradeoff_dashboard(path, w1_target_prob = 0.35, engine = "base")

}
\seealso{
\code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}

Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_K_prior]{plot_K_prior()}},
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}},
\code{\link[=plot_dual_comparison]{plot_dual_comparison()}},
\code{\link[=plot_dual_dashboard]{plot_dual_dashboard()}},
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}},
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}},
\code{\link[=plot_w1_prior]{plot_w1_prior()}},
\code{\link[=theme_DPprior]{theme_DPprior()}}
}
\concept{plots}
\concept{visualization}
