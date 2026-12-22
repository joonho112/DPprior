% Please edit documentation in R/18_visualization.R
\name{plot_tradeoff_curve}
\alias{plot_tradeoff_curve}
\title{Plot a fitted quantity against the weight on the cluster count loss}
\usage{
plot_tradeoff_curve(
  tradeoff_data,
  metric = c("w1_prob_gt_50", "E_w1", "K_loss", "mu_K", "var_K"),
  target_value = NULL,
  engine = c("ggplot2", "base"),
  base_size = 11,
  title = NULL,
  show = TRUE
)
}
\arguments{
\item{tradeoff_data}{The complete \code{dpprior_tradeoff_curve} returned
by \code{\link[=compute_tradeoff_curve]{compute_tradeoff_curve()}}. Keep the original rows and the
saved fits and conditions attached to the object.}

\item{metric}{Quantity on the vertical axis. The default
\code{"w1_prob_gt_50"} gives the probability that the first size-biased
weight exceeds 0.5. Use \code{"E_w1"} for its mean, \code{"K_loss"} for the
scaled loss in the count moments, or \code{"mu_K"} and \code{"var_K"} for
the fitted mean and variance of the count.}

\item{target_value}{Optional horizontal reference line in the units
of \code{metric}. Adding the line does not change any fit.}

\item{engine}{Use \code{"ggplot2"} (the default) or \code{"base"}. If ggplot2
is unavailable the function uses base graphics.}

\item{base_size}{Base font size in points for ggplot2.}

\item{title}{Optional plot title.}

\item{show}{If \code{TRUE} (the default), draw the plot.}
}
\value{
With ggplot2, a \code{ggplot} object. Set \code{show = FALSE} to
modify it before printing. Base graphics return \code{NULL} invisibly
and draw nothing if \code{show = FALSE}.
}
\description{
Each point corresponds to a requested value of \eqn{\lambda}{lambda}.
Moving to the right gives more weight to matching the count moments.
At \eqn{\lambda=1}{lambda=1} the fit uses only the count target.
}
\details{
A cross marks a finite value for which the fit is incomplete,
unverified or unusable. Inspect \code{status} and the scope of that fit
before interpreting the value. A missing value leaves a gap. Lines
join consecutive points only when both values are available and
both fits are complete, verified and usable. The function stops
if the requested quantity is unavailable for every fit.

In ggplot2, diamonds highlight the smallest requested \eqn{\lambda}{lambda},
0.5 and 1 when they belong to the grid and pass these checks. They
do not indicate a preferred fit. The weight probability always uses
a threshold of 0.5. If the target used another threshold, check
\code{achieved_weight} in \code{tradeoff_data} before adding a reference line.
}
\examples{
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.30)
path <- compute_tradeoff_curve(
  J = 50, K_target = list(mu_K = 5, var_K = 8), target = goal,
  lambda_seq = c(0.25, 0.5, 0.75, 1)
)
path[c("lambda", "status", "verified", "usable", "mu_K", "achieved_weight")]
p <- plot_tradeoff_curve(path, target_value = 0.30, base_size = 10)

}
\seealso{
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}, \code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}

Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_K_prior]{plot_K_prior()}},
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}},
\code{\link[=plot_dual_comparison]{plot_dual_comparison()}},
\code{\link[=plot_dual_dashboard]{plot_dual_dashboard()}},
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}},
\code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}},
\code{\link[=plot_w1_prior]{plot_w1_prior()}},
\code{\link[=theme_DPprior]{theme_DPprior()}}
}
\concept{plots}
\concept{visualization}
