% Please edit documentation in R/18_visualization.R
\name{plot_dual_comparison}
\alias{plot_dual_comparison}
\title{Compare a count fit with a fit that also accounts for a weight}
\usage{
plot_dual_comparison(
  fit_dual,
  fit_K_only = NULL,
  engine = c("ggplot2", "base"),
  base_size = 10,
  title = NULL,
  show = TRUE
)
}
\arguments{
\item{fit_dual}{A result from \code{\link[=DPprior_dual_hard]{DPprior_dual_hard()}} or
\code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}} that retains fitted parameters and the
original count fit for comparison.}

\item{fit_K_only}{Optional original count fit. Its recorded parameters,
target and other identifying information must match the reference
in \code{fit_dual} exactly. Omit it to use that reference.}

\item{engine}{Use \code{"ggplot2"} (the default) or \code{"base"}. If ggplot2
is unavailable the function uses base graphics.}

\item{base_size}{Base font size in points for ggplot2.}

\item{title}{Optional overall title. The default identifies the
constraint or the weight on the count loss.}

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
Examine how the weight requirement changes the distribution of the
cluster count. Blue marks the original count fit ("K-only") and
orange marks the fit with the additional requirement ("Dual-anchor").
}
\details{
With ggplot2, the top panels compare the Gamma densities for the
concentration and the probabilities of each cluster count. The bars
extend to the larger of the two 99.9th percentiles, up to 50 clusters.
The lower panels compare densities of the first size-biased weight
and give a table of fitted values. The dashed line in the weight
panel always marks 0.5, even if the fit used another threshold.
Check the actual weight requirement in the table.

Base graphics show the two density comparisons and two text panels.
The last panel reports changes in the count moments and percentage
reductions relative to the original fit in the mean weight and the
probability of a weight above 0.5.

A comparison requires a saved reference to the original fit. An older
\code{\link[=DPprior_dual]{DPprior_dual()}} result without that reference cannot be compared by
supplying another fit with similar moments.
}
\examples{
count <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.30)
dual <- DPprior_dual_soft(count, target = goal, lambda = 0.5)
board <- plot_dual_comparison(dual, fit_K_only = count, show = FALSE)
class(board)

}
\seealso{
\code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}

Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_K_prior]{plot_K_prior()}},
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}},
\code{\link[=plot_dual_dashboard]{plot_dual_dashboard()}},
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}},
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}},
\code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}},
\code{\link[=plot_w1_prior]{plot_w1_prior()}},
\code{\link[=theme_DPprior]{theme_DPprior()}}
}
\concept{plots}
\concept{visualization}
