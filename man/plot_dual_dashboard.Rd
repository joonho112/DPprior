% Please edit documentation in R/18_visualization.R
\name{plot_dual_dashboard}
\alias{plot_dual_dashboard}
\title{Inspect a weight constraint or trade-off alongside the count fit}
\usage{
plot_dual_dashboard(
  fit_dual,
  tradeoff_data = NULL,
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

\item{tradeoff_data}{Optional result of \code{\link[=compute_tradeoff_curve]{compute_tradeoff_curve()}}.
If supplied, the function checks the object before drawing. The
panels still describe \code{fit_dual}. To display the whole series,
use \code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}}.}

\item{engine}{Use \code{"ggplot2"} (the default) or \code{"base"}. If ggplot2
is unavailable the function uses base graphics.}

\item{base_size}{Base font size in points for ggplot2.}

\item{title}{Optional overall title.}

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
Draw the comparison in \code{\link[=plot_dual_comparison]{plot_dual_comparison()}} using the original
count fit recorded in the result. For a hard constraint, check
whether the fitted prior satisfies the bound. For a soft target,
compare the losses for the count and the weight at the chosen
\eqn{\lambda}{lambda}.
}
\details{
In the ggplot2 display the table reports the constraint residual
and feasibility for a hard fit, or the count loss, weight loss
and total loss for a soft fit. The blue curves represent the original
fit and the orange curves the adjusted fit. See \code{\link[=plot_dual_comparison]{plot_dual_comparison()}}
for the base graphics layout and required comparison information.
}
\examples{
count <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
goal <- list(metric = "wsb_tail", threshold = 0.5,
             relation = "target", value = 0.30)
soft <- DPprior_dual_soft(count, target = goal, lambda = 0.5)
board <- plot_dual_dashboard(soft, show = FALSE)
class(board)

}
\references{
Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
\emph{Journal of Educational and Behavioral Statistics}.
\href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
}
\seealso{
\code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}

Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_K_prior]{plot_K_prior()}},
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}},
\code{\link[=plot_dual_comparison]{plot_dual_comparison()}},
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}},
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}},
\code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}},
\code{\link[=plot_w1_prior]{plot_w1_prior()}},
\code{\link[=theme_DPprior]{theme_DPprior()}}
}
\concept{plots}
\concept{visualization}
