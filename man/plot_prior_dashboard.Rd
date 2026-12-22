% Please edit documentation in R/18_visualization.R
\name{plot_prior_dashboard}
\alias{plot_prior_dashboard}
\title{View the implications of a Gamma prior for one study}
\usage{
plot_prior_dashboard(
  fit,
  engine = c("ggplot2", "base"),
  base_size = 11,
  ci_level = 0.95,
  title = NULL,
  show = TRUE
)
}
\arguments{
\item{fit}{A fit from \code{\link[=DPprior_fit]{DPprior_fit()}} or a related function with Gamma
parameters and a reported cluster count result.}

\item{engine}{Use \code{"ggplot2"} (the default) or \code{"base"}. If ggplot2
is unavailable the function uses base graphics.}

\item{base_size}{Base font size in points for ggplot2.}

\item{ci_level}{Central prior probability for the interval marked
"CI" in the concentration plot. The default is 0.95.}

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
Compare the prior on the concentration parameter with the distributions
it implies for the number of occupied clusters and the population
share of the component containing a randomly drawn unit. The fourth
panel summarizes the fit.
}
\details{
The count panel uses the probabilities at the fitted Gamma parameters.
The summary gives the count moments recorded in the fit. These can
differ for an approximate fit. Check the fit's scope and status
even when the probability calculation passed its numerical checks.
The weight panel shows the first size-biased weight. Its two tail
probabilities refer to population shares above 0.5 and 0.9.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
board <- plot_prior_dashboard(fit, ci_level = 0.90, show = FALSE)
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
\code{\link[=plot_dual_dashboard]{plot_dual_dashboard()}},
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}},
\code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}},
\code{\link[=plot_w1_prior]{plot_w1_prior()}},
\code{\link[=theme_DPprior]{theme_DPprior()}}
}
\concept{plots}
\concept{visualization}
