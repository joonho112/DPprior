% Please edit documentation in R/18_visualization.R
\name{plot_K_prior}
\alias{plot_K_prior}
\title{Plot prior probabilities for the number of occupied clusters}
\usage{
plot_K_prior(
  fit = NULL,
  J = NULL,
  a = NULL,
  b = NULL,
  engine = c("ggplot2", "base"),
  base_size = 11,
  max_k = NULL,
  show_cdf = FALSE,
  show = TRUE
)
}
\arguments{
\item{fit}{A fitted object from \code{\link[=DPprior_fit]{DPprior_fit()}} or a related function
with Gamma parameters and a reported cluster count result. If supplied,
the fit determines the parameters.}

\item{J}{Number of units, an integer from 1 to 500, when \code{fit} is omitted.}

\item{a, b}{Positive Gamma shape and rate when \code{fit} is omitted.}

\item{engine}{Use \code{"ggplot2"} (the default) or \code{"base"}. If ggplot2
is unavailable the function uses base graphics.}

\item{base_size}{Base font size in points for ggplot2.}

\item{max_k}{Largest count to display. Use \code{J} to show all counts.
If omitted, the display range depends on the mode and upper tail
as described below.}

\item{show_cdf}{If \code{TRUE}, add a cumulative probability curve in
ggplot2. Base graphics always include this curve.}

\item{show}{If \code{TRUE} (the default), draw the plot.}
}
\value{
With ggplot2, a \code{ggplot} object. Set \code{show = FALSE} to
modify it before printing. Base graphics return \code{NULL} invisibly
and draw nothing if \code{show = FALSE}.
}
\description{
Each bar gives the probability that \code{J} units occupy the indicated
number of clusters. These probabilities average over the Gamma
prior for the concentration parameter.
}
\details{
The curve gives the cumulative probability through each count
multiplied by the height of the tallest displayed bar. Use
\code{\link[=cdf_K_marginal]{cdf_K_marginal()}} to read cumulative probabilities on their
original scale. Limiting the display leaves the probabilities and
the summary statistics for the full distribution unchanged.

The default cutoff starts at the 99.9th percentile, capped at 100.
It is then increased if necessary to show at least 15 counts and
at least 10 counts beyond the mode, up to \code{J}.

In ggplot2, a dashed line marks the target mean when available and
a solid line marks the mean reported by the fit. These lines can
coincide. With direct parameters the solid line marks the mean of
the full count distribution. Base graphics omit both mean lines.

The summary above the plot uses the newly computed distribution.
For an A1 fit its mean can differ from the approximate mean stored
in the fit. The plot reports the numerical check on the probabilities
separately from the status of the fit.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
count_plot <- plot_K_prior(fit, show_cdf = TRUE)
direct_plot <- plot_K_prior(J = 50, a = 1.6, b = 1.2, max_k = 12)

}
\seealso{
\code{\link[=pmf_K_marginal]{pmf_K_marginal()}}, \code{\link[=plot.DPprior_fit]{plot.DPprior_fit()}}

Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}},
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
