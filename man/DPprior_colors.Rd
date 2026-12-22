% Please edit documentation in R/18_visualization.R
\name{DPprior_colors}
\alias{DPprior_colors}
\title{Colors for prior distributions and comparisons}
\usage{
DPprior_colors()
}
\value{
A named list of eight hexadecimal color strings. The other
names are \code{primary}, \code{secondary}, \code{accent}, \code{ink}, \code{warning} and
\code{shade}. The palette can be used with base graphics or ggplot2.
}
\description{
Use the same colors across plots. In comparisons, \code{k_only} marks
the fit to the cluster count and \code{dual} marks the fit that also
accounts for a weight.
}
\examples{
colors <- DPprior_colors()
unlist(colors[c("k_only", "dual")])

}
\seealso{
Other plots:
\code{\link[=plot_K_prior]{plot_K_prior()}},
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
