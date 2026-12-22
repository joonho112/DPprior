% Please edit documentation in R/18_visualization.R
\name{theme_DPprior}
\alias{theme_DPprior}
\title{Use the DPprior theme in a ggplot2 figure}
\usage{
theme_DPprior(base_size = 11, base_family = "")
}
\arguments{
\item{base_size}{Base font size in points. The default is 11.}

\item{base_family}{Font family. An empty string uses the device default.}
}
\value{
A ggplot2 theme. This function requires the optional package
ggplot2.
}
\description{
Apply the same fonts, grid lines and title alignment as the prior
plots. The theme hides the legend. To show one, add a legend position
after applying the theme, as in the example.
}
\examples{
if (requireNamespace("ggplot2", quietly = TRUE)) {
  d <- data.frame(x = rep(c(1, 2), 2), y = c(0.6, 0.4, 0.4, 0.6),
                  prior = rep(c("A", "B"), each = 2))
  ggplot2::ggplot(d, ggplot2::aes(x, y, color = prior)) +
    ggplot2::geom_point() +
    ggplot2::labs(x = "Cluster count", y = "Prior probability") +
    theme_DPprior() +
    ggplot2::theme(legend.position = "bottom")
}

}
\seealso{
Other plots:
\code{\link[=DPprior_colors]{DPprior_colors()}},
\code{\link[=plot_K_prior]{plot_K_prior()}},
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}},
\code{\link[=plot_dual_comparison]{plot_dual_comparison()}},
\code{\link[=plot_dual_dashboard]{plot_dual_dashboard()}},
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}},
\code{\link[=plot_tradeoff_curve]{plot_tradeoff_curve()}},
\code{\link[=plot_tradeoff_dashboard]{plot_tradeoff_dashboard()}},
\code{\link[=plot_w1_prior]{plot_w1_prior()}}
}
\concept{plots}
\concept{visualization}
