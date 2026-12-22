% Please edit documentation in R/17_s3_methods.R
\name{plot.DPprior_fit}
\alias{plot.DPprior_fit}
\title{Plot a fitted prior or compare it with the original count fit}
\usage{
\method{plot}{DPprior_fit}(
  x,
  type = c("auto", "dashboard", "alpha", "K", "w1", "dual", "comparison"),
  engine = c("ggplot2", "base"),
  ...
)
}
\arguments{
\item{x}{A \code{DPprior_fit} object with an available parameter pair.}

\item{type}{Which distributions to show.
\itemize{
\item \code{"auto"} (default) compares a current hard or soft fit with its
original count fit. For A1, A2, and retained legacy fits it
shows the single-fit dashboard.
\item \code{"dashboard"} shows all three distributions and a summary table.
\item \code{"alpha"} shows the Gamma density, mean, and central prior interval.
\item \code{"K"} shows probabilities for the cluster count. With ggplot2
the plot marks the target and fitted means. Use \code{show_cdf = TRUE}
to add the cumulative probabilities, scaled to the tallest bar.
The base plot always draws this curve and omits the mean lines.
\item \code{"w1"} shows the first size-biased weight and the probabilities
that it exceeds the two specified thresholds. Shading begins at
the lower threshold. The largest weight has a different distribution.
\item \code{"dual"} and \code{"comparison"} compare a current hard or soft fit
with its original count fit. The ggplot2 display has three
distributions and a table. Base graphics draws the concentration
and weight densities and gives the count comparison in text.
}}

\item{engine}{Use \code{"ggplot2"} (default) or \code{"base"}. If ggplot2 is
unavailable the method uses base graphics.}

\item{...}{Arguments to the selected plotting function. Use \code{show = FALSE}
to skip drawing. For \code{"alpha"} and \code{"dashboard"}, \code{ci_level} sets
the prior probability in the central interval (default 0.95). The
label \code{CI} refers to this prior interval. The dashboard and
comparison accept \code{title}. The ggplot2 font size
\code{base_size} defaults to 10 for comparisons and 11 otherwise.}
}
\value{
With ggplot2, a \code{ggplot} for one distribution or a \code{gtable}
for multiple panels. If the panels cannot be combined, the method
returns their plots as an invisible list. Base graphics returns
\code{NULL} invisibly.
}
\description{
Examine the prior for the concentration parameter, the implied
number of occupied clusters, and the population weight of the
component containing a randomly drawn unit.
}
\details{
Check the scope of the fit before interpreting a plot. A retained
legacy fit can be inspected on its own. Requesting a comparison
without the original count fit raises an error. The starting values
for an older calculation cannot establish that comparison.
}
\examples{
fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
plot(fit, type = "K", engine = "base")
plot(fit, type = "w1", thresholds = c(0.5, 0.8), engine = "base")

}
\seealso{
\code{\link[=plot_prior_dashboard]{plot_prior_dashboard()}} combines the panels from
\code{\link[=plot_alpha_prior]{plot_alpha_prior()}}, \code{\link[=plot_K_prior]{plot_K_prior()}} and \code{\link[=plot_w1_prior]{plot_w1_prior()}} with a
summary table. For two fits, see \code{\link[=plot_dual_comparison]{plot_dual_comparison()}}.
}
