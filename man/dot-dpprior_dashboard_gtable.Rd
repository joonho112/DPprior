% Please edit documentation in R/18_visualization.R
\name{.dpprior_dashboard_gtable}
\alias{.dpprior_dashboard_gtable}
\title{Arrange four plots in two rows}
\usage{
.dpprior_dashboard_gtable(p1, p2, p3, p4, title = NULL)
}
\arguments{
\item{p1}{A \code{ggplot} object for the upper left panel.}

\item{p2}{A \code{ggplot} object for the upper right panel.}

\item{p3}{A \code{ggplot} object for the lower left panel.}

\item{p4}{A \code{ggplot} object for the lower right panel.}

\item{title}{A single title. Use \code{NULL} (the default) or an empty
string to omit it.}
}
\value{
A \code{gtable} object, or \code{NULL} when \code{gtable} or \code{grid} is
unavailable. In that case the calling dashboard can return the
individual plots. The function does not draw them.
}
\description{
Assemble four \code{ggplot2} panels with \code{grid} and \code{gtable}. The panels
have equal widths and heights. An optional title spans both columns.
}
\keyword{internal}
