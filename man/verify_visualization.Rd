% Please edit documentation in R/18_visualization.R
\name{verify_visualization}
\alias{verify_visualization}
\title{Check plotting calls with display turned off}
\usage{
verify_visualization(verbose = TRUE)
}
\arguments{
\item{verbose}{If \code{TRUE} (the default), print progress and the
outcome, including the error message if a check fails.}
}
\value{
A single logical value. It is \code{TRUE} if all attempted calls
pass and \code{FALSE} if an error occurs. The check does not assess
the appearance of the plots.
}
\description{
Fit a count prior for 20 units and a soft adjustment at \code{lambda = 1}.
Check that the three individual plots and two dashboards return
\code{NULL} with base graphics and \code{show = FALSE}. When \code{ggplot2} is
available, also check the classes of the three individual plots.
}
\keyword{internal}
