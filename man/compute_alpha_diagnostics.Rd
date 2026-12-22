% Please edit documentation in R/14_diagnostics.R
\name{compute_alpha_diagnostics}
\alias{compute_alpha_diagnostics}
\title{Summarize the prior for the concentration parameter}
\usage{
compute_alpha_diagnostics(a, b)
}
\arguments{
\item{a, b}{Positive Gamma shape and rate for the concentration.}
}
\value{
A list with \code{mean}, \code{sd}, \code{cv}, \code{median} and the 5th, 25th,
50th, 75th and 95th percentiles in \code{quantiles}. The status refers
to these Gamma summaries.
}
\description{
Calculate the Gamma mean, standard deviation and coefficient of
variation analytically. Use \code{stats::qgamma()} for the quantiles.
}
\keyword{internal}
