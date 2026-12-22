% Please edit documentation in R/08_weights_w1.R
\name{print.w1_summary}
\alias{print.w1_summary}
\title{Print a summary of the first size-biased weight}
\usage{
\method{print}{w1_summary}(x, digits = 4, ...)
}
\arguments{
\item{x}{A result from \code{\link[=summary_w1]{summary_w1()}}.}

\item{digits}{Decimal places for the weight summaries and
probabilities (default four). The Gamma parameters and mean
always use four decimal places. The coefficient of variation of
the concentration parameter is shown as a percentage with two.}

\item{...}{Unused.}
}
\value{
\code{x}, invisibly. Use its stored values for calculations.
}
\description{
Display the Gamma prior, weight summaries, and two probabilities
for the population weight of a random unit's component.
}
\examples{
s <- summary_w1(a = 2, b = 1)
print(s, digits = 2)
s$prob_gt_50

}
