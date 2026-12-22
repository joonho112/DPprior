% Please edit documentation in R/08_weights_w1.R
\name{summary_w1}
\alias{summary_w1}
\title{Summarize the distribution of the first size-biased weight}
\usage{
summary_w1(
  a,
  b,
  probs = c(0.05, 0.25, 0.5, 0.75, 0.95),
  M = .QUAD_NODES_DEFAULT
)
}
\arguments{
\item{a, b}{Positive, finite shape and rate of the Gamma prior for
the concentration parameter.}

\item{probs}{One or more quantile probabilities from zero to one.
Defaults to \code{c(0.05, 0.25, 0.5, 0.75, 0.95)}. Include 0.5 to
obtain the median.}

\item{M}{Number of quadrature nodes for the moments, an integer
from 1 to 512 (default 80).}
}
\value{
A list of class \code{w1_summary}.
\itemize{
\item \code{mean}, \code{var}, and \code{sd} give the prior mean, variance, and standard
deviation. \code{quantiles} is a named vector in the order of \code{probs}.
\code{median} is \code{NA} when the requested quantiles omit \code{q50}.
\item \code{prob_gt_50} and \code{prob_gt_90} give the probabilities that the
size-biased weight exceeds 0.5 and 0.9. For the probability that
any component exceeds a cutoff, use \code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}}.
\item \code{params} records the shape and rate. \code{estimand}, \code{label}, and
\code{conditioning} identify the weight and the Gamma mixture.
\code{provenance$verification} records the independent checks on the
moments and any replacement calculation. Unverified moments
raise an error.
}
}
\description{
For a randomly drawn unit, how much population weight might its
component have? The summary includes the prior probabilities that
this weight exceeds one half and nine tenths.
}
\examples{
s <- summary_w1(a = 2, b = 1, probs = c(0.1, 0.5, 0.9))
s$quantiles
s$prob_gt_50
summary_w1(a = 1.6, b = 1.22)$prob_gt_50

}
\seealso{
\code{\link[=print.w1_summary]{print.w1_summary()}}

Other functions for component weights:
\code{\link[=cdf_w1]{cdf_w1()}},
\code{\link[=density_w1]{density_w1()}},
\code{\link[=mean_w1]{mean_w1()}},
\code{\link[=prob_w1_exceeds]{prob_w1_exceeds()}},
\code{\link[=prob_wmax_exceeds]{prob_wmax_exceeds()}},
\code{\link[=prob_wsb_exceeds]{prob_wsb_exceeds()}},
\code{\link[=quantile_w1]{quantile_w1()}},
\code{\link[=var_w1]{var_w1()}},
\code{\link[=wmax_tail_bounds]{wmax_tail_bounds()}}
}
\concept{functions for component weights}
\concept{weights_w1}
