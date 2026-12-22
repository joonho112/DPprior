% Please edit documentation in R/15_dual_anchor.R
\name{dual_anchor_loss}
\alias{dual_anchor_loss}
\title{Evaluate the earlier loss for two count moments and a weight target}
\usage{
dual_anchor_loss(
  a,
  b,
  J,
  K_target,
  w1_target,
  lambda,
  M = .QUAD_NODES_DEFAULT,
  loss_type = c("relative", "adaptive", "absolute"),
  L_K_scale = NULL,
  L_w_scale = NULL
)
}
\arguments{
\item{a, b}{Positive Gamma shape and rate for the concentration.}

\item{J}{Number of units to cluster, from 1 to 500.}

\item{K_target}{List with \code{mu_K} and \code{var_K}, the target count moments.}

\item{w1_target}{Size-biased weight target with one of \code{prob},
\code{quantile} or \code{mean} as in \code{\link[=DPprior_dual]{DPprior_dual()}}.}

\item{lambda}{Weight on the count loss, between zero and one.}

\item{M}{Quadrature order for evaluating the moments.}

\item{loss_type}{Use \code{"absolute"} for differences in the original
units or \code{"relative"} to divide each count error by its target
before squaring. The \code{"adaptive"} option rescales the relative
count loss and the squared weight error.}

\item{L_K_scale, L_w_scale}{Positive divisors for the two adaptive
losses when supplied. They can depend on the optimization path.}
}
\value{
The weighted sum \code{lambda * L_K + (1 - lambda) * L_w}.
Unusable trial values can give a numerical penalty. For a new
comparison with fixed scales see \code{\link[=DPprior_dual_soft]{DPprior_dual_soft()}}.
}
\description{
Combine squared errors in the count moments with a squared error
in a size-biased weight summary. The weight target is an equality.
}
\keyword{internal}
