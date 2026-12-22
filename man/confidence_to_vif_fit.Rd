% Please edit documentation in R/16_DPprior_fit.R
\name{confidence_to_vif_fit}
\alias{confidence_to_vif_fit}
\title{Choose a variance multiplier from a confidence rating}
\usage{
confidence_to_vif_fit(confidence)
}
\arguments{
\item{confidence}{One of \code{"low"}, \code{"medium"}, or \code{"high"}.}
}
\value{
The multiplier 5, 2.5, or 1.5, respectively.
}
\description{
The rating describes how closely the investigator expects the count of
occupied clusters to concentrate around its target mean.
}
\keyword{internal}
