% Please edit documentation in R/10_a1_mapping.R
\name{confidence_to_vif}
\alias{confidence_to_vif}
\title{Choose a variance inflation factor for the cluster count}
\usage{
confidence_to_vif(confidence = c("low", "medium", "high"))
}
\arguments{
\item{confidence}{One of \code{"low"}, \code{"medium"} or \code{"high"}. This
function defaults to \code{"low"}. When given only a mean and design
size, \code{\link[=DPprior_fit]{DPprior_fit()}} uses \code{"medium"}.}
}
\value{
One variance inflation factor, 5 for low confidence, 2.5
for medium and 1.5 for high. Multiply the expected count beyond
the first by this factor to obtain the target variance. Of the
three choices, high confidence is closest to the A1 boundary of
one.
}
\description{
Express uncertainty about the number of occupied clusters using
one of three confidence levels. At a fixed target mean, higher
confidence gives a smaller target variance.
}
\examples{
# What variances do these choices imply for an expected five clusters?
levels <- c("low", "medium", "high")
factors <- vapply(levels, confidence_to_vif, numeric(1))
vif_to_variance(5, factors)

}
\seealso{
\code{\link[=vif_to_variance]{vif_to_variance()}}, \code{\link[=DPprior_a1]{DPprior_a1()}}
}
