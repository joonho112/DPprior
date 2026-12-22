#' DPprior: Prior Elicitation for Dirichlet Process Mixture Models
#'
#' @description
#' Choose a Gamma prior for the concentration parameter of a Dirichlet
#' process mixture. Start with the number of units in the study. How many
#' distinct components might they occupy? How uncertain is that count?
#'
#' @details
#' Suppose we expect five clusters among 50 sites. The call
#' `fit <- DPprior_fit(J = 50, mu_K = 5)` uses the default medium
#' confidence, which sets the variance of the count to 10. To use
#' a variance of 8 instead, add `var_K = 8`. For an interval or a
#' distribution over counts, see [DPprior_target_K()].
#'
#' With a mean and variance, [DPprior_fit()] uses A2-MN to match the
#' two moments at the given sample size. A1 supplies approximate starting
#' values. With a target distribution, A2-KL minimizes the Kullback-Leibler
#' divergence from the target to the fitted distribution numerically.
#' The search can end without reaching the global minimum.
#'
#' @section Reading a fit:
#' Inspect `as.data.frame(fit)`. Read `status` to see how the fit ended.
#' For a count fit with diagnostics, check that `scope` is `"verified"`
#' and `complete`, `verified` and `usable` are all true. When diagnostics
#' are omitted, all three can be true for `"fit_only"`. Repeat the fit
#' with diagnostics before using it in a model. If a fitting error is
#' caught as `e`, `e$result` may contain a partial result.
#'
#' Check whether the fitted prior describes a plausible study. For example,
#' [prob_wsb_exceeds()] asks how likely a randomly drawn site is to belong
#' to a component with more than a specified share of the population.
#' [prob_wmax_exceeds()] asks how likely it is that any component has
#' such a share. Neither measures the fraction of the 50 sites in the
#' largest observed cluster.
#'
#' If a limit on a weight is important, use [DPprior_dual_hard()] for
#' a sensitivity analysis. Use [DPprior_dual_soft()] to examine what
#' a reduction in the weight probability costs in terms of the count
#' moments. Start each comparison from the original count fit.
#'
#' For a prior chosen for the study, use the full precision of
#' `fit$parameters$a` for the shape and `fit$parameters$b` for the rate.
#'
#' @section Earlier analyses:
#' Lee (in press) used DPprior 2.0.0. See the
#' \href{https://joonho112.github.io/DPprior-paper-replication/}{replication guide}
#' for that environment. Keep original binary files and rerun the
#' recorded calls for a new analysis. See [upgrade_DPprior_object()]
#' for reading saved results. The earlier equality loss in [DPprior_dual()]
#' gives an unverified approximation. For interactive examples see the
#' \href{https://joonho112.github.io/dpprior-explorer/}{DPprior Explorer}.
#'
#' @seealso [DPprior_a1()], [DPprior_a2_newton()], [DPprior_a2_kl()],
#'   [DPprior_diagnostics()], [DPprior_error_bounds()],
#'   [summary.DPprior_fit()], [plot.DPprior_fit()].
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#' Preprint DOI \doi{10.48550/arXiv.2602.06301}.
#'
#' Lee, J., Che, J., Rabe-Hesketh, S., Feller, A., and Miratrix, L. (2025).
#' Improving the estimation of site-specific effects and their distribution
#' in multisite trials.
#' \emph{Journal of Educational and Behavioral Statistics}, 50(5), 731--764.
#' \doi{10.3102/10769986241254286}
#'
#' @section Acknowledgments:
#' This research was supported by the Institute of Education Sciences, U.S.
#' Department of Education, through Grant R305D240078 to the University of
#' Alabama.
#'
#' The opinions expressed are those of the author and do not represent views of
#' the Institute or the U.S. Department of Education.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats density optim qgamma setNames
#' @importFrom utils capture.output head str tail
## usethis namespace: end
NULL

# Global variables used in ggplot2 aes() and data.table/dplyr operations
# These are column names referenced non-standardly and are not actual global variables
utils::globalVariables(c(

  # ggplot2 aesthetics
  "density", "k", "pmf", "lambda", "mu_K", "var_K",
  "Method", "Metric", "Value", "Component", "Weight", "value",
  "K_only", "Dual",

  # rlang .data pronoun
  ".data"
))
