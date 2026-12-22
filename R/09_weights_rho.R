# =============================================================================
# Module 09: Co-Clustering Probability (rho) Distribution
# =============================================================================
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
#
# This module implements moments of the co-clustering probability
#   rho = sum_{h>=1} w_h^2,
# where (w_h) are the stick-breaking weights under GEM(alpha).
#
# Probabilistic interpretation:
#   rho = P(Z1 = Z2 | w) where Z1, Z2 are cluster labels for two random units.
#
# Conditional moments given alpha (Lee, 2026, Section 4):
#   E[rho | alpha] = 1 / (1 + alpha)
#   E[rho^2 | alpha] = (alpha + 6) / ((alpha+1)(alpha+2)(alpha+3))
#   Var(rho | alpha) = 2 alpha / ((alpha+1)^2 (alpha+2)(alpha+3))
#
# Key identity: E[rho | alpha] = E[w1 | alpha] = 1/(1+alpha)
#   Therefore E[rho | a, b] = E[w1 | a, b], but full distributions differ.
#
# Marginal moments under alpha ~ Gamma(a, b) are computed via Gauss-Laguerre
# quadrature using integrate_gamma() (Module 02).
# =============================================================================


# =============================================================================
# Conditional Moments Given alpha
# =============================================================================

#' Probability that two units share a cluster at a fixed concentration
#'
#' Given population weights \eqn{w_h}, two independently drawn units
#' belong to the same cluster with probability
#' \eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2}. Average this probability over
#' the Dirichlet process weights at a fixed concentration.
#'
#' @param alpha One or more finite, positive concentration parameters.
#'
#' @return A numeric vector with one mean \eqn{1/(1+\alpha)}{1/(1+alpha)} for each
#'   value of `alpha`.
#'
#' @details
#' For fixed weights, the probability that the second unit joins the
#' first is the weight of the first unit's component. This size-biased
#' weight has a \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)} distribution. Its mean
#' therefore equals the mean of \eqn{\rho}{rho}.
#'
#' The probability approaches one as \eqn{\alpha}{alpha} approaches zero from
#' above and approaches zero as \eqn{\alpha}{alpha} increases without bound.
#' At `alpha = 1` the probability is one half.
#'
#' @examples
#' mean_rho_given_alpha(c(0.5, 1, 2, 5, 10))
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @concept co_clustering
#' @family functions for co-clustering
#' @export
mean_rho_given_alpha <- function(alpha) {

  assert_positive(alpha, "alpha")
  1 / (1 + alpha)
}


#' Second moment of the probability of sharing a cluster at fixed concentration
#'
#' For given population weights, \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2} is the
#' probability that two independent draws share a cluster. Average
#' its square over the weights at each fixed concentration.
#'
#' @param alpha One or more finite, positive concentrations.
#'
#' @return A numeric vector with one second moment per concentration,
#'   \eqn{E(\rho^2\mid\alpha)=(\alpha+6)/\{(\alpha+1)(\alpha+2)(\alpha+3)\}}{E(rho^2 | alpha) = (alpha+6) / ((alpha+1)*(alpha+2)*(alpha+3))}.
#'   Subtracting the squared conditional mean gives the variance.
#'
#' @details
#' The calculation uses ratios to avoid a large denominator. For
#' the variance itself, [var_rho_given_alpha()] avoids the loss of
#' precision that can arise from subtracting nearly equal moments.
#'
#' @keywords internal
mean_rho_sq_given_alpha <- function(alpha) {
  assert_positive(alpha, "alpha")

  # Evaluate as a product of bounded ratios.  The algebraically equivalent
  # direct product in the denominator overflows around sqrt(.Machine$xmax),
  # long before the second moment itself underflows.
  (1 / (alpha + 1)) * ((alpha + 6) / (alpha + 2)) /
    (alpha + 3)
}


#' Variation in the probability of sharing a cluster at fixed concentration
#'
#' For given weights, \eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2} is the
#' probability that two independent draws share a cluster. Compute
#' how much this probability varies across draws of the weights at
#' the same Dirichlet process concentration.
#'
#' @param alpha One or more finite, positive concentration parameters.
#'
#' @return A numeric vector with one conditional variance for each
#'   value of `alpha`.
#'
#' @details
#' The first stick has weight \eqn{V} with distribution
#' \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}. The remaining weights, rescaled to
#' sum to one, give an independent copy \eqn{\rho'}{rho'} of \eqn{\rho}{rho}.
#' Thus \eqn{\rho=V^2+(1-V)^2\rho'}{rho = V^2 + (1-V)^2 * rho'}. Squaring and taking expectations
#' gives
#' \deqn{E(\rho^2\mid\alpha)=
#' \frac{\alpha+6}{(\alpha+1)(\alpha+2)(\alpha+3)}.}{E(rho^2 | alpha) = (alpha+6) / ((alpha+1)*(alpha+2)*(alpha+3)).}
#' Subtracting the square of the mean \eqn{1/(1+\alpha)}{1/(1+alpha)} gives
#' \deqn{\mathrm{Var}(\rho\mid\alpha)=
#' \frac{2\alpha}{(1+\alpha)^2(2+\alpha)(3+\alpha)}.}{Var(rho | alpha) = 2*alpha / ((1+alpha)^2*(2+alpha)*(3+alpha)).}
#' The variance approaches zero as \eqn{\alpha}{alpha} approaches zero from
#' above or increases without bound. It reaches its maximum between
#' these limits.
#'
#' @examples
#' # Variation in the probability and variation in a single pair's outcome.
#' p <- mean_rho_given_alpha(1)
#' c(probability = var_rho_given_alpha(1), indicator = p * (1 - p))
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @concept co_clustering
#' @family functions for co-clustering
#' @export
var_rho_given_alpha <- function(alpha) {
  assert_positive(alpha, "alpha")

  # Keep every intermediate bounded.  In particular, avoid forming
  # (alpha + 1)^2 * (alpha + 2) * (alpha + 3), which can overflow while the
  # mathematically positive variance is still representable.
  2 * (alpha / (alpha + 1)) / (alpha + 1) /
    (alpha + 2) / (alpha + 3)
}


# =============================================================================
# Marginal Moments (alpha ~ Gamma(a, b))
# =============================================================================

#' Prior probability that two units share a cluster
#'
#' Average the probability that two independent draws from the same
#' population share a cluster, first over the Dirichlet process weights
#' and then over the Gamma prior on the concentration \eqn{\alpha}{alpha}.
#'
#' @param a Positive, finite shape of the Gamma prior.
#' @param b Positive, finite rate of the Gamma prior.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80.
#'
#' @return One probability. The function raises an error if it cannot
#'   verify the numerical calculation independently.
#'
#' @details
#' Given the population weights, the probability is
#' \eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2}. Its conditional mean given
#' \eqn{\alpha}{alpha} is \eqn{1/(1+\alpha)}{1/(1+alpha)}. The marginal mean averages
#' this expression over the prior. Fixing `alpha` at `a / b` generally
#' gives a different answer.
#'
#' The size-biased weight of a random unit's component has the same
#' mean as \eqn{\rho}{rho}, though the two distributions differ. Whether
#' the probability is plausible depends on the units being clustered.
#'
#' The function checks the quadrature result using the Gamma Laplace
#' transform. If these calculations disagree, the Laplace integral
#' can replace the quadrature result after a separate check by
#' integration over \eqn{\log\alpha}{log(alpha)}.
#'
#' @examples
#' # Compare a random concentration with one fixed at its prior mean.
#' c(mixed = mean_rho(a = 2, b = 1), fixed = mean_rho_given_alpha(2))
#' mean_w1(a = 2, b = 1)
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @seealso [mean_w1()]
#'
#' @concept co_clustering
#' @family functions for co-clustering
#' @export
mean_rho <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  assert_positive(a, "a")
  assert_positive(b, "b")
  .dp_weight_scalar(a, b, M, "mean")
}


#' Prior second moment of the probability of sharing a cluster
#'
#' Average the squared probability \eqn{\rho^2}{rho^2} over the Dirichlet
#' process weights and the Gamma prior on the concentration. For
#' given weights, \eqn{\rho}{rho} is the probability that two independent
#' draws share a cluster.
#'
#' @param a Positive, finite shape of the Gamma prior on concentration.
#' @param b Positive, finite rate of the Gamma prior.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80.
#'
#' @return One second moment, \eqn{E(\rho^2)}{E(rho^2)}. The calculation adds
#'   the prior variance to the square of the prior mean. It raises an
#'   error if either moment cannot be verified.
#'
#' @keywords internal
mean_rho_sq <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  assert_positive(a, "a")
  assert_positive(b, "b")
  moments <- .dp_weight_moments(a, b, M, components = "var_rho")
  .dp_weight_require(moments)
  moments$value[["mean"]]^2 + moments$value[["var_rho"]]
}


#' Prior variance of the probability of sharing a cluster
#'
#' Compute the variance of \eqn{\rho=\sum_{h=1}^{\infty}w_h^2}{rho = sum(h=1,...,Inf) w_h^2} across
#' draws of the Dirichlet process weights and their concentration.
#' For given weights, \eqn{\rho}{rho} is the probability that two independent
#' draws belong to the same cluster.
#'
#' @param a Positive, finite shape of the Gamma prior on the concentration.
#' @param b Positive, finite rate of the Gamma prior.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80.
#'
#' @return One variance. The function raises an error if it cannot
#'   verify the numerical calculation independently.
#'
#' @details
#' The law of total variance gives
#' \deqn{\mathrm{Var}(\rho)=E\{\mathrm{Var}(\rho\mid\alpha)\}
#' +\mathrm{Var}\{E(\rho\mid\alpha)\}.}{Var(rho) = E[Var(rho | alpha)] + Var[E(rho | alpha)].}
#' The first term averages [var_rho_given_alpha()] over the Gamma
#' prior. The second measures how much the conditional mean
#' \eqn{1/(1+\alpha)}{1/(1+alpha)} varies under that prior.
#'
#' The size-biased weight of a random unit's component has the same
#' conditional mean as \eqn{\rho}{rho} but a different conditional variance.
#' The marginal variances therefore differ as well.
#'
#' @examples
#' c(pair_probability = var_rho(a = 2, b = 1),
#'   size_biased_weight = var_w1(a = 2, b = 1))
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @seealso [var_w1()]
#'
#' @concept co_clustering
#' @family functions for co-clustering
#' @export
var_rho <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  assert_positive(a, "a")
  assert_positive(b, "b")
  .dp_weight_scalar(a, b, M, "var_rho")
}


#' Coefficient of variation of the probability of sharing a cluster
#'
#' For given population weights, \eqn{\rho}{rho} is the probability that
#' two independent draws share a cluster. Divide its prior standard
#' deviation by its prior mean, allowing both the weights and the
#' Dirichlet process concentration to vary.
#'
#' @param a Positive, finite shape of the Gamma prior on the concentration.
#' @param b Positive, finite rate of the Gamma prior.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80.
#'
#' @return One ratio, \eqn{\sqrt{\mathrm{Var}(\rho)}/E(\rho)}{sqrt(Var(rho))/E(rho)}.
#'   The function raises an error if it cannot verify the moments.
#'
#' @examples
#' cv_rho(a = 2, b = 1)
#' sqrt(var_rho(2, 1)) / mean_rho(2, 1)
#'
#' @concept co_clustering
#' @family functions for co-clustering
#' @export
cv_rho <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  assert_positive(a, "a")
  assert_positive(b, "b")
  moments <- .dp_weight_moments(a, b, M, components = "var_rho")
  .dp_weight_require(moments)
  sqrt(moments$value[["var_rho"]]) / moments$value[["mean"]]
}


# =============================================================================
# Summary Functions
# =============================================================================

#' Summarize the prior probability of sharing a cluster
#'
#' Given the population weights, \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2} is the
#' probability that two independent draws belong to the same cluster.
#' Summarize its variation over the weights and the Gamma prior on
#' the concentration. Compare this with fixing the concentration at
#' its prior mean.
#'
#' @param a Positive, finite shape of the Gamma prior.
#' @param b Positive, finite rate of the Gamma prior.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80. Use at most 256 to allow a higher-order check.
#' @param M_verify Number of nodes for the check, an integer from
#'   `max(2 * M, M + 40)` to 512. The default uses the lower limit
#'   if available. For `M > 256`, leave this argument `NULL` and
#'   `strict = FALSE` to inspect an unverified calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for comparing the moments. The defaults are `1e-10` and `1e-8`.
#' @param strict If `TRUE`, stop when the check is unavailable or the
#'   moments cannot be verified. By default the function warns and
#'   returns the unverified summary for inspection.
#'
#' @details
#' The function compares quadrature results at two orders and checks
#' them against a Gamma Laplace integral. If quadrature fails, a separate
#' integration over \eqn{\log\alpha}{log(alpha)} must confirm the Laplace result
#' before it can be used. For each comparison, the tolerance is at most
#' `1e-10`. The checks also account for numerical uncertainty and limit
#' relative discrepancies for small moments.
#'
#' @return A `rho_summary` list. The marginal `mean`, `var`, `sd` and
#'   `cv` describe \eqn{\rho}{rho}. The list `params` holds the Gamma shape
#'   and rate. The list `alpha_prior` gives the mean, standard deviation
#'   and coefficient of variation of the concentration.
#'
#'   The list `conditional_at_alpha_mean` gives `alpha = a / b` and the
#'   conditional mean and variance of \eqn{\rho}{rho} at that concentration.
#'   These entries are `NA` if the prior mean cannot be represented as
#'   a finite, positive number.
#'
#'   Check `status`, `verified` and `usable` before using the results.
#'   For `"approximate"` both flags are `FALSE`. Read `message` and
#'   examine `verification` for each moment. The field `method` names
#'   the calculation and `provenance$evidence` retains the comparisons.
#'   The fields `estimand`, `label` and `units` identify the probability.
#'   These checks concern numerical accuracy. The plausibility of the
#'   probability depends on the study.
#'
#' @examples
#' s <- summary_rho(a = 2, b = 1, strict = TRUE)
#' s[c("status", "verified", "usable")]
#' c(mixed = s$mean, fixed = s$conditional_at_alpha_mean$mean)
#'
#' @seealso [mean_rho()], [var_rho()], [summary_w1()]
#' @export
summary_rho <- function(
    a, b, M = .QUAD_NODES_DEFAULT, M_verify = NULL,
    abs_tol = 1e-10, rel_tol = 1e-8, strict = FALSE) {
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  strict <- .dpprior_validate_control(strict, "strict", type = "logical")
  controls <- .marginal_verification_controls(
    M, M_verify, abs_tol, rel_tol, strict = FALSE
  )
  if (is.null(controls$M_verify) && controls$verification_available) {
    controls <- .marginal_verification_controls(
      controls$M,
      M_verify = controls$M_verification_required,
      abs_tol = controls$abs_tol, rel_tol = controls$rel_tol,
      strict = strict
    )
  } else if (strict) {
    controls <- .marginal_verification_controls(
      controls$M, controls$M_verify,
      controls$abs_tol, controls$rel_tol, strict = TRUE
    )
  }

  moments <- .rho_verified_pair(a, b, controls)
  mean_val <- moments$value[["mean"]]
  var_val <- moments$value[["var_rho"]]
  sd_val <- sqrt(var_val)
  mean_audit <- moments$audit$mean
  var_audit <- moments$audit$var_rho
  verified <- moments$verified
  status <- if (verified) "converged" else "approximate"
  message <- if (verified) {
    "rho mean and variance passed independent verification"
  } else {
    "rho moments are unverified or disagree at the required refinement order"
  }
  if (strict && !verified) {
    stop(.dpprior_new_condition(
      message,
      classes = c(
        "dpprior_rho_convergence_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      result = list(mean = mean_audit, variance = var_audit, evidence = moments$evidence),
      code = "rho_quadrature_disagreement"
    ))
  }

  if (!verified) warning(message, call. = FALSE)

  # alpha prior summary
  alpha_mean <- a / b
  alpha_sd <- sqrt(a) / b
  alpha_cv <- 1 / sqrt(a)

  # Conditional moments at E[alpha] (plug-in estimate)
  # The plug-in comparison can exceed machine range even when the
  # independently integrated marginal distribution is well resolved.
  plugin_ok <- is.finite(alpha_mean) && alpha_mean > 0
  cond_mean <- if (plugin_ok) mean_rho_given_alpha(alpha_mean) else NA_real_
  cond_var <- if (plugin_ok) var_rho_given_alpha(alpha_mean) else NA_real_
  if (!plugin_ok) alpha_mean <- NA_real_
  if (!is.finite(alpha_sd) || alpha_sd == 0) alpha_sd <- NA_real_

  result <- list(
    status = status,
    usable = verified,
    verified = verified,
    message = message,
    estimand = "rho",
    label = "Conditional pairwise co-clustering probability",
    units = "probability",
    mean = mean_val,
    var = var_val,
    sd = sd_val,
    cv = sd_val / mean_val,
    params = list(a = a, b = b),
    alpha_prior = list(
      mean = alpha_mean,
      sd = alpha_sd,
      cv = alpha_cv
    ),
    conditional_at_alpha_mean = list(
      alpha = alpha_mean,
      mean = cond_mean,
      var = cond_var
    ),
    method = moments$label,
    verification = list(mean = mean_audit, variance = var_audit),
    provenance = c(list(
      schema_version = 2L,
      plugin_available = plugin_ok
    ), moments$provenance)
  )

  class(result) <- "rho_summary"
  result
}

# Keep the selected value and its actual verifier together. Two scalar
# calls can independently return the very same Laplace replacement.
.rho_verified_pair <- function(a, b, controls) {
  x <- .dp_weight_moments(
    a, b, controls$M, controls$M_verify, components = "var_rho",
    abs_tol = controls$abs_tol, rel_tol = controls$rel_tol, require_order = TRUE
  )
  x$label <- if (x$is_fallback) "log-laplace-marginal-moments" else
    "gauss-laguerre-marginal-moments"
  x$provenance <- list(
    selected_method = if (x$is_fallback) x$method else "gauss_laguerre",
    verification_method = if (x$is_fallback) x$evidence$fallback_verifier$engine else
      if (!is.na(x$evidence$orders$used)) "gauss_laguerre",
    evidence = x$evidence,
    selected_order = if (!x$is_fallback) controls$M,
    verification_order = if (!x$is_fallback && !is.null(controls$M_verify))
      x$evidence$orders$used,
    verification_order_required = controls$M_verification_required,
    verification_available = controls$verification_available,
    is_fallback = x$is_fallback
  )
  x
}


#' Print a summary of the probability of sharing a cluster
#'
#' Display the numerical checks and compare the marginal distribution
#' of \eqn{\rho}{rho} with its distribution at the prior mean concentration.
#'
#' @param x A result from [summary_rho()].
#' @param digits Decimal places for the marginal mean and standard
#'   deviation of \eqn{\rho}{rho} and the conditional mean and variance.
#'   The default is four. The Gamma parameters, concentration mean
#'   and standard deviation always use four decimal places. Both
#'   coefficients of variation are percentages with one decimal place.
#' @param ... Unused.
#'
#' @return `x`, invisibly. The stored coefficients of variation are
#'   ratios and all values retain their original precision.
#'
#' @examples
#' s <- summary_rho(a = 2, b = 1)
#' print(s, digits = 2)
#' s$cv
#'
#' @export
print.rho_summary <- function(x, digits = 4, ...) {
  cat("Co-Clustering Probability (rho) Summary\n")
  cat(strrep("=", 50), "\n\n")

  cat(sprintf("Status:      %s\n", toupper(x$status)))
  cat(sprintf("Verified:    %s\n", if (isTRUE(x$verified)) "yes" else "no"))
  cat(sprintf("Estimand:    %s (%s)\n", x$estimand, x$label))
  cat(sprintf("Method:      %s\n", x$method))
  if (!isTRUE(x$verified)) {
    cat(sprintf("Caveat:      %s\n", x$message))
  }
  cat("\n")

  cat(sprintf("Gamma prior: alpha ~ Gamma(%.4f, %.4f)\n",
              x$params$a, x$params$b))
  cat(sprintf("E[alpha] = %.4f, SD(alpha) = %.4f, CV(alpha) = %.1f%%\n\n",
              x$alpha_prior$mean, x$alpha_prior$sd, 100 * x$alpha_prior$cv))

  cat("Marginal distribution of rho:\n")
  cat(strrep("-", 35), "\n")
  cat(sprintf("  Mean:   %.*f\n", digits, x$mean))
  cat(sprintf("  SD:     %.*f\n", digits, x$sd))
  cat(sprintf("  CV:     %.1f%%\n", 100 * x$cv))

  cat(sprintf("\nConditional at E[alpha] = %.4f (plug-in):\n", x$conditional_at_alpha_mean$alpha))
  cat(strrep("-", 35), "\n")
  cat(sprintf("  E[rho | E[alpha]]:   %.*f\n", digits, x$conditional_at_alpha_mean$mean))
  cat(sprintf("  Var(rho | E[alpha]): %.*f\n", digits, x$conditional_at_alpha_mean$var))

  invisible(x)
}


# =============================================================================
# Verification Functions
# =============================================================================

#' Check the mean identity for a size-biased weight and the pair probability
#'
#' The weight of a random unit's component and the probability
#' \eqn{\rho}{rho} that two independent draws share a cluster both have
#' conditional mean \eqn{1/(1+\alpha)}{1/(1+alpha)}. Averaging over the same Gamma
#' prior preserves this equality.
#'
#' @param a Positive, finite shape of the Gamma prior on concentration.
#' @param b Positive, finite rate of the Gamma prior.
#' @param tol Absolute tolerance for the means. The default is `1e-10`.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80.
#'
#' @return One logical value. It is `TRUE` when the values returned by
#'   [mean_w1()] and [mean_rho()] differ by less than `tol`. Both use
#'   the same numerical calculation for the mean.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_w1_rho_identity(2, 1)
#' DPprior:::verify_w1_rho_identity(1.6, 1.22)
#' }
#' @keywords internal
verify_w1_rho_identity <- function(a, b, tol = 1e-10, M = .QUAD_NODES_DEFAULT) {
  assert_positive(a, "a")
  assert_positive(b, "b")

  abs(mean_w1(a, b, M) - mean_rho(a, b, M)) < tol
}


#' Check the two contributions to the prior variance of the pair probability
#'
#' Compare [var_rho()] with the sum of the mean conditional variance
#' and the variance of the conditional mean,
#' \deqn{E\{\mathrm{Var}(\rho\mid\alpha)\}+
#' \mathrm{Var}\{1/(1+\alpha)\}.}{E[Var(rho | alpha)] + Var[1/(1+alpha)].}
#'
#' @param a Positive, finite shape of the Gamma prior on concentration.
#' @param b Positive, finite rate of the Gamma prior.
#' @param tol Absolute tolerance for the difference. The default is `1e-10`.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80.
#' @param verbose If `TRUE`, print both terms, their sum, the prior
#'   variance and the result. The default is `FALSE`.
#'
#' @return One logical value. It is `TRUE` when the absolute difference
#'   is strictly less than `tol`.
#'
#' @details
#' The comparison uses [integrate_gamma()] at order `M` for the first
#' term and the mean of \eqn{1/(1+\alpha)^2}{1/(1+alpha)^2}. It subtracts the square
#' of [mean_rho()] to obtain the second term. At too low an order this
#' difference can be negative. A failed numerical comparison can reflect
#' inaccurate quadrature.
#'
#' @keywords internal
verify_rho_variance_decomposition <- function(a, b, tol = 1e-10,
                                              M = .QUAD_NODES_DEFAULT,
                                              verbose = FALSE) {
  # Total variance via var_rho()
  var_total <- var_rho(a, b, M)

  # E[Var(rho|alpha)]
  E_var_cond <- integrate_gamma(var_rho_given_alpha, a, b, M)

  # Var(E[rho|alpha]) = E[(1/(1+alpha))^2] - (E[1/(1+alpha)])^2
  E_mean_sq <- integrate_gamma(function(alpha) (1 / (1 + alpha))^2, a, b, M)
  E_mean <- mean_rho(a, b, M)
  var_mean_cond <- E_mean_sq - E_mean^2

  var_decomposed <- E_var_cond + var_mean_cond
  passed <- abs(var_total - var_decomposed) < tol

  if (verbose) {
    cat(sprintf("Variance decomposition (a=%.2f, b=%.2f):\n", a, b))
    cat(sprintf("  E[Var(rho|alpha)] = %.10f\n", E_var_cond))
    cat(sprintf("  Var(E[rho|alpha]) = %.10f\n", var_mean_cond))
    cat(sprintf("  Sum               = %.10f\n", var_decomposed))
    cat(sprintf("  Var(rho)          = %.10f\n", var_total))
    cat(sprintf("  Match: %s\n", if (passed) "PASS" else "FAIL"))
  }

  passed
}


#' Check the variance of the pair probability at fixed concentrations
#'
#' Compare [var_rho_given_alpha()] with the difference
#' \eqn{E(\rho^2\mid\alpha)-E(\rho\mid\alpha)^2}{E(rho^2 | alpha)-E(rho | alpha)^2}. The latter calculation
#' can lose precision when the two terms are close.
#'
#' @param alpha One or more finite, positive concentrations.
#' @param tol Absolute tolerance for each difference. The default is `1e-12`.
#'
#' @return A logical vector with one result per concentration. Each
#'   entry is `TRUE` if the absolute difference is less than `tol`.
#'
#' @keywords internal
verify_rho_conditional_variance <- function(alpha, tol = 1e-12) {
  E_rho <- mean_rho_given_alpha(alpha)
  E_rho_sq <- mean_rho_sq_given_alpha(alpha)
  var_direct <- var_rho_given_alpha(alpha)
  var_from_moments <- E_rho_sq - E_rho^2

  abs(var_direct - var_from_moments) < tol
}


# =============================================================================
# Comparison Functions
# =============================================================================

#' Compare the probability of sharing a cluster with a size-biased weight
#'
#' Compare the prior moments of \eqn{\rho}{rho}, the probability that two
#' independent draws share a cluster given the weights, and \eqn{w_1},
#' the weight of a random unit's component. Both calculations use
#' the same Gamma prior on the concentration.
#'
#' @param a Positive, finite shape of the Gamma prior on concentration.
#' @param b Positive, finite rate of the Gamma prior.
#' @param M Number of Gauss-Laguerre nodes, an integer from 1 to 512.
#'   The default is 80.
#'
#' @return A list with `mean_rho`, `mean_w1`, `var_rho` and `var_w1`.
#'   The entry `mean_equal` is `TRUE` if the absolute difference in
#'   means is less than `1e-10`. The entry `var_ratio` gives `var_rho`
#'   divided by `var_w1`.
#'
#' @details
#' Both conditional means equal \eqn{1/(1+\alpha)}{1/(1+alpha)}. The conditional
#' variance of the size-biased weight is
#' \eqn{\alpha/\{(1+\alpha)^2(2+\alpha)\}}{alpha / ((1+alpha)^2 * (2+alpha))}. The conditional variance
#' of \eqn{\rho}{rho} is
#' \eqn{2\alpha/\{(1+\alpha)^2(2+\alpha)(3+\alpha)\}}{2*alpha / ((1+alpha)^2 * (2+alpha) * (3+alpha))}. Their
#' ratio, taking the variance of \eqn{\rho}{rho} as the numerator, is
#' \eqn{2/(3+\alpha)}{2/(3+alpha)}. Averaging over \eqn{\alpha}{alpha} and
#' adding the same variance of the conditional mean to each gives
#' a smaller marginal variance for \eqn{\rho}{rho}.
#'
#' @examples
#' \dontrun{
#' DPprior:::compare_rho_w1(a = 2, b = 1)
#' DPprior:::compare_rho_w1(a = 1.6, b = 1.22)
#' }
#' @keywords internal
compare_rho_w1 <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  assert_positive(a, "a")
  assert_positive(b, "b")

  mean_rho_val <- mean_rho(a, b, M)
  mean_w1_val <- mean_w1(a, b, M)
  var_rho_val <- var_rho(a, b, M)
  var_w1_val <- var_w1(a, b, M)

  list(
    mean_rho = mean_rho_val,
    mean_w1 = mean_w1_val,
    mean_equal = abs(mean_rho_val - mean_w1_val) < 1e-10,
    var_rho = var_rho_val,
    var_w1 = var_w1_val,
    var_ratio = var_rho_val / var_w1_val
  )
}


# =============================================================================
# Random Generation (for Monte Carlo validation)
# =============================================================================

.RRHO_MAX_STICKS <- 10000000L
.RRHO_BATCH_SIZE <- 4096L
.RRHO_SMALLEST_POSITIVE <- .Machine$double.xmin * .Machine$double.eps

.rrho_bound_from_log <- function(log_bound) {
  if (log_bound == -Inf) return(0)
  if (log_bound < log(.RRHO_SMALLEST_POSITIVE)) {
    return(.RRHO_SMALLEST_POSITIVE)
  }
  exp(log_bound)
}

#' Simulate the prior probability of sharing a cluster
#'
#' Draw population weights under a Dirichlet process with a Gamma
#' prior on its concentration. Each draw gives an approximation to
#' \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2}, the probability that two independent draws
#' from that population belong to the same cluster.
#'
#' @param n Positive integer giving the number of simulated probabilities.
#' @param a Positive, finite shape of the Gamma prior.
#' @param b Positive, finite rate of the Gamma prior.
#' @param n_sticks Minimum number of weights per draw, an integer from
#'   10 to `max_sticks`. The default is 500.
#' @param remainder_tol Tolerance for the contribution of omitted
#'   weights, greater than zero and at most one. The default is `1e-10`.
#' @param max_sticks Maximum number of weights per draw, an integer
#'   from `n_sticks` to 10000000. The default is 100000.
#' @param strict If `TRUE` (the default), stop at the first draw that
#'   reaches `max_sticks` without meeting the tolerance. The error
#'   `dpprior_rho_truncation_error` records the draw and its bound.
#'   With `FALSE` the function retains the partial sums for inspection.
#'
#' @details
#' For each simulation, draw \eqn{\alpha}{alpha} from the Gamma prior and
#' then draw independent \eqn{V_h} from \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}.
#' Starting with \eqn{R_0=1}, set \eqn{w_h=R_{h-1}V_h}{w_h = R_(h-1) * V_h} and
#' \eqn{R_h=R_{h-1}(1-V_h)}{R_h = R_(h-1) * (1-V_h)} for \eqn{h=1,2,\ldots}{h=1,2,...}.
#'
#' After \eqn{H} weights, the omitted contribution satisfies
#' \deqn{0\leq \rho-\sum_{h=1}^H w_h^2 \leq R_H^2.}{0 <= rho - sum(h=1,...,H) w_h^2 <= R_H^2.}
#' Once `n_sticks` weights have been included, the function continues
#' until this upper bound meets the tolerance or it reaches `max_sticks`.
#' The bound applies to each partial sum. Monte Carlo error in the
#' average of the draws depends on the number of simulations.
#'
#' @return A numeric vector of `n` partial sums. Its `"rrho_diagnostics"`
#'   attribute records the method and tolerance. It gives
#'   `sticks_used`, `remainder_bounds` and
#'   `log_remainder_bounds` in draw order. A positive bound too small
#'   to represent is rounded up to the smallest positive double.
#'
#'   The status is `"converged"` when every draw meets the tolerance.
#'   Otherwise, with `strict = FALSE` the status is `"approximate"`,
#'   `verified` and `usable` are `FALSE` and `failed_indices` gives the
#'   positions of the draws that missed the tolerance, starting at one.
#'
#' @examples
#' set.seed(42)
#' rho <- rrho(1000, a = 2, b = 1)
#' info <- attr(rho, "rrho_diagnostics")
#' info[c("status", "max_remainder_bound")]
#'
#' # Compare a simulated mean and its Monte Carlo standard error with the integral.
#' c(simulated = mean(rho), mcse = sd(rho) / sqrt(length(rho)),
#'   integrated = mean_rho(a = 2, b = 1))
#'
#' @seealso [mean_rho()], [rw1()]
#' @export
rrho <- function(n, a, b, n_sticks = 500L, remainder_tol = 1e-10,
                 max_sticks = 100000L, strict = TRUE) {
  assert_positive(a, "a")
  assert_positive(b, "b")
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  n <- .dpprior_validate_count(
    n, "n", minimum = 1L,
    .subclass = "dpprior_rho_sampling_error"
  )
  n_sticks <- .dpprior_validate_count(
    n_sticks, "n_sticks", minimum = 10L, maximum = .RRHO_MAX_STICKS,
    .subclass = "dpprior_rho_sampling_error"
  )
  remainder_tol <- .dpprior_validate_scalar(
    remainder_tol, "remainder_tol", lower = 0, upper = 1,
    lower_open = TRUE,
    .subclass = "dpprior_rho_sampling_error"
  )
  max_sticks <- .dpprior_validate_count(
    max_sticks, "max_sticks", minimum = n_sticks,
    maximum = .RRHO_MAX_STICKS,
    .subclass = "dpprior_rho_sampling_error"
  )
  strict <- .dpprior_validate_control(strict, "strict", type = "logical")

  rho_samples <- numeric(n)
  sticks_used <- integer(n)
  remainder_bounds <- numeric(n)
  log_remainder_bounds <- numeric(n)
  failed <- logical(n)
  log_remainder_tol <- log(remainder_tol)
  alpha_draws <- stats::rgamma(n, shape = a, rate = b)
  if (any(!is.finite(alpha_draws)) || any(alpha_draws <= 0)) {
    stop(.dpprior_new_condition(
      "rrho generated a non-finite or non-positive alpha draw",
      classes = c(
        "dpprior_rho_rng_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      alpha = alpha_draws,
      gamma_shape = a,
      gamma_rate = b,
      code = "invalid_alpha_draw"
    ))
  }

  for (i in seq_len(n)) {
    alpha <- alpha_draws[[i]]
    log_remaining <- 0.0
    rho_value <- 0.0
    used <- 0L

    repeat {
      # The initial batch preserves the historical minimum truncation depth;
      # subsequent batches avoid allocating all max_sticks at once.
      batch_size <- min(
        if (used < n_sticks) n_sticks - used else max(32L, n_sticks),
        max_sticks - used,
        .RRHO_BATCH_SIZE
      )
      if (batch_size <= 0L) break

      v <- stats::rbeta(batch_size, shape1 = 1, shape2 = alpha)
      if (any(!is.finite(v)) || any(v < 0) || any(v > 1)) {
        stop(.dpprior_new_condition(
          sprintf("rrho generated an invalid Beta stick at draw %d", i),
          classes = c(
            "dpprior_rho_rng_error", "dpprior_numerical_error",
            "dpprior_error", "error"
          ),
          sample_index = i,
          alpha = alpha,
          sticks = v,
          code = "invalid_beta_draw"
        ))
      }

      # Work in log remainder space so high-alpha draws can require thousands
      # of sticks without accumulating a long product in an R-level loop.
      cumulative_log_remaining <- log_remaining + cumsum(log1p(-v))
      eligible <- used + seq_len(batch_size) >= n_sticks &
        2 * cumulative_log_remaining <= log_remainder_tol
      stop_index <- if (any(eligible)) which(eligible)[[1L]] else batch_size
      keep <- seq_len(stop_index)
      log_remaining_before <- c(
        log_remaining,
        cumulative_log_remaining[-batch_size]
      )[keep]
      weights <- exp(log_remaining_before) * v[keep]
      rho_value <- rho_value + sum(weights * weights)
      log_remaining <- cumulative_log_remaining[[stop_index]]
      used <- used + stop_index

      if (used >= n_sticks && 2 * log_remaining <= log_remainder_tol) break
      if (used >= max_sticks) break
    }

    rho_samples[[i]] <- rho_value
    sticks_used[[i]] <- used
    log_remainder_bounds[[i]] <- 2 * log_remaining
    remainder_bounds[[i]] <- .rrho_bound_from_log(
      log_remainder_bounds[[i]]
    )
    failed[[i]] <- log_remainder_bounds[[i]] > log_remainder_tol

    if (failed[[i]] && strict) {
      diagnostics <- list(
        schema_version = 1L,
        status = "failed",
        usable = FALSE,
        verified = FALSE,
        method = "adaptive_GEM_remainder_bound",
        sample_index = i,
        alpha = alpha,
        remainder_bound = remainder_bounds[[i]],
        log_remainder_bound = log_remainder_bounds[[i]],
        remainder_tolerance = remainder_tol,
        sticks_used = used,
        max_sticks = max_sticks
      )
      stop(.dpprior_new_condition(
        sprintf(
          paste(
            "rrho truncation failed at draw %d: remainder bound %.6g",
            "exceeds tolerance %.6g after %d sticks"
          ),
          i, remainder_bounds[[i]], remainder_tol, used
        ),
        classes = c(
          "dpprior_rho_truncation_error", "dpprior_numerical_error",
          "dpprior_error", "error"
        ),
        sample_index = i,
        alpha = alpha,
        remainder_bound = remainder_bounds[[i]],
        log_remainder_bound = log_remainder_bounds[[i]],
        tolerance = remainder_tol,
        sticks_used = used,
        max_sticks = max_sticks,
        result = diagnostics
      ))
    }
  }

  diagnostics <- list(
    schema_version = 1L,
    status = if (any(failed)) "approximate" else "converged",
    usable = !any(failed),
    verified = !any(failed),
    message = if (any(failed)) {
      sprintf(
        "%d of %d draws exceeded the deterministic remainder tolerance",
        sum(failed), n
      )
    } else {
      "Every draw met the deterministic squared-remainder tolerance"
    },
    method = "adaptive_GEM_remainder_bound",
    n = n,
    gamma_shape = a,
    gamma_rate = b,
    minimum_sticks = n_sticks,
    max_sticks = max_sticks,
    remainder_tolerance = remainder_tol,
    sticks_used = sticks_used,
    remainder_bounds = remainder_bounds,
    log_remainder_bounds = log_remainder_bounds,
    max_remainder_bound = max(remainder_bounds),
    max_log_remainder_bound = max(log_remainder_bounds),
    failed_indices = which(failed)
  )
  attr(rho_samples, "rrho_diagnostics") <- diagnostics
  rho_samples
}


# =============================================================================
# Grid Computation (for visualization)
# =============================================================================

#' Compare the probability of sharing a cluster across concentrations
#'
#' For each fixed concentration, summarize how the probability that
#' two independent draws share a cluster varies across draws of the
#' Dirichlet process weights.
#'
#' @param alpha_grid One or more finite, positive concentrations.
#'   The default gives 100 equally spaced values from 0.1 to 10.
#'
#' @return A data frame with one row per concentration in the order
#'   supplied. The column `alpha` gives the concentration. The columns
#'   `mean`, `var` and `sd` give the conditional mean, variance and
#'   standard deviation of \eqn{\rho=\sum_h w_h^2}{rho = sum over h of w_h^2}.
#'
#' @examples
#' rho_conditional_grid(c(0.5, 1, 2))
#' g <- rho_conditional_grid()
#' plot(g$alpha, g$mean, type = "l", xlab = expression(alpha),
#'      ylab = "Probability that two units share a cluster")
#'
#' @seealso [mean_rho_given_alpha()], [var_rho_given_alpha()]
#' @export
rho_conditional_grid <- function(alpha_grid = seq(0.1, 10, length.out = 100)) {
  assert_positive(alpha_grid, "alpha_grid")

  data.frame(
    alpha = alpha_grid,
    mean = mean_rho_given_alpha(alpha_grid),
    var = var_rho_given_alpha(alpha_grid),
    sd = sqrt(var_rho_given_alpha(alpha_grid))
  )
}
