# =============================================================================
# Module 05: Marginal Moments of K_J under alpha ~ Gamma(a, b)
# =============================================================================
#
# This module provides computation of marginal moments E[K_J] and Var(K_J)
# when the concentration parameter alpha has a Gamma(a, b) prior distribution.
#
# Theory Background (Lee, 2026, Section 3.2):
# ------------------------------------
# Using the Law of Total Expectation and Variance:
#
#   M_1(a,b) = E[K_J | a,b] = E_{alpha ~ Gamma(a,b)}[mu_J(alpha)]
#
#   V(a,b) = Var(K_J | a,b) = E[v_J(alpha)] + Var(mu_J(alpha))
#                           = E[v_J(alpha)] + E[mu_J(alpha)^2] - M_1^2
#
# where:
#   mu_J(alpha) = E[K_J | alpha] = alpha * (psi(alpha+J) - psi(alpha))
#   v_J(alpha)  = Var(K_J | alpha) = mu_J(alpha) - alpha^2 * (psi1(alpha) - psi1(alpha+J))
#
# The expectations are computed via Gauss-Laguerre quadrature (Module 02).
#
# Key Properties:
# ---------------
# 1. Within-alpha and between-alpha variance components are non-negative
# 2. Mean bounds: 1 <= E[K_J] <= J
# 3. Total variance: Var(K_J) = E[Var(K_J | alpha)] +
#    Var(E[K_J | alpha])
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Reference: Lee (2026), Sections 2--3 and Section 3.2
# Dependencies: Module 02 (quadrature), Module 03 (conditional moments)
# =============================================================================


# =============================================================================
# Core Exported Functions
# =============================================================================

# Validate fixed-order and optional higher-order verification controls shared by
# the marginal moment and PMF modules. A missing M_verify is permitted only in
# non-strict mode and is recorded as an unverified approximation by callers.
.marginal_verification_controls <- function(
    M, M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  M <- .dpprior_validate_count(
    M, "M", minimum = 1L, maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_control_error"
  )
  abs_tol <- .dpprior_validate_scalar(
    abs_tol, "abs_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  rel_tol <- .dpprior_validate_scalar(
    rel_tol, "rel_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  strict <- .dpprior_validate_control(strict, "strict", type = "logical")
  orders <- .dp_verify_orders(M, M_verify)
  M_verification_required <- orders$required
  verification_available <- orders$available

  if (!verification_available && (!is.null(M_verify) || strict)) {
    .dpprior_abort_invalid(
      sprintf(
        paste(
          "marginal verification is unavailable for M=%d:",
          "required M_verify=%d exceeds the supported ceiling (%d)"
        ),
        M, M_verification_required, .QUADRATURE_MAX_NODES
      ),
      c(
        "dpprior_marginal_verification_error",
        "dpprior_marginal_convergence_error",
        "dpprior_bounds_error"
      ),
      "M_verify", M_verification_required,
      sprintf("required order <= %d", .QUADRATURE_MAX_NODES),
      "verification_unavailable"
    )
  }

  if (verification_available && !is.null(M_verify)) {
    M_verify <- .dpprior_validate_count(
      M_verify, "M_verify", minimum = 1L,
      maximum = .QUADRATURE_MAX_NODES,
      .subclass = "dpprior_marginal_verification_error"
    )
    if (M_verify < M_verification_required) {
      .dpprior_abort_invalid(
        sprintf(
          "M_verify must be at least %d for selected order M=%d",
          M_verification_required, M
        ),
        c("dpprior_marginal_verification_error", "dpprior_bounds_error"),
        "M_verify", M_verify,
        sprintf(
          "integer in [%d, %d]",
          M_verification_required, .QUADRATURE_MAX_NODES
        ),
        "insufficient_verification_order"
      )
    }
  } else if (verification_available && strict) {
    .dpprior_abort_invalid(
      "strict marginal computation requires an explicit M_verify",
      "dpprior_marginal_convergence_error", "M_verify", NULL,
      sprintf(
        "integer in [%d, %d]",
        M_verification_required, .QUADRATURE_MAX_NODES
      ),
      "verification_required"
    )
  }

  list(
    M = M,
    M_verify = M_verify,
    abs_tol = abs_tol,
    rel_tol = rel_tol,
    strict = strict,
    M_verification_required = M_verification_required,
    verification_available = verification_available
  )
}


.marginal_moments_fixed <- function(J, a, b, M) {
  quad <- build_gamma_quadrature(a, b, M)
  # Return exactly the audited decomposition. Center on K-1 or J-K
  # before summing, so rounding the displayed mean cannot create variance.
  audit <- .dp_gl_check(J, a, b, M, quad)
  mean_K <- audit$value[["mean"]]
  var_K <- audit$value[["variance"]]
  within_alpha <- audit$within_alpha
  between_alpha <- audit$between_alpha

  support_tolerance <- 64 * .Machine$double.eps * max(1, J)
  if (!is.finite(mean_K) || mean_K < 1 - support_tolerance ||
      mean_K > J + support_tolerance ||
      !is.finite(within_alpha) || within_alpha < 0 ||
      !is.finite(between_alpha) || between_alpha < 0 ||
      !is.finite(var_K) || var_K < 0) {
    .dpprior_abort_invalid(
      paste(
        "marginal moment quadrature violated finite support or",
        "non-negative variance-decomposition requirements"
      ),
      c("dpprior_marginal_moment_error", "dpprior_numerical_error"),
      "moments",
      c(
        mean = mean_K, var = var_K,
        within_alpha = within_alpha, between_alpha = between_alpha
      ),
      sprintf(
        "finite mean in [1,%d] and non-negative finite variance components",
        J
      ),
      "numerical_contract"
    )
  }

  list(
    mean = as.numeric(mean_K),
    var = as.numeric(var_K),
    within_alpha = as.numeric(within_alpha),
    between_alpha = as.numeric(between_alpha),
    audit = audit,
    node_rule = .quadrature_metadata(quad)
  )
}

#' Mean and variance of the cluster count under a Gamma prior
#'
#' Average over the concentration parameter to find the prior mean and
#' variance of \eqn{K_J}, the number of clusters occupied by `J` units.
#' The calculation uses the finite-sample distribution. The integration
#' is numerical.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter \eqn{\alpha}{alpha}.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512. Omit it for a single, unchecked calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for numerical comparisons.
#' @param strict If `TRUE`, require `M_verify` and stop if verification fails.
#'
#' @details
#' Write \eqn{\mu_J(\alpha)}{mu_J(alpha)} and \eqn{v_J(\alpha)}{v_J(alpha)} for the mean and
#' variance at a fixed concentration, as in [moments_K_given_alpha()].
#' The mean under the prior is \eqn{E[\mu_J(\alpha)]}{E[mu_J(alpha)]}, which lies between
#' 1 and `J`. The variance has two parts,
#' \deqn{\mathrm{Var}(K_J) = E[v_J(\alpha)] +
#'        \mathrm{Var}[\mu_J(\alpha)].}{Var(K_J) = E[v_J(alpha)] + Var[mu_J(alpha)].}
#' The second term measures how much the conditional mean varies across
#' values of \eqn{\alpha}{alpha}. Adding it can bring the variance above the
#' mean. In the example both priors give \eqn{E[\alpha]=2}{E[alpha]=2}, but only the
#' more dispersed prior gives a count variance above the count mean.
#'
#' With `M_verify` the function compares two Gauss-Laguerre rules and
#' checks both against integration over log concentration. Agreement
#' between the two orders alone can miss an error common to both.
#' If necessary, the calculation can use a separate integral checked
#' by a second integration method. For `M > 256` no second order is
#' available. In that case leave `M_verify` unset and `strict = FALSE`.
#'
#' @return A list with `mean`, `var`, `sd` and `cv` (standard deviation
#'   divided by the mean). In `decomposition`, `within_alpha` and
#'   `between_alpha` give the two terms in the variance.
#'   The `status` is `"converged"` after successful verification and
#'   `"approximate"` otherwise. See `quadrature` for the integration
#'   method, node counts, discrepancies, tolerances and checks.
#'
#' @examples
#' wide <- exact_K_moments(50, 1.5, 0.75, M_verify = 160, strict = TRUE)
#' narrow <- exact_K_moments(50, 20, 10, M_verify = 160, strict = TRUE)
#' c(wide = wide$var / wide$mean, narrow = narrow$var / narrow$mean)
#' wide$decomposition
#' sum(unlist(wide$decomposition)) - wide$var
#'
#' @seealso [K_moments()], [pmf_K_marginal()], [mean_K_given_alpha()],
#'   [var_K_given_alpha()]. For the conditional count distribution,
#'   see Antoniak (1974, p. 1161).
#'
#' @references
#' Antoniak, C. E. (1974). Mixtures of Dirichlet processes with applications
#' to Bayesian nonparametric problems. \emph{The Annals of Statistics},
#' 2(6), 1152--1174. \doi{10.1214/aos/1176342871}
#'
#' @concept marginal_K
#' @family marginal count functions
#' @export
exact_K_moments <- function(
    J, a, b, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  # Input validation
  assert_valid_J(J)
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  controls <- .marginal_verification_controls(
    M, M_verify, abs_tol, rel_tol, strict
  )

  orders <- .dp_verify_orders(controls$M, controls$M_verify)
  requested <- orders$requested
  fixed <- function(n) {
    tryCatch(.marginal_moments_fixed(J, a, b, n),
             dpprior_numerical_domain_error = function(e) {
               if (!requested) stop(e)
               list(mean = NA_real_, var = NA_real_, node_rule = NULL,
                    audit = list(ok = FALSE, reason = conditionMessage(e)))
             })
  }
  selected <- fixed(orders$selected)
  verification <- if (requested) fixed(orders$used) else NULL
  orders$attempted <- orders$used
  if (requested && is.null(verification$node_rule)) {
    orders$used <- NA_integer_
    orders$reason <- "quadrature_unavailable"
  }
  verification_passed <- NA
  reason <- if (isTRUE(selected$audit$ok)) orders$reason else selected$audit$reason
  engine <- "gauss-laguerre"
  mean_difference <- variance_difference <- NA_real_
  mean_tolerance <- variance_tolerance <- NA_real_
  audit <- list(selected = selected$audit, verification = verification$audit)
  if (requested) {
    mean_difference <- abs(selected$mean - verification$mean)
    variance_difference <- abs(selected$var - verification$var)
    mean_tolerance <- controls$abs_tol + controls$rel_tol *
      max(abs(selected$mean), abs(verification$mean))
    variance_tolerance <- controls$abs_tol + controls$rel_tol *
      max(abs(selected$var), abs(verification$var))
    reason <- if (!isTRUE(selected$audit$ok)) {
      selected$audit$reason
    } else if (!isTRUE(verification$audit$ok)) {
      verification$audit$reason
    } else if (!isTRUE(mean_difference <= mean_tolerance &&
                        variance_difference <= variance_tolerance)) {
      "higher_order_disagreement"
    } else "higher_order_agreement"
    # Both orders can miss the same part of the prior. In particular, even
    # their agreement *and* the analytic bounds do not certify a variance.
    check <- .dp_integrate_gamma(J, a, b)
    if (!.dp_count_reference_ok(check, "legendre", J, a, b)) {
      check <- list(ok = FALSE, reason = if (is.list(check) &&
        identical(check[["ok"]], FALSE) && is.character(check[["reason"]]))
          check[["reason"]] else "invalid_integration_evidence")
    }
    audit$independent <- check
    compare <- function(x, audit, ref, extra = 0, extra_log = 0) {
      isTRUE(ref$ok) &&
        .dp_component_agreement(audit, ref, controls$abs_tol, controls$rel_tol) &&
        .dp_first_log_close(audit$log_p1, ref$log_p1) &&
        .dp_log_agree(audit$log_p1, ref$log_p1, ref$log_p1_error + extra_log,
                      controls$abs_tol, controls$rel_tol) &&
        .dp_small_variance_ok(x[[2L]], ref$value[[2L]]) &&
        .dp_verify_numeric(x, ref$value, ref$error + extra,
                                           controls$abs_tol, controls$rel_tol) &&
        abs(x[[3L]] - ref$value[[3L]]) + ref$error[[3L]] + rep_len(extra, 3L)[3L] <= 1e-8
    }
    values <- function(x) c(mean = x$mean, variance = x$var, P1 = x$audit$value[["P1"]])
    if (reason == "higher_order_agreement" &&
        (!compare(values(selected), selected$audit, check) ||
         !compare(values(verification), verification$audit, check))) {
      reason <- "independent_moment_disagreement"
    }
    audit$original_reason <- reason
    verification_passed <- reason == "higher_order_agreement"
    if (!verification_passed && isTRUE(check$ok)) {
      second <- .dp_integrate_gamma(J, a, b, engine = "chebyshev")
      audit$alternative_verifier <- second
      if (.dp_count_reference_ok(second, "chebyshev", J, a, b) &&
          compare(check$value, check, second, check$error, check$log_p1_error)) {
        engine <- "log-gamma-legendre"
        selected$mean <- check$value[["mean"]]
        selected$var <- check$value[["variance"]]
        selected$within_alpha <- check$within_alpha
        selected$between_alpha <- check$between_alpha
        verification_passed <- TRUE
        reason <- "alternative_independently_verified"
      }
    }
    if (!verification_passed && !is.finite(selected$mean)) {
      .dpprior_abort_invalid("No finite quadrature estimate is available.",
                             "dpprior_marginal_convergence_error", "a,b", audit,
                             "resolved numerical integration", reason)
    }
  }
  status <- if (isTRUE(verification_passed)) "converged" else "approximate"
  if (controls$strict && !isTRUE(verification_passed)) {
    .dpprior_abort_invalid(
      sprintf("Marginal moments failed verification (%s).", reason),
      "dpprior_marginal_convergence_error", "M_verify", audit,
      "verified finite moments within the requested tolerances", reason
    )
  }
  if (!isTRUE(verification_passed) && (!isTRUE(selected$audit$ok) || requested)) {
    .dpprior_warn(sprintf("Unverified marginal moments (%s).", reason),
                  "dpprior_marginal_warning", "M", controls$M, "verified moments", reason)
  }

  audit$reported <- if (engine == "log-gamma-legendre") audit$independent else audit$selected
  sd_K <- sqrt(selected$var)
  cv_K <- sd_K / selected$mean

  list(
    mean = selected$mean,
    var = selected$var,
    sd = sd_K,
    cv = cv_K,
    status = status,
    decomposition = list(
      within_alpha = selected$within_alpha,
      between_alpha = selected$between_alpha
    ),
    quadrature = list(
      schema_version = 2L,
      engine = engine,
      orders = orders,
      audit = audit,
      M_selected = controls$M,
      M_verification = orders$used,
      M_verification_required = controls$M_verification_required,
      verification_available = controls$verification_available,
      status = status,
      reason = reason,
      verification_performed = !is.null(controls$M_verify),
      verification_passed = verification_passed,
      absolute_tolerance = controls$abs_tol,
      relative_tolerance = controls$rel_tol,
      mean_difference = mean_difference,
      variance_difference = variance_difference,
      mean_tolerance = mean_tolerance,
      variance_tolerance = variance_tolerance,
      selected = selected$node_rule,
      verification = if (is.null(verification)) NULL else verification$node_rule
    )
  )
}


#' Return the prior mean and variance of the cluster count as a vector
#'
#' Use the two moments in a calculation. For a list with the variance
#' decomposition and numerical checks, see [exact_K_moments()].
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter \eqn{\alpha}{alpha}.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512. Omit it for a single, unchecked calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for numerical comparisons.
#' @param strict If `TRUE`, require `M_verify` and stop if verification fails.
#'
#' @return A numeric vector with elements `mean` and `var`. Its
#'   `"marginal_metadata"` attribute gives `status`, `decomposition`
#'   and `quadrature`. The status is `"approximate"` when `M_verify`
#'   is omitted.
#'
#' @examples
#' m <- K_moments(50, 2, 1, M_verify = 160, strict = TRUE)
#' attr(m, "marginal_metadata")$status
#' m[["var"]] / m[["mean"]]
#'
#' @concept marginal_K
#' @family marginal count functions
#' @export
K_moments <- function(
    J, a, b, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  result <- exact_K_moments(
    J, a, b, M, M_verify, abs_tol, rel_tol, strict
  )
  moments <- c(mean = result$mean, var = result$var)
  attr(moments, "marginal_metadata") <- list(
    schema_version = 1L,
    status = result$status,
    decomposition = result$decomposition,
    quadrature = result$quadrature
  )
  moments
}


# =============================================================================
# Diagnostic Functions
# =============================================================================

#' Variance-to-mean ratio of the marginal cluster count
#'
#' Compare the variance with the mean of the number of occupied clusters.
#' The ratio for a Poisson variable is one. Mixing over concentration
#' can give a ratio above or below one. A ratio near one alone says
#' little about the accuracy of a Poisson approximation.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param M Number of quadrature nodes, by default 80.
#'
#' @return The variance divided by the mean from a single call to
#'   [exact_K_moments()] at order `M`.
#'
#' @examples
#' \dontrun{
#' # Both priors have mean concentration 2.
#' DPprior:::variance_inflation_ratio(50, 1.5, 0.75)
#' DPprior:::variance_inflation_ratio(50, 20, 10)
#' }
#' @keywords internal
variance_inflation_ratio <- function(J, a, b, M = .QUAD_NODES_DEFAULT) {
  result <- exact_K_moments(J, a, b, M)
  if (result$mean > 0) {
    return(result$var / result$mean)
  } else {
    return(Inf)
  }
}


#' Compare count moments with the shifted negative binomial approximation
#'
#' At the given shape and rate, compare the A1 approximation with
#' numerical integration of the finite-sample moments.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param M Number of quadrature nodes, by default 80.
#'
#' @details
#' A1 approximates the count beyond the first by a Poisson variable
#' with conditional mean \eqn{\alpha\log J}{alpha * log J}. Mixing over concentration
#' gives a negative binomial variable with mean \eqn{m=(a/b)\log J}{m = (a/b) * log J}.
#' The approximating count therefore has mean \eqn{1+m} and variance
#' \eqn{m(1+m/a)}. See Lee (in press, online supplement B) as cited
#' in [DPprior_a1()].
#'
#' @return A list with `mean` and `var` in each of four entries.
#'   `exact` uses a single order of quadrature and `negbin` gives the
#'   approximation. Despite its name, `abs_error` is the signed
#'   difference, approximation minus numerical result. `rel_error`
#'   divides by the numerical result and uses `Inf` for zero variance.
#'   See [a1_moment_error()] for absolute errors and percentages.
#'
#' @examples
#' \dontrun{
#' # In this example relative errors fall even as the differences grow.
#' DPprior:::compare_to_negbin(50, 1.5, 0.5)
#' DPprior:::compare_to_negbin(300, 1.5, 0.5)
#' # Here the approximation falls below both integrated moments.
#' DPprior:::compare_to_negbin(50, 1.5, 15)$abs_error
#' }
#' @keywords internal
compare_to_negbin <- function(J, a, b, M = .QUAD_NODES_DEFAULT) {
  # Exact moments via quadrature
  exact <- exact_K_moments(J, a, b, M)

  # NegBin approximation (A1)
  c_J <- log(J)
  m <- (a / b) * c_J  # Mean of shifted distribution

  negbin_mean <- 1 + m
  negbin_var <- m * (1 + m / a)

  # Errors
  abs_error_mean <- negbin_mean - exact$mean
  abs_error_var <- negbin_var - exact$var

  rel_error_mean <- abs_error_mean / exact$mean
  rel_error_var <- if (exact$var > 0) abs_error_var / exact$var else Inf

  list(
    exact = list(mean = exact$mean, var = exact$var),
    negbin = list(mean = negbin_mean, var = negbin_var),
    abs_error = list(mean = abs_error_mean, var = abs_error_var),
    rel_error = list(mean = rel_error_mean, var = rel_error_var)
  )
}


# =============================================================================
# Advanced Functions for Jacobian/Newton Support
# =============================================================================

#' Label the derivatives of the marginal mean and variance
#'
#' Return the marginal count moments and their derivatives with the
#' row and column names used in earlier calculations.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param M Number of quadrature nodes for the moments, an integer
#'   from 10 to 512. The default is 80. The derivative calculation
#'   starts with at least 80 nodes. Above `M = 256` the required
#'   higher order exceeds 512. Both the moments and the derivatives
#'   then remain unverified.
#'
#' @details
#' For the mean \eqn{M_1} and variance \eqn{V}, the derivative matrix
#' on the original parameter scale is
#' \deqn{D = \left(\begin{array}{cc}
#'   \partial M_1 / \partial a & \partial M_1 / \partial b \\
#'   \partial V / \partial a & \partial V / \partial b
#' \end{array}\right).}{D = [[dM_1/da, dM_1/db], [dV/da, dV/db]].}
#' For an integrand independent of the parameter \eqn{\theta}{theta}, when
#' differentiation under the integral is valid,
#' \deqn{\partial_\theta E[f(\alpha)] = E[f(\alpha)s_\theta(\alpha)].}{d E[f(alpha)]/d theta = E[f(alpha) * s_theta(alpha)].}
#' The Gamma scores are \eqn{s_a(\alpha)=\log b-\psi(a)+\log\alpha}{s_a(alpha) = log b - psi(a) + log(alpha)}
#' and \eqn{s_b(\alpha)=a/b-\alpha}{s_b(alpha)=a/b-alpha}. For the variance, the derivative
#' must also account for the change in the mean.
#'
#' @return A list containing `mean`, `var`, `jacobian`,
#'   `derivative_diagnostics` and `conditioning`. The matrix has rows
#'   `mean` and `var` and columns `a` and `b`.
#'
#'   Check `derivative_diagnostics$status` before using the matrix.
#'   With `"approximate"`, inspect `derivative_diagnostics$reason`.
#'   The conditioning checks cover both the original and log scales.
#'   When `conditioning$verified` is `FALSE`, `conditioning$status`
#'   is normally `"unverified"`. For one or two units it can remain
#'   `"singular"` because the design itself limits the rank to zero
#'   or one, respectively.
#'
#' @seealso [moments_with_jacobian()] describes the numerical checks.
#'
#' @examples
#' \dontrun{
#' result <- DPprior:::marginal_moments_with_jacobian(50, 2, 1)
#' result$jacobian
#' }
#' @keywords internal
marginal_moments_with_jacobian <- function(J, a, b, M = .QUAD_NODES_DEFAULT) {
  result <- moments_with_jacobian(J, a, b, M)
  dimnames(result$jacobian) <- list(c("mean", "var"), c("a", "b"))
  result
}


# =============================================================================
# Verification Functions
# =============================================================================

#' Check the range and decomposition of the count moments
#'
#' At a single order of 100 nodes, check the mean against the count
#' range, the variance and its components for nonnegativity, and the
#' coefficient of variation for a finite, nonnegative value. The
#' variance components must sum to the variance within `1e-10`.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param verbose If `TRUE`, print the calculations.
#'
#' @return Invisibly, `TRUE` if all four checks pass and `FALSE` otherwise.
#'   These checks do not compare quadrature orders.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_marginal_moments(50, 2, 1)
#' }
#' @keywords internal
verify_marginal_moments <- function(J, a, b, verbose = TRUE) {
  all_pass <- TRUE

  # Get marginal moments
  result <- exact_K_moments(J, a, b, M = 100)

  if (isTRUE(verbose)) {
    cat(sprintf("Marginal Moments Verification (J=%d, a=%.2f, b=%.2f):\n",
                J, a, b))
    cat(sprintf("  E[K_J] = %.6f\n", result$mean))
    cat(sprintf("  Var(K_J) = %.6f\n", result$var))
    cat(sprintf("  SD(K_J) = %.6f\n", result$sd))
    cat(sprintf("  CV(K_J) = %.6f\n\n", result$cv))
  }

  # Test 1: Mean bounds (1 <= E[K] <= J)
  test1 <- (result$mean >= 1 - 1e-10) && (result$mean <= J + 1e-10)
  if (isTRUE(verbose)) {
    cat(sprintf("  Test 1 (Mean bounds): E[K] in [1, %d]? %s\n",
                J, if (test1) "PASS" else "FAIL"))
  }
  all_pass <- all_pass && test1

  # Test 2: Variance non-negative
  test2 <- result$var >= 0
  if (isTRUE(verbose)) {
    cat(sprintf("  Test 2 (Var non-negative): Var(K) >= 0? %s\n",
                if (test2) "PASS" else "FAIL"))
  }
  all_pass <- all_pass && test2

  # Test 3: law-of-total-variance decomposition
  within <- result$decomposition$within_alpha
  between <- result$decomposition$between_alpha
  decomposition_error <- abs(result$var - within - between)
  test3 <- within >= 0 && between >= 0 && decomposition_error <= 1e-10
  if (isTRUE(verbose)) {
    cat(sprintf(
      paste0(
        "  Test 3 (Total variance): within=%.4f + between=%.4f, ",
        "error=%.2e? %s\n"
      ),
      within, between, decomposition_error, if (test3) "PASS" else "FAIL"
    ))
  }
  all_pass <- all_pass && test3

  # Test 4: CV is finite and non-negative (zero at J=1)
  test4 <- is.finite(result$cv) && result$cv >= 0
  if (isTRUE(verbose)) {
    cat(sprintf("  Test 4 (CV valid): finite CV >= 0? %s\n",
                if (test4) "PASS" else "FAIL"))
  }
  all_pass <- all_pass && test4

  if (isTRUE(verbose)) {
    cat(sprintf("\n  Overall: %s\n", if (all_pass) "PASS" else "FAIL"))
  }

  invisible(all_pass)
}


#' Compare successive quadrature orders for the count moments
#'
#' Compare each calculation with the one immediately preceding it.
#' The discrepancies need not decrease as the order increases. Two
#' orders can also agree while both miss part of the integral.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param M_values Orders to try, in the order given.
#' @param verbose If `TRUE`, print the calculations.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances.
#'
#' @return Invisibly, a data frame of moments, absolute changes and
#'   tolerances. Each tolerance is `abs_tol` plus `rel_tol` times the
#'   larger absolute value being compared. `within_budget` is true
#'   if both moments agree and `NA` for the first row.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_quadrature_convergence(50, 1.5, 0.5)
#' }
#' @keywords internal
verify_quadrature_convergence <- function(J, a, b,
                                          M_values = c(20, 40, 60, 80, 100, 120),
                                          verbose = TRUE,
                                          abs_tol = 1e-10,
                                          rel_tol = 1e-8) {
  abs_tol <- .dpprior_validate_scalar(
    abs_tol, "abs_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  rel_tol <- .dpprior_validate_scalar(
    rel_tol, "rel_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  results <- data.frame(
    M = integer(0),
    mean = numeric(0),
    var = numeric(0),
    mean_change = numeric(0),
    var_change = numeric(0),
    mean_tolerance = numeric(0),
    var_tolerance = numeric(0),
    within_budget = logical(0)
  )

  prev_mean <- NA
  prev_var <- NA

  for (M in M_values) {
    moments <- exact_K_moments(J, a, b, M)

    mean_change <- if (is.na(prev_mean)) NA else abs(moments$mean - prev_mean)
    var_change <- if (is.na(prev_var)) NA else abs(moments$var - prev_var)
    mean_tolerance <- if (is.na(prev_mean)) {
      NA_real_
    } else {
      abs_tol + rel_tol * max(abs(moments$mean), abs(prev_mean))
    }
    var_tolerance <- if (is.na(prev_var)) {
      NA_real_
    } else {
      abs_tol + rel_tol * max(abs(moments$var), abs(prev_var))
    }
    within_budget <- if (is.na(mean_change)) {
      NA
    } else {
      mean_change <= mean_tolerance && var_change <= var_tolerance
    }

    results <- rbind(results, data.frame(
      M = M,
      mean = moments$mean,
      var = moments$var,
      mean_change = mean_change,
      var_change = var_change,
      mean_tolerance = mean_tolerance,
      var_tolerance = var_tolerance,
      within_budget = within_budget
    ))

    prev_mean <- moments$mean
    prev_var <- moments$var
  }

  if (isTRUE(verbose)) {
    cat(sprintf("Quadrature Order Discrepancies (J=%d, a=%.2f, b=%.2f):\n",
                J, a, b))
    print(results, row.names = FALSE)
  }

  invisible(results)
}


#' Run five checks of the marginal count moments
#'
#' Apply `verify_marginal_moments()` to five choices of sample size,
#' Gamma shape and rate.
#'
#' @param verbose If `TRUE`, print the calculations. The output also compares A1
#'   with the integrated moments and shows successive quadrature orders.
#'
#' @return Invisibly, `TRUE` if the five cases pass and `FALSE` otherwise.
#'   The additional printed comparisons do not affect the return value.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_moments_marginal_all()
#' }
#' @keywords internal
verify_moments_marginal_all <- function(verbose = TRUE) {
  if (isTRUE(verbose)) {
    cat("=" , rep("=", 69), "\n", sep = "")
    cat("Module 05: Marginal Moments - Full Verification Suite\n")
    cat("=" , rep("=", 69), "\n\n", sep = "")
  }

  all_pass <- TRUE

  # Test cases
  test_cases <- list(
    list(J = 50, a = 1.5, b = 0.5),
    list(J = 50, a = 2.0, b = 1.0),
    list(J = 100, a = 2.0, b = 1.0),
    list(J = 10, a = 0.5, b = 0.5),
    list(J = 10, a = 5.0, b = 2.0)
  )

  for (tc in test_cases) {
    result <- verify_marginal_moments(tc$J, tc$a, tc$b, verbose = verbose)
    all_pass <- all_pass && result
    if (isTRUE(verbose)) cat("\n")
  }

  # NegBin comparison
  if (isTRUE(verbose)) {
    cat("-", rep("-", 69), "\n", sep = "")
    cat("NegBin Approximation Error Analysis:\n")
    cat("-", rep("-", 69), "\n", sep = "")

    for (J in c(50, 100, 300)) {
      comp <- compare_to_negbin(J, 1.5, 0.5)
      cat(sprintf("  J=%3d: E[K] exact=%.2f, NegBin=%.2f, rel_err=%.1f%%\n",
                  J, comp$exact$mean, comp$negbin$mean,
                  comp$rel_error$mean * 100))
    }
    cat("\n")
  }

  # Convergence test
  if (isTRUE(verbose)) {
    cat("-", rep("-", 69), "\n", sep = "")
    cat("Quadrature Convergence Test:\n")
    cat("-", rep("-", 69), "\n", sep = "")
    verify_quadrature_convergence(50, 1.5, 0.5, verbose = TRUE)
    cat("\n")
  }

  if (isTRUE(verbose)) {
    cat("=" , rep("=", 69), "\n", sep = "")
    cat(sprintf("Overall Result: %s\n", if (all_pass) "ALL TESTS PASSED" else "SOME TESTS FAILED"))
    cat("=" , rep("=", 69), "\n", sep = "")
  }

  invisible(all_pass)
}
