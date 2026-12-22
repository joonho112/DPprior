# =============================================================================
# Module 07: Score-Based Jacobian for Newton Solver
# =============================================================================
#
# This module provides functions for computing the Jacobian matrix of the
# marginal moment map F(a,b) = (M_1(a,b), V(a,b)) using score function
# identities, enabling Newton updates for moment matching.
#
# Numerical safeguards include stable finite-sum conditional moments, an exact
# zero-limit score control variate, explicit order-refinement provenance, and
# scale-aware conditioning diagnostics.
#
# Theory Reference: Lee (2026), Section 3.2
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# =============================================================================

# =============================================================================
# Constants for Numerical Stability
# =============================================================================

# .ALPHA_SMALL is now defined in R/00_constants.R (loaded first alphabetically)

#' Starting order for the score and Jacobian checks
#'
#' @description
#' The score check uses 200 nodes by default. [verify_jacobian()]
#' starts at 200 and compares derivatives at 400 nodes when using
#' its defaults. The logarithm in the shape score can slow convergence.
#'
#' @keywords internal
.QUAD_NODES_VERIFICATION <- 200L

# The shape-score integrand contains log(alpha).  A zero-limit control variate
# removes the spurious constant-times-score term, and a distinct higher order
# is used to quantify the remaining quadrature error.  These tolerances govern
# the refinement diagnostic and match the independent release certificate.
# Using the same mixed budget prevents an order-refinement result from being
# labelled converged under a looser rule than the release oracle.
.JACOBIAN_SCORE_MIN_NODES <- 80L
.JACOBIAN_DERIV_ABS_TOL <- 5e-5
.JACOBIAN_DERIV_REL_TOL <- 2e-3
# The fixed-mean derivative is a difference of two products. Limit its
# relative error separately, without an absolute floor that masks cancellation.
.JACOBIAN_PROFILE_REL_TOL <- 0.10
.JACOBIAN_RCOND_SINGULAR <- 1e-12
.JACOBIAN_RCOND_ILL <- sqrt(.Machine$double.eps)


# =============================================================================
# Score Functions for Gamma(a, b)
# =============================================================================

#' Differentiate the Gamma log density with respect to shape
#'
#' Evaluate the derivative at each value of the concentration parameter
#' `alpha`, holding the rate `b` fixed.
#'
#' @param alpha One or more positive, finite values of the concentration
#'   parameter.
#' @param a,b Positive, finite Gamma shape and rate, respectively.
#'
#' @details
#' For the Gamma density
#' \deqn{g_{a,b}(\alpha) =
#'   \frac{b^a}{\Gamma(a)}\alpha^{a-1}e^{-b\alpha},}{g_(a,b)(alpha) = b^a/Gamma(a) * alpha^(a-1) * exp(-b*alpha),}
#' the shape score is
#' \deqn{s_a(\alpha) = \frac{\partial}{\partial a}\log g_{a,b}(\alpha)
#'   = \log b - \psi(a) + \log\alpha,}{s_a(alpha) = d log g_(a,b)(alpha)/da = log b - psi(a) + log(alpha),}
#' where \eqn{\psi}{psi} is the digamma function. Multiply the score by
#' `a` for the derivative with respect to `log(a)`.
#'
#' The score has expectation zero under this Gamma distribution. Direct
#' quadrature of the score can converge slowly because of the logarithm
#' near zero, especially for small `a`. [moments_with_jacobian()] centers
#' the conditional moments at their limits as `alpha` approaches zero
#' and checks the derivatives at a higher order when possible.
#'
#' @return A numeric vector of the same length as `alpha`. A nonfinite
#'   score raises an error.
#'
#' @examples
#' alpha <- c(0.5, 1, 2, 5)
#' score_a(alpha, a = 2, b = 1)
#' h <- 1e-5
#' log_density <- function(a) dgamma(alpha, shape = a, rate = 1, log = TRUE)
#' (log_density(2 + h) - log_density(2 - h)) / (2 * h)
#'
#' @seealso [score_b()] for the rate derivative.
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @export
score_a <- function(alpha, a, b) {
  assert_positive(alpha, "alpha")
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )

  score <- suppressWarnings(log(b) - digamma(a) + log(alpha))
  if (any(!is.finite(score))) {
    .dpprior_abort_invalid(
      "shape score is non-finite for the supplied parameters",
      c("dpprior_score_error", "dpprior_numerical_error"),
      "score_a", score, "finite score values", "nonfinite_score"
    )
  }
  score
}


#' Differentiate the Gamma log density with respect to rate
#'
#' Evaluate the derivative at each value of the concentration parameter
#' `alpha`, holding the shape `a` fixed. The rate `b` is the reciprocal
#' of the Gamma scale.
#'
#' @param alpha One or more positive, finite values of the concentration
#'   parameter.
#' @param a,b Positive, finite Gamma shape and rate, respectively.
#'
#' @details
#' For a Gamma density \eqn{g_{a,b}}{g_(a,b)}, the rate score is
#' \deqn{s_b(\alpha) = \frac{\partial}{\partial b}\log g_{a,b}(\alpha)
#'   = \frac{a}{b} - \alpha.}{s_b(alpha) = d log g_(a,b)(alpha)/db = a/b - alpha.}
#' Multiply the score by `b` for the derivative with respect to `log(b)`.
#'
#' The score has expectation zero because the Gamma mean is \eqn{a/b}.
#' The score is linear in \eqn{\alpha}{alpha}. A one-node Gamma quadrature
#' rule therefore gives zero up to rounding.
#'
#' @return A numeric vector of the same length as `alpha`. A nonfinite
#'   score raises an error.
#'
#' @examples
#' alpha <- c(0.5, 1, 2, 5)
#' score_b(alpha, a = 2, b = 1)
#' integrate_gamma(function(x) score_b(x, 2, 1), a = 2, b = 1, M = 1)
#'
#' @seealso [score_a()] for the shape derivative, [moments_with_jacobian()].
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @export
score_b <- function(alpha, a, b) {
  assert_positive(alpha, "alpha")
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )

  score <- a / b - alpha
  if (any(!is.finite(score))) {
    .dpprior_abort_invalid(
      "rate score is non-finite for the supplied parameters",
      c("dpprior_score_error", "dpprior_numerical_error"),
      "score_b", score, "finite score values", "nonfinite_score"
    )
  }
  score
}


# =============================================================================
# Enhanced Conditional Moments with Small-Alpha Handling
# =============================================================================

#' Conditional mean of the cluster count at fixed concentrations
#'
#' This older name calls [mean_K_given_alpha()]. The finite sum also
#' applies at small positive concentrations, with no cutoff.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param alpha One or more positive, finite concentrations.
#'
#' @return One conditional mean \eqn{E[K_J \mid \alpha]}{E[K_J | alpha]} per concentration.
#'
#' @keywords internal
mean_K_given_alpha_safe <- function(J, alpha) {
  mean_K_given_alpha(J, alpha)
}


#' Conditional variance of the cluster count at fixed concentrations
#'
#' This older name calls [var_K_given_alpha()]. It sums nonnegative
#' terms, with no clipping or separate rule for small concentrations.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param alpha One or more positive, finite concentrations.
#'
#' @return One conditional variance \eqn{\mathrm{Var}(K_J \mid \alpha)}{Var(K_J | alpha)}
#'   per concentration.
#'
#' @keywords internal
var_K_given_alpha_safe <- function(J, alpha) {
  var_K_given_alpha(J, alpha)
}


# =============================================================================
# Combined Moments and Jacobian Computation
# =============================================================================


# Evaluate marginal moments and the score-identity Jacobian at one quadrature
# order.  Subtracting the exact alpha -> 0 limits mu(0)=1 and
# E[K^2|alpha=0]=1 is an exact control variate because every Gamma score has
# expectation zero.  It removes the constant-times-log(alpha) term that makes
# the uncentered shape-score quadrature inaccurate, and makes J=1 exact.
.jacobian_components_at_order <- function(J, a, b, M) {
  quad <- build_gamma_quadrature(a, b, M)
  alphas <- quad$alpha_nodes
  weights <- quad$weights_normalized

  mu <- mean_K_given_alpha(J, alphas)
  conditional_var <- var_K_given_alpha(J, alphas)
  conditional_second <- conditional_var + mu^2

  marginal_mean <- .quadrature_weighted_sum(weights, mu)
  marginal_second <- .quadrature_weighted_sum(weights, conditional_second)
  within_alpha <- .quadrature_weighted_sum(weights, conditional_var)
  between_alpha <- .quadrature_weighted_sum(
    weights, (mu - marginal_mean)^2
  )
  marginal_var <- within_alpha + between_alpha
  if (!is.finite(marginal_var) || marginal_var < 0 ||
      !is.finite(within_alpha) || within_alpha < 0 ||
      !is.finite(between_alpha) || between_alpha < 0) {
    .dpprior_abort_invalid(
      "marginal variance decomposition is non-finite or negative",
      c("dpprior_jacobian_error", "dpprior_numerical_error"),
      "marginal_var",
      c(
        total = marginal_var,
        within_alpha = within_alpha,
        between_alpha = between_alpha
      ),
      "finite non-negative variance components", "variance_decomposition"
    )
  }
  if (J == 1L) {
    marginal_mean <- 1
    marginal_var <- 0
  }

  shape_score <- score_a(alphas, a, b)
  rate_score <- score_b(alphas, a, b)
  centered_mean <- mu - 1
  centered_second <- conditional_second - 1

  dmean_da <- .quadrature_weighted_sum(
    weights, centered_mean * shape_score
  )
  dmean_db <- .quadrature_weighted_sum(
    weights, centered_mean * rate_score
  )
  dsecond_da <- .quadrature_weighted_sum(
    weights, centered_second * shape_score
  )
  dsecond_db <- .quadrature_weighted_sum(
    weights, centered_second * rate_score
  )

  jacobian <- matrix(
    c(
      dmean_da, dmean_db,
      dsecond_da - 2 * marginal_mean * dmean_da,
      dsecond_db - 2 * marginal_mean * dmean_db
    ),
    nrow = 2L, ncol = 2L, byrow = TRUE,
    dimnames = list(c("dM1", "dV"), c("da", "db"))
  )

  list(
    mean = marginal_mean,
    var = marginal_var,
    jacobian = jacobian,
    score_expectation = c(
      da = .quadrature_weighted_sum(weights, shape_score),
      db = .quadrature_weighted_sum(weights, rate_score)
    ),
    quadrature_metadata = .quadrature_metadata(quad)
  )
}


.jacobian_condition_grade <- function(rcond) {
  if (rcond <= .JACOBIAN_RCOND_SINGULAR) "singular" else
    if (rcond <= .JACOBIAN_RCOND_ILL) "ill_conditioned" else "well_conditioned"
}

# Return a scale-aware singularity diagnostic based on singular values.  A
# determinant alone is not suitable because it changes with parameter units.
.jacobian_matrix_condition <- function(jacobian, parameterization) {
  if (!is.matrix(jacobian) || !is.numeric(jacobian) ||
      !identical(dim(jacobian), c(2L, 2L)) ||
      any(!is.finite(jacobian))) {
    .dpprior_abort_invalid(
      "jacobian must be a finite 2 by 2 numeric matrix",
      c("dpprior_jacobian_error", "dpprior_numerical_error"),
      "jacobian", jacobian, "finite 2 by 2 numeric matrix",
      "invalid_jacobian"
    )
  }

  singular_values <- tryCatch(
    svd(jacobian, nu = 0L, nv = 0L)$d,
    error = function(error) {
      .dpprior_abort_invalid(
        sprintf(
          "singular-value decomposition of jacobian failed: %s",
          conditionMessage(error)
        ),
        c("dpprior_jacobian_error", "dpprior_numerical_error"),
        "jacobian", jacobian, "finite decomposable 2 by 2 matrix",
        "svd_failure"
      )
    }
  )
  if (any(!is.finite(singular_values))) {
    .dpprior_abort_invalid(
      "singular-value decomposition returned non-finite values",
      c("dpprior_jacobian_error", "dpprior_numerical_error"),
      "jacobian", jacobian, "finite singular values", "nonfinite_svd"
    )
  }
  largest <- max(singular_values)
  reciprocal_condition <- if (largest == 0) {
    0
  } else {
    min(singular_values) / largest
  }
  condition_number <- if (reciprocal_condition == 0) {
    Inf
  } else {
    1 / reciprocal_condition
  }
  rank_tolerance <- max(
    max(dim(jacobian)) * .Machine$double.eps,
    .JACOBIAN_RCOND_SINGULAR
  ) * largest
  numerical_rank <- if (largest == 0) {
    0L
  } else {
    as.integer(sum(singular_values > rank_tolerance))
  }
  status <- if (numerical_rank < 2L) "singular" else .jacobian_condition_grade(reciprocal_condition)

  list(
    parameterization = parameterization,
    status = status,
    determinant = as.numeric(det(jacobian)),
    reciprocal_condition = reciprocal_condition,
    condition_number = condition_number,
    rank = numerical_rank,
    singular_values = singular_values,
    thresholds = c(
      singular = .JACOBIAN_RCOND_SINGULAR,
      ill_conditioned = .JACOBIAN_RCOND_ILL
    )
  )
}

# Weyl's bound on singular-value perturbations, conditional on the
# componentwise reference errors. The Frobenius norm bounds the spectral
# norm. An interval crossing either classification threshold cannot certify
# a condition grade, even when all four derivatives agree individually.
.jacobian_rcond_interval <- function(reference, error) {
  sv <- .jacobian_matrix_condition(reference, "log-shape-log-rate")$singular_values
  radius <- norm(error, "F") + 16 * .Machine$double.eps * sv[1L]
  if (!is.finite(radius) || sv[1L] <= radius) {
    return(list(lower = 0, upper = 1, radius = radius, status = "unresolved"))
  }
  lo <- max(0, sv[2L] - radius) / (sv[1L] + radius)
  hi <- min(1, (sv[2L] + radius) / (sv[1L] - radius))
  grade <- .jacobian_condition_grade(lo)
  if (grade != .jacobian_condition_grade(hi)) grade <- "unresolved"
  list(lower = lo, upper = hi, radius = radius, status = grade)
}

# Keep the SVD of a rejected numerical matrix available for inspection,
# but do not present its grade as a property of the true moment map.
.jacobian_public_condition <- function(condition, J, passed) {
  condition$verified <- isTRUE(passed)
  structural <- J <= 2L && condition$status == "singular" && condition$solver$rank == J - 1L
  if (!structural && !condition$verified && condition$status != "unverified") {
    condition$computed_status <- condition$status
    condition$status <- "unverified"
    for (key in c("solver", "raw")) {
      condition[[key]]$computed_status <- condition[[key]]$status
      condition[[key]]$status <- "unverified"
    }
  }
  condition
}


.jacobian_conditioning <- function(jacobian, a, b) {
  raw <- .jacobian_matrix_condition(jacobian, "shape-rate")
  log_jacobian <- jacobian %*% diag(c(a, b))
  dimnames(log_jacobian) <- dimnames(jacobian)
  log_scale <- .jacobian_matrix_condition(
    log_jacobian, "log-shape-log-rate"
  )

  list(
    schema_version = 1L,
    status = log_scale$status,
    solver_parameterization = "log-shape-log-rate",
    raw = raw,
    solver = log_scale
  )
}


# Evaluate the score Jacobian at a release floor and, when possible, at a
# distinct higher order.  The higher-order result is returned; the difference
# is retained rather than silently assuming that refinement is monotone.
.jacobian_with_refinement <- function(J, a, b, M) {
  moments <- .jacobian_components_at_order(J, a, b, M)
  score_order <- max(as.integer(M), .JACOBIAN_SCORE_MIN_NODES)
  selected <- if (score_order == M) {
    moments
  } else {
    .jacobian_components_at_order(J, a, b, score_order)
  }
  orders <- .dp_verify_orders(score_order, .quadrature_verification_required_order(score_order))
  verification_order <- orders$used

  if (is.na(verification_order)) {
    return(list(
      moments = moments,
      jacobian = selected$jacobian,
      score_expectation = selected$score_expectation,
      diagnostics = list(
        schema_version = 1L,
        status = "approximate",
        method = "zero-limit score control variate",
        M_moments = as.integer(M),
        M_score = score_order,
        M_verification_required = orders$required,
        M_verification = NA_integer_,
        orders = orders,
        verification_available = FALSE,
        full_refinement = FALSE,
        reason = orders$reason,
        selected = selected$jacobian,
        verification = NULL,
        max_abs_difference = NA_real_,
        max_log_abs_difference = NA_real_,
        max_log_budget_ratio = NA_real_,
        max_raw_budget_ratio = NA_real_,
        max_budget_ratio = NA_real_,
        abs_tolerance = .JACOBIAN_DERIV_ABS_TOL,
        rel_tolerance = .JACOBIAN_DERIV_REL_TOL
      )
    ))
  }

  verification <- .jacobian_components_at_order(
    J, a, b, verification_order
  )
  absolute_difference <- abs(
    verification$jacobian - selected$jacobian
  )
  scale <- pmax(abs(verification$jacobian), abs(selected$jacobian))
  budget <- .JACOBIAN_DERIV_ABS_TOL + .JACOBIAN_DERIV_REL_TOL * scale
  # Apply the same numerical tolerances to the derivatives used by the
  # log-parameter solver. Keep the raw check as well for small a or b.
  parameters <- rep(c(a, b), each = 2L)
  raw_ratio <- absolute_difference / budget
  x <- selected$jacobian * parameters
  y <- verification$jacobian * parameters
  log_difference <- abs(y - x)
  log_ratio <- log_difference / (.JACOBIAN_DERIV_ABS_TOL +
                                 .JACOBIAN_DERIV_REL_TOL * pmax(abs(x), abs(y)))
  budget_ratio <- pmax(raw_ratio, log_ratio)
  within_budget <- all(is.finite(budget_ratio)) && all(budget_ratio <= 1)

  list(
    moments = moments,
    jacobian = verification$jacobian,
    score_expectation = verification$score_expectation,
    diagnostics = list(
      schema_version = 1L,
      status = if (within_budget) "converged" else "approximate",
      method = "zero-limit score control variate with order refinement",
      M_moments = as.integer(M),
      M_score = score_order,
      M_verification_required = orders$required,
      M_verification = verification_order,
      orders = orders,
      verification_available = TRUE,
      full_refinement = TRUE,
      reason = if (within_budget) NA_character_ else "order_disagreement",
      max_abs_difference = max(absolute_difference),
      max_log_abs_difference = max(log_difference),
      max_log_budget_ratio = max(log_ratio),
      max_raw_budget_ratio = max(raw_ratio),
      max_budget_ratio = max(budget_ratio),
      abs_tolerance = .JACOBIAN_DERIV_ABS_TOL,
      rel_tolerance = .JACOBIAN_DERIV_REL_TOL,
      selected = selected$jacobian,
      verification = verification$jacobian
    )
  )
}

# Newton's trial steps retain their original fixed-order cost and behavior.
# They are not final verification of a derivative or of a candidate fit.
.dp_trial_moments_with_jacobian <- function(J, a, b, M = .QUAD_NODES_DEFAULT) {
  assert_valid_J(J)
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  M <- .dpprior_validate_count(
    M, "M", minimum = 10L, maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_control_error"
  )

  derivative <- .jacobian_with_refinement(J, a, b, M)
  conditioning <- .jacobian_conditioning(derivative$jacobian, a, b)

  list(
    mean = derivative$moments$mean,
    var = derivative$moments$var,
    jacobian = derivative$jacobian,
    derivative_diagnostics = derivative$diagnostics,
    conditioning = conditioning
  )
}


# Use a different quadrature family from either Laguerre score order.
# Perturb log(shape) and log(rate), keeping both parameters strictly positive.
# Six integrations per direction supply two nested five-point stencils.
.dp_jacobian_check <- function(J, a, b, diagnostics) {
  parameters <- c(as.numeric(a), as.numeric(b))
  step <- 0.002
  direction <- function(k) {
    offsets <- c(-4, -2, -1, 1, 2, 4)
    samples <- vapply(offsets, function(i) {
      z <- parameters
      z[k] <- z[k] * exp(i * step)
      check <- .dp_integrate_gamma(J, z[1L], z[2L])
      if (!.dp_count_reference_ok(check, "legendre", J, z[1L], z[2L])) {
        stop("invalid independent moment evidence")
      }
      c(check$value[1:2], check$error[1:2])
    }, numeric(4L))
    stencil <- function(index, h) {
      coeff <- c(1, -8, 8, -1) / (12 * h)
      c(drop(samples[1:2, index] %*% coeff),
        drop(samples[3:4, index] %*% abs(coeff)))
    }
    fine <- stencil(c(2L, 3L, 4L, 5L), step)
    coarse <- stencil(c(1L, 2L, 5L, 6L), 2 * step)
    # Use the full change in step size, without a Richardson reduction.
    c(fine[1:2], abs(fine[1:2] - coarse[1:2]) + fine[3:4] + coarse[3:4])
  }
  check <- vapply(1:2, direction, numeric(4L))
  reference <- unname(check[1:2, ])
  error <- unname(check[3:4, ])
  # The stencil already differentiates with respect to log(a), log(b).
  # Multiplying its absolute tolerance by a large parameter could certify
  # even a sign reversal. Intersect the log and original raw budgets.
  log_budget <- .JACOBIAN_DERIV_ABS_TOL + .JACOBIAN_DERIV_REL_TOL * abs(reference)
  budget <- .JACOBIAN_DERIV_ABS_TOL * rep(pmin(1, parameters), each = 2L) +
    .JACOBIAN_DERIV_REL_TOL * abs(reference)
  # Along the fixed-mean profile the variance decreases with log(shape)
  # for J >= 3. This sign may be lost in a difference of two large terms
  # even if all four individual derivatives have the correct signs.
  profile <- function(x) x[2, 1] - (x[1, 1] / x[1, 2]) * x[2, 2]
  sensitivity <- sensitivity_error <- profile_budget <- NA_real_
  rcond_interval <- NULL
  if (J >= 3L) {
    sensitivity <- profile(reference)
    ratio <- reference[1, 1] / reference[1, 2]
    margin <- abs(reference[1, 2]) - error[1, 2]
    ratio_error <- if (isTRUE(margin > 0)) {
      (error[1, 1] + abs(ratio) * error[1, 2]) / margin
    } else Inf
    sensitivity_error <- error[2, 1] + abs(ratio) * error[2, 2] +
      (abs(reference[2, 2]) + error[2, 2]) * ratio_error +
      8 * .Machine$double.eps * (abs(reference[2, 1]) + abs(ratio * reference[2, 2]))
    profile_budget <- .JACOBIAN_PROFILE_REL_TOL * max(0, abs(sensitivity) - sensitivity_error)
    rcond_interval <- .jacobian_rcond_interval(reference, error)
  }
  compare <- function(jacobian) {
    if (!is.numeric(jacobian) || !identical(dim(jacobian), c(2L, 2L)) ||
        any(!is.finite(jacobian))) {
      return(list(passed = FALSE, reason = "invalid_derivative_matrix"))
    }
    observed <- jacobian %*% diag(parameters)
    d <- abs(observed - reference)
    signed <- all(abs(reference) <= error | sign(observed) == sign(reference))
    s <- if (J >= 3L) profile(observed) else NA_real_
    profile_delta <- abs(s - sensitivity)
    profile_ok <- J < 3L || (all(is.finite(c(s, sensitivity, sensitivity_error, profile_budget))) &&
      s < 0 && sensitivity + sensitivity_error < 0 &&
      sensitivity_error > 0 && sensitivity_error <= profile_budget / 10 &&
      profile_delta + sensitivity_error <= profile_budget)
    condition <- if (all(is.finite(observed))) {
      .jacobian_matrix_condition(observed, "log-shape-log-rate")
    } else NULL
    grade <- if (is.null(condition)) NA_character_ else condition$status
    # For J=1 both rows vanish. For J=2, Var(K)=(E[K]-1)(2-E[K]),
    # so the rows are proportional. Noise must not manufacture a second
    # independent direction, even when the componentwise budget is met.
    grade_ok <- if (J < 3L) {
      identical(grade, "singular") && condition$rank == J - 1L
    } else identical(grade, rcond_interval$status)
    passed <- all(is.finite(c(d, error, budget))) && signed && profile_ok && grade_ok &&
      all(error > 0 & error <= budget / 10 & d <= budget & error <= budget - d)
    list(passed = passed, difference = d, sign_agreement = signed,
         profile_sensitivity = s, profile_difference = profile_delta, profile_passed = profile_ok,
         computed_status = grade, condition_passed = grade_ok)
  }
  selected <- compare(diagnostics$selected)
  refined <- compare(diagnostics$verification)
  list(method = "log_parameter_five_point_legendre", steps = c(2 * step, step),
       reference = reference, error = error, tolerance = budget, log_tolerance = log_budget,
       profile_sensitivity = sensitivity, profile_error = sensitivity_error,
       profile_tolerance = profile_budget, profile_relative_tolerance = .JACOBIAN_PROFILE_REL_TOL,
       rcond_interval = rcond_interval,
       selected = selected, refined = refined, passed = selected$passed && refined$passed)
}

#' Differentiate the mean and variance of the cluster count
#'
#' At a fixed number of units `J`, calculate the marginal mean and
#' variance of the number of occupied clusters, \eqn{K_J}. The Jacobian
#' shows how these moments change as the Gamma shape or rate changes
#' with the other parameter held fixed.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter \eqn{\alpha}{alpha}.
#' @param M Number of quadrature nodes for the moments, from 10 to
#'   512 (default 80). Orders above 256 leave no room for the required
#'   second calculation of the derivatives.
#'
#' @details
#' Write \eqn{M_1 = E[K_J]} and \eqn{V = \mathrm{Var}(K_J)}{V = Var(K_J)}. Given
#' \eqn{\alpha}{alpha}, let \eqn{\kappa}{kappa} and \eqn{v} denote the conditional
#' mean and variance. The calculation uses finite sums for these
#' quantities and adds the two nonnegative contributions
#' \eqn{E[v]} and \eqn{\mathrm{Var}(\kappa)}{Var(kappa)} to obtain the variance.
#'
#' Let \eqn{h} be a bounded function of \eqn{\alpha}{alpha} that does
#' not depend on shape or rate. For \eqn{\theta}{theta} equal to \eqn{a}
#' or \eqn{b}, write \eqn{s_\theta}{s_theta} for the Gamma score.
#' Differentiating under the integral gives the usual score identity
#' \deqn{\partial_\theta E[h(\alpha)] = E[h(\alpha)s_\theta(\alpha)].}{d E[h(alpha)]/d theta = E[h(alpha) * s_theta(alpha)].}
#' Lee (in press, online supplement C) applies this identity to the
#' conditional count moments to obtain
#' \deqn{\partial_\theta M_1 = E[(\kappa - 1)s_\theta],}{d M_1/d theta = E[(kappa-1) * s_theta],}
#' \deqn{\partial_\theta V =
#'  E[(v + \kappa^2 - 1)s_\theta] - 2 M_1\partial_\theta M_1.}{d V/d theta = E[(v+kappa^2-1) * s_theta] - 2*M_1 * d M_1/d theta.}
#' The conditional mean and raw second moment tend to one as \eqn{\alpha}{alpha} tends to
#' zero. Subtracting one leaves the derivatives unchanged because the
#' score has mean zero. It reduces the effect of the logarithm in
#' [score_a()] near zero.
#'
#' @return A list with five components.
#'
#'   * `mean` and `var` are the marginal moments.
#'   * `jacobian` is a two-by-two matrix. Rows `dM1` and `dV` correspond
#'     to the mean and variance. Columns `da` and `db` correspond to
#'     shape and rate. Multiply the columns by `a` and `b`, respectively,
#'     to obtain the derivatives with respect to their logarithms.
#'   * `derivative_diagnostics` gives the orders, tolerances, differences,
#'     and verification results. Check `status` before using the matrix.
#'     An `"approximate"` result is for inspection only.
#'   * `conditioning` describes sensitivity to numerical error on the
#'     original (`raw`) and log (`solver`) scales. Its `status` uses the
#'     log scale. If the derivatives fail verification, `status` is
#'     `"unverified"` and `computed_status` retains the numerical
#'     classification, except for confirmed singularity at `J = 1` or 2.
#'
#' @section Numerical checks:
#' The first score calculation uses `M_score = max(M, 80)` nodes.
#' The second uses twice that many. The function returns the second
#' Jacobian when available. If the second order exceeds 512, it returns
#' the first Jacobian with `M_verification = NA` and `status = "approximate"`.
#'
#' For `"converged"`, corresponding derivatives `x` and `y` must differ
#' by at most `5e-5 + 2e-3 * max(abs(x), abs(y))` on both parameter
#' scales. [exact_K_moments()] checks the moments and can supply them
#' from its alternative integration method.
#'
#' Both score calculations must also agree with five-point differences
#' of moments obtained by independent integration. The steps in log
#' shape and log rate are 0.004 and 0.002. Estimated uncertainty
#' includes the change with step size and propagated integration errors.
#'
#' For `J >= 3`, the derivative of variance with respect to log shape
#' at fixed mean must be negative in all three calculations. For the
#' independent slope \eqn{s} and uncertainty \eqn{u}, set
#' \eqn{T = 0.1(|s| - u)}. Each score slope must differ from \eqn{s}
#' by at most \eqn{T - u}, with \eqn{0 < u \le T/10}{0 < u <= T/10}. Both log-scale
#' matrices must have the same conditioning classification throughout
#' the reference interval for the reciprocal condition number. This
#' interval uses singular-value perturbation bounds and the estimated
#' numerical errors. At `J = 1` and `J = 2` the required ranks are zero
#' and one, respectively. Neither case identifies both Gamma parameters.
#'
#' @examples
#' z <- moments_with_jacobian(J = 50, a = 2, b = 1)
#' c(mean = z$mean, variance = z$var)
#' z$derivative_diagnostics$status
#' z$conditioning$status
#' z$jacobian
#' z$jacobian["dM1", "da"]  # Local slope of the mean with respect to shape
#'
#' @seealso [exact_K_moments()], [score_a()], [score_b()],
#'   [verify_jacobian()], [DPprior_a2_newton()].
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @export
moments_with_jacobian <- function(J, a, b, M = .QUAD_NODES_DEFAULT) {
  result <- .dp_trial_moments_with_jacobian(J, a, b, M)
  d <- result$derivative_diagnostics
  if (!isTRUE(d$full_refinement)) {
    result$conditioning <- .jacobian_public_condition(result$conditioning, J, FALSE)
    return(result)
  }

  # The public moments also need their own verification, even if the raw
  # score rule has already been rejected. Keep failed trial values labelled.
  moments <- tryCatch(
    exact_K_moments(J, a, b, M, M_verify = d$M_verification, strict = TRUE),
    dpprior_marginal_convergence_error = identity
  )
  if (inherits(moments, "error")) {
    d$moment_verification <- list(passed = FALSE, reason = moments$code)
    if (d$status == "converged") {
      d$status <- "approximate"
      d$reason <- "unverified_moments"
    }
  } else {
    result$mean <- moments$mean
    result$var <- moments$var
    d$moment_verification <- list(passed = TRUE, engine = moments$quadrature$engine,
                                  reason = moments$quadrature$reason)
  }
  if (d$status == "converged") {
    d$independent <- tryCatch(.dp_jacobian_check(J, a, b, d), error = function(e) {
      list(passed = FALSE, reason = conditionMessage(e))
    })
    if (!isTRUE(d$independent$passed)) {
      d$status <- "approximate"
      d$reason <- "independent_derivative_disagreement"
    }
  }
  result$derivative_diagnostics <- d
  result$conditioning <- .jacobian_public_condition(result$conditioning, J, d$status == "converged")
  result
}


# =============================================================================
# Verification Functions
# =============================================================================

.jacobian_five_point_reference <- function(J, a, b, M, relative_step) {
  moment_vector <- function(shape, rate) {
    result <- .marginal_moments_fixed(J, shape, rate, M)
    c(mean = result$mean, var = result$var)
  }
  step_for <- function(parameter) {
    step <- min(parameter / 4, relative_step * max(1, abs(parameter)))
    if (!is.finite(step) || step <= 0) {
      .dpprior_abort_invalid(
        "finite-difference step is outside the numerical domain",
        c("dpprior_jacobian_error", "dpprior_numerical_error"),
        "relative_step", relative_step, "positive representable step",
        "invalid_fd_step"
      )
    }
    step
  }
  five_point <- function(minus_two, minus_one, plus_one, plus_two, step) {
    (minus_two - 8 * minus_one + 8 * plus_one - plus_two) / (12 * step)
  }

  step_a <- step_for(a)
  step_b <- step_for(b)
  derivative_a <- five_point(
    moment_vector(a - 2 * step_a, b),
    moment_vector(a - step_a, b),
    moment_vector(a + step_a, b),
    moment_vector(a + 2 * step_a, b),
    step_a
  )
  derivative_b <- five_point(
    moment_vector(a, b - 2 * step_b),
    moment_vector(a, b - step_b),
    moment_vector(a, b + step_b),
    moment_vector(a, b + 2 * step_b),
    step_b
  )
  jacobian <- cbind(da = derivative_a, db = derivative_b)
  rownames(jacobian) <- c("dM1", "dV")

  list(
    jacobian = jacobian,
    step = c(a = step_a, b = step_b),
    M = as.integer(M)
  )
}

#' Compare derivatives of cluster count moments with finite differences
#'
#' Compare the Jacobian from [moments_with_jacobian()] with a second
#' calculation that perturbs the Gamma shape and rate one at a time.
#' Both matrices give derivatives on the original parameter scale.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive, finite Gamma shape and rate, respectively.
#' @param eps Positive step multiplier for finite differences (default
#'   `1e-6`). For parameter `p` the step is `min(p / 4, eps * max(1, p))`.
#' @param M Initial quadrature order for the moments, an integer from
#'   10 to 512 (default 200). Full verification requires `M <= 256`.
#' @param verbose If `TRUE` (the default), print the comparison.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for this comparison, by default `5e-5` and `2e-3`. At least one
#'   must be positive. These do not change the separate checks in
#'   [moments_with_jacobian()].
#'
#' @details
#' The fourth-order, five-point central difference uses one fixed
#' quadrature order for every perturbation. This is the higher score
#' order if available, otherwise the first score order. With the defaults
#' it is 400. The calculation uses the same family of quadrature rules
#' as the scores. The separate check in [moments_with_jacobian()] uses
#' independently integrated moments and perturbs the log parameters.
#'
#' For a finite-difference entry `y` in the column for parameter `p`,
#' the allowed absolute discrepancy is
#' `abs_tol / max(1, p) + rel_tol * abs(y)`. This enforces agreement
#' on both the original and log scales. The reported discrepancies
#' measure agreement between calculations. They provide no bound on
#' the error in either derivative.
#'
#' @return A list, returned invisibly.
#'
#'   * `analytic` contains the numerically integrated score derivatives
#'     and `numeric` the finite differences. Rows `dM1` and `dV` refer
#'     to the mean and variance. Columns `da` and `db` refer to shape
#'     and rate. `reference_M` and `step` give the order and steps used.
#'   * `abs_error` gives absolute differences. `rel_error` divides each
#'     difference by `max(abs(y), abs_tol)`. `budget_ratio` divides it by
#'     the allowed discrepancy in `budget`. For a zero denominator, a
#'     zero difference gives zero and a positive difference gives `Inf`.
#'     The maxima are `max_abs_error`, `max_rel_error`, and `max_budget_ratio`.
#'   * `component_status` reports the original derivative checks
#'     (`order_refinement`) and the new comparison (`finite_difference`).
#'     `status` is `"converged"` only when both pass. Nonfinite matrices
#'     or discrepancy ratios give `"failed"`. Other disagreements or
#'     incomplete checks give `"approximate"`. `pass` is true only for
#'     `"converged"`.
#'   * `conditioning` describes the score Jacobian. For `J >= 3` its
#'     status is `"unverified"` if either check fails.
#'
#' @examples
#' z <- verify_jacobian(J = 50, a = 2, b = 1, verbose = FALSE)
#' z$component_status
#' z$reference_M
#' c(score = z$analytic["dM1", "da"], finite_diff = z$numeric["dM1", "da"])
#' z$max_budget_ratio
#'
#' @export
verify_jacobian <- function(
    J, a, b, eps = 1e-6, M = .QUAD_NODES_VERIFICATION,
    verbose = TRUE, abs_tol = .JACOBIAN_DERIV_ABS_TOL,
    rel_tol = .JACOBIAN_DERIV_REL_TOL) {
  assert_valid_J(J)
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  eps <- .dpprior_validate_scalar(
    eps, "eps", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_control_error"
  )
  M <- .dpprior_validate_count(
    M, "M", minimum = 10L, maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_control_error"
  )
  verbose <- .dpprior_validate_control(verbose, "verbose", "logical")
  abs_tol <- .dpprior_validate_scalar(
    abs_tol, "abs_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  rel_tol <- .dpprior_validate_scalar(
    rel_tol, "rel_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  if (abs_tol == 0 && rel_tol == 0) {
    .dpprior_abort_invalid(
      "at least one of abs_tol and rel_tol must be positive",
      c("dpprior_control_error", "dpprior_bounds_error"),
      "abs_tol/rel_tol", c(abs_tol = abs_tol, rel_tol = rel_tol),
      "at least one positive tolerance", "bounds"
    )
  }

  result <- moments_with_jacobian(J, a, b, M)
  J_analytic <- result$jacobian
  reference_order <- result$derivative_diagnostics$M_verification
  if (is.na(reference_order)) {
    reference_order <- result$derivative_diagnostics$M_score
  }
  reference <- .jacobian_five_point_reference(
    J, a, b, reference_order, eps
  )
  J_numeric <- reference$jacobian

  abs_error <- abs(J_analytic - J_numeric)
  safe_error_ratio <- function(denominator) {
    ratio <- abs_error
    positive <- denominator > 0
    ratio[positive] <- abs_error[positive] / denominator[positive]
    ratio[!positive] <- ifelse(abs_error[!positive] == 0, 0, Inf)
    ratio
  }
  relative_scale <- pmax(abs(J_numeric), abs_tol)
  rel_error <- safe_error_ratio(relative_scale)
  # Express the intersection of raw and log-parameter budgets in the
  # original coordinates so the returned errors have matching units.
  budget <- abs_tol / rep(pmax(1, c(a, b)), each = 2L) + rel_tol * abs(J_numeric)
  budget_ratio <- safe_error_ratio(budget)
  finite <- all(is.finite(J_analytic)) && all(is.finite(J_numeric)) &&
    all(is.finite(budget_ratio))
  comparison_pass <- finite && all(budget_ratio <= 1)
  comparison_status <- if (!finite) {
    "failed"
  } else if (comparison_pass) {
    "converged"
  } else {
    "approximate"
  }
  refinement_status <- result$derivative_diagnostics$status
  status <- if ("failed" %in% c(comparison_status, refinement_status)) {
    "failed"
  } else if (identical(comparison_status, "converged") &&
             identical(refinement_status, "converged")) {
    "converged"
  } else {
    "approximate"
  }
  pass <- identical(status, "converged")
  max_rel_error <- max(rel_error)

  if (isTRUE(verbose)) {
    cat(sprintf("Jacobian Verification (J=%d, a=%.2f, b=%.2f, M=%d)\n", J, a, b, M))
    cat(strrep("-", 60), "\n")

    cat("\nAnalytic Jacobian (score-based):\n")
    cat(sprintf("  dM1/da = %12.8f  dM1/db = %12.8f\n",
                J_analytic[1L, 1L], J_analytic[1L, 2L]))
    cat(sprintf("  dV/da  = %12.8f  dV/db  = %12.8f\n",
                J_analytic[2L, 1L], J_analytic[2L, 2L]))

    cat("\nNumeric Jacobian (finite diff):\n")
    cat(sprintf("  dM1/da = %12.8f  dM1/db = %12.8f\n",
                J_numeric[1L, 1L], J_numeric[1L, 2L]))
    cat(sprintf("  dV/da  = %12.8f  dV/db  = %12.8f\n",
                J_numeric[2L, 1L], J_numeric[2L, 2L]))

    cat("\nRelative Errors:\n")
    cat(sprintf("  dM1/da: %.2e  dM1/db: %.2e\n",
                rel_error[1L, 1L], rel_error[1L, 2L]))
    cat(sprintf("  dV/da:  %.2e  dV/db:  %.2e\n",
                rel_error[2L, 1L], rel_error[2L, 2L]))

    cat(sprintf("\nMax Relative Error: %.2e\n", max_rel_error))
    cat(sprintf("Max Budget Ratio:  %.2e [%s]\n",
                max(budget_ratio), toupper(status)))

    if (!comparison_pass) {
      cat("\nThe score and five-point calculations disagree beyond the mixed budget.\n")
      cat("Retain approximate status and compare against the adaptive release oracle.\n")
    }
    if (!identical(refinement_status, "converged")) {
      cat(sprintf(
        "\nScore-order refinement status is %s; overall convergence is withheld.\n",
        refinement_status
      ))
    }
  }

  invisible(list(
    analytic = J_analytic,
    numeric = J_numeric,
    abs_error = abs_error,
    rel_error = rel_error,
    budget = budget,
    budget_ratio = budget_ratio,
    max_abs_error = max(abs_error),
    max_rel_error = max_rel_error,
    max_budget_ratio = max(budget_ratio),
    status = status,
    component_status = c(
      order_refinement = refinement_status,
      finite_difference = comparison_status
    ),
    pass = pass,
    reference_M = reference$M,
    step = reference$step,
    conditioning = .jacobian_public_condition(result$conditioning, J, pass)
  ))
}


#' Check the mean of each Gamma score under quadrature
#'
#' Both scores satisfy \eqn{E[s_\theta(\alpha)] = 0}{E[s_theta(alpha)] = 0}. The rate score is
#' linear in \eqn{\alpha}{alpha}, so its integral is usually close to zero.
#' For small shapes, the logarithm in the shape score can leave a
#' substantial discrepancy even at high orders.
#'
#' @param a Positive, finite Gamma shape.
#' @param b Positive, finite Gamma rate.
#' @param M Number of nodes, an integer from 1 to 512 (default 200).
#' @param verbose If `TRUE`, print both estimated expectations.
#' @param tolerance Nonnegative absolute tolerance for each expectation
#'   (default `1e-3`).
#'
#' @details
#' This check integrates the scores alone. [moments_with_jacobian()]
#' subtracts the limiting conditional moments at zero concentration
#' before multiplying by the scores. It checks those derivatives
#' separately. The package tests also compare with adaptive integration
#' over log concentration.
#'
#' @return A list, returned invisibly. `E_score_a` and `E_score_b` are
#'   the two estimates. `abs_error` gives their distances from zero.
#'   The list records `M` and `tolerance`. If both errors are finite
#'   and at most `tolerance`, `passed` is true and `status` is
#'   `"converged"`. Otherwise `status` is `"approximate"`.
#'
#' @examples
#' \dontrun{
#' s <- DPprior:::verify_score_expectation(a = 2, b = 1)
#' s$abs_error
#' s$status
#' }
#' @keywords internal
verify_score_expectation <- function(
    a, b, M = .QUAD_NODES_VERIFICATION, verbose = TRUE,
    tolerance = 1e-3) {
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  M <- .dpprior_validate_count(
    M, "M", minimum = 1L, maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_control_error"
  )
  verbose <- .dpprior_validate_control(verbose, "verbose", "logical")
  tolerance <- .dpprior_validate_scalar(
    tolerance, "tolerance", lower = 0,
    .subclass = "dpprior_control_error"
  )

  quad <- build_gamma_quadrature(a, b, M)
  alphas <- quad$alpha_nodes
  w <- quad$weights_normalized

  E_sa <- .quadrature_weighted_sum(w, score_a(alphas, a, b))
  E_sb <- .quadrature_weighted_sum(w, score_b(alphas, a, b))
  absolute_error <- c(da = abs(E_sa), db = abs(E_sb))
  passed <- all(is.finite(absolute_error)) && all(absolute_error <= tolerance)
  status <- if (passed) "converged" else "approximate"

  if (isTRUE(verbose)) {
    cat(sprintf("Score Expectation Verification (a=%.2f, b=%.2f, M=%d)\n", a, b, M))
    cat(sprintf("  E[s_a(alpha)] = %.6e (should be ~= 0)\n", E_sa))
    cat(sprintf("  E[s_b(alpha)] = %.6e (should be ~= 0)\n", E_sb))

    if (!passed) {
      cat("\n  Note: E[s_a] has larger error because log(alpha) slows quadrature.\n")
      cat("  Raw score integration is marked approximate; the Jacobian uses\n")
      cat("  a zero-limit control variate and independent order refinement.\n")
    }
  }

  invisible(list(
    E_score_a = E_sa,
    E_score_b = E_sb,
    abs_error = absolute_error,
    tolerance = tolerance,
    status = status,
    passed = passed,
    M = M
  ))
}


#' Run the score, Jacobian, and Newton checks
#'
#' Check the mean of each Gamma score at three parameter pairs and
#' compare Jacobians with finite differences at four settings.
#' The remaining checks compare count moments to [exact_K_moments()]
#' within `1e-10`, inspect conditioning on the log scale, and try
#' matching a mean of five and variance of eight for 50 units.
#'
#' @param verbose If `TRUE`, print each comparison and the Newton iterates.
#'
#' @return `TRUE` invisibly if all checks pass for these cases,
#'   otherwise `FALSE` invisibly.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_jacobian_all()
#' }
#' @keywords internal
verify_jacobian_all <- function(verbose = TRUE) {
  if (isTRUE(verbose)) {
    cat(strrep("=", 70), "\n")
    cat("Module 07: Score-Based Jacobian - Full Verification Suite\n")
    cat(strrep("=", 70), "\n\n")
  }

  all_pass <- TRUE

  # Test 1: Score function expectations
  if (isTRUE(verbose)) {
    cat("[Test 1] Score function zero-expectation property\n")
    cat(strrep("-", 50), "\n")
    cat("Note: E[s_a] may show larger errors due to log(alpha) term.\n\n")
  }

  test_cases <- list(
    c(a = 2.0, b = 1.0),
    c(a = 1.5, b = 0.5),
    c(a = 3.0, b = 1.5)
  )

  for (tc in test_cases) {
    score_result <- verify_score_expectation(
      tc["a"], tc["b"], verbose = verbose
    )
    all_pass <- all_pass && score_result$passed
    if (isTRUE(verbose)) cat("\n")
  }

  # Test 2: Jacobian matches finite differences
  if (isTRUE(verbose)) {
    cat("[Test 2] Jacobian vs finite differences (M=200)\n")
    cat(strrep("-", 50), "\n\n")
  }

  test_cases <- list(
    list(J = 30, a = 1.5, b = 0.5),
    list(J = 50, a = 2.0, b = 1.0),
    list(J = 100, a = 2.0, b = 1.0),
    list(J = 50, a = 3.0, b = 1.5)
  )

  for (tc in test_cases) {
    result <- verify_jacobian(tc$J, tc$a, tc$b, verbose = verbose)
    all_pass <- all_pass && result$pass
    if (isTRUE(verbose)) cat("\n")
  }

  # Test 3: Moments consistency
  if (isTRUE(verbose)) {
    cat("[Test 3] Moments consistency check\n")
    cat(strrep("-", 50), "\n")
  }

  J <- 50; a <- 2.0; b <- 1.0
  result_jac <- moments_with_jacobian(J, a, b)
  result_mom <- exact_K_moments(J, a, b)

  mean_diff <- abs(result_jac$mean - result_mom$mean)
  var_diff <- abs(result_jac$var - result_mom$var)
  consistent <- mean_diff < 1e-10 && var_diff < 1e-10

  if (isTRUE(verbose)) {
    cat(sprintf("Mean (moments_with_jacobian): %.10f\n", result_jac$mean))
    cat(sprintf("Mean (exact_K_moments):       %.10f\n", result_mom$mean))
    cat(sprintf("Difference: %.2e\n", mean_diff))
    cat(sprintf("Var (moments_with_jacobian):  %.10f\n", result_jac$var))
    cat(sprintf("Var (exact_K_moments):        %.10f\n", result_mom$var))
    cat(sprintf("Difference: %.2e\n", var_diff))
    cat(sprintf("Status: %s\n\n", if (consistent) "PASS" else "FAIL"))
  }
  all_pass <- all_pass && consistent

  # Test 4: Jacobian non-singularity
  if (isTRUE(verbose)) {
    cat("[Test 4] Jacobian non-singularity check\n")
    cat(strrep("-", 50), "\n")
  }

  test_cases <- list(
    list(J = 30, a = 1.5, b = 0.5),
    list(J = 50, a = 2.0, b = 1.0),
    list(J = 100, a = 2.0, b = 1.0)
  )

  for (tc in test_cases) {
    result <- moments_with_jacobian(tc$J, tc$a, tc$b)
    condition <- result$conditioning$solver
    nonsingular <- identical(condition$status, "well_conditioned")

    if (isTRUE(verbose)) {
      cat(sprintf("J=%d, a=%.1f, b=%.1f: det=%.4f, cond=%.2e [%s]\n",
                  tc$J, tc$a, tc$b, condition$determinant,
                  condition$condition_number,
                  if (nonsingular) "PASS" else "FAIL"))
    }
    all_pass <- all_pass && nonsingular
  }

  # Test 5: Newton convergence
  if (isTRUE(verbose)) {
    cat("\n[Test 5] Newton convergence test\n")
    cat(strrep("-", 50), "\n")
  }

  newton_pass <- test_newton_convergence(J = 50, mu_target = 5.0, var_target = 8.0,
                                         verbose = verbose)
  all_pass <- all_pass && newton_pass

  # Summary
  if (isTRUE(verbose)) {
    cat("\n", strrep("=", 70), "\n", sep = "")
    cat(sprintf("Overall Result: %s\n",
                if (all_pass) "ALL TESTS PASSED" else "SOME TESTS FAILED"))
    cat(strrep("=", 70), "\n")
  }

  invisible(all_pass)
}


#' Try Newton updates on the Gamma shape and rate
#'
#' Use [moments_with_jacobian()] with `M = 200` to compute each
#' residual and update the parameters on their original scale.
#' The step is halved to seek a shape above 0.1 and a rate above
#' 0.01. This test uses only the residual norm to declare convergence.
#' For a fitted prior and its numerical checks, use [DPprior_a2_newton()].
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param mu_target Target mean of the occupied cluster count.
#' @param var_target Target variance of the count.
#' @param a0 Initial Gamma shape (default 2).
#' @param b0 Initial Gamma rate (default 1).
#' @param max_iter Last iteration to check (default 15), counting the
#'   starting values as iteration zero.
#' @param tol Tolerance for the Euclidean norm of the two moment
#'   residuals (default `1e-8`).
#' @param verbose If `TRUE`, print the iterates.
#'
#' @return `TRUE` if the norm falls below `tol`. A failed linear solve
#'   or exhausting the iterations returns `FALSE`.
#'
#' @keywords internal
test_newton_convergence <- function(J, mu_target, var_target,
                                    a0 = 2.0, b0 = 1.0,
                                    max_iter = 15L, tol = 1e-8,
                                    verbose = TRUE) {
  a <- a0
  b <- b0

  if (isTRUE(verbose)) {
    cat(sprintf("Target: E[K]=%.2f, Var(K)=%.2f\n", mu_target, var_target))
    cat(sprintf("Start:  a=%.4f, b=%.4f\n\n", a, b))
    cat("Iter |    a      |    b      |   E[K]    |  Var(K)   | ||F||\n")
    cat(strrep("-", 70), "\n")
  }

  for (iter in 0:max_iter) {
    result <- moments_with_jacobian(J, a, b, M = .QUAD_NODES_VERIFICATION)
    F_vec <- c(result$mean - mu_target, result$var - var_target)
    norm_F <- sqrt(sum(F_vec^2))

    if (isTRUE(verbose)) {
      cat(sprintf("%4d | %9.6f | %9.6f | %9.6f | %9.6f | %.2e\n",
                  iter, a, b, result$mean, result$var, norm_F))
    }

    if (norm_F < tol) {
      if (isTRUE(verbose)) {
        cat(sprintf("\nConverged in %d iterations!\n", iter))
      }
      return(TRUE)
    }

    delta <- tryCatch(
      solve(result$jacobian, -F_vec),
      error = function(e) NULL
    )

    if (is.null(delta)) {
      if (isTRUE(verbose)) cat("Jacobian singular!\n")
      return(FALSE)
    }

    # Damped update
    step <- 1.0
    while (step > 1e-10) {
      a_new <- a + step * delta[1]
      b_new <- b + step * delta[2]
      if (a_new > 0.1 && b_new > 0.01) break
      step <- step * 0.5
    }

    a <- a_new
    b <- b_new
  }

  if (isTRUE(verbose)) cat("Max iterations reached.\n")
  return(FALSE)
}
