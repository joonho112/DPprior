# =============================================================================
# Test Suite for Module 07: Score-Based Jacobian
# =============================================================================
#
# This file contains unit tests for the score-based Jacobian computation
# functions in R/07_jacobian.R.
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# =============================================================================

# Independent release oracle.  These helpers deliberately do not call the
# package's conditional-moment, score, or quadrature functions.  Integration
# is over t = log(b * alpha), for which the Gamma(a, 1) density including the
# Jacobian is exp(a*t - exp(t) - lgamma(a)).
.jacobian_test_conditional_moments <- function(J, alpha) {
  alpha <- as.numeric(alpha)
  if (J == 1L) {
    return(cbind(
      mean = rep(1, length(alpha)),
      var = rep(0, length(alpha))
    ))
  }

  r <- seq_len(J - 1L)
  probabilities <- matrix(
    vapply(
      alpha,
      function(value) value / (value + r),
      numeric(length(r))
    ),
    nrow = length(r), ncol = length(alpha)
  )
  cbind(
    mean = 1 + colSums(probabilities),
    var = colSums(probabilities * (1 - probabilities))
  )
}


.jacobian_test_adaptive_integral <- function(J, a, b, component) {
  integrand <- function(t) {
    value <- numeric(length(t))
    usable <- is.finite(t) &
      t > log(.Machine$double.xmin) - 40 &
      t < log(.Machine$double.xmax)
    if (!any(usable)) return(value)

    x <- exp(t[usable])
    conditional <- .jacobian_test_conditional_moments(J, x / b)
    conditional_mean <- conditional[, "mean"]
    conditional_second <- conditional[, "var"] + conditional_mean^2
    gamma_weight <- exp(a * t[usable] - x - lgamma(a))
    shape_score <- t[usable] - digamma(a)
    rate_score <- (a - x) / b

    value[usable] <- switch(
      component,
      mean = conditional_mean * gamma_weight,
      second = conditional_second * gamma_weight,
      dmean_da = (conditional_mean - 1) * shape_score * gamma_weight,
      dmean_db = (conditional_mean - 1) * rate_score * gamma_weight,
      dsecond_da = (conditional_second - 1) * shape_score * gamma_weight,
      dsecond_db = (conditional_second - 1) * rate_score * gamma_weight,
      score_a = shape_score * gamma_weight,
      score_b = rate_score * gamma_weight,
      stop("unknown adaptive-oracle component", call. = FALSE)
    )
    value
  }

  stats::integrate(
    integrand,
    lower = -Inf, upper = Inf,
    rel.tol = 2e-10, abs.tol = 1e-11,
    subdivisions = 2000L,
    stop.on.error = TRUE
  )$value
}


.jacobian_test_adaptive_moments <- function(J, a, b) {
  mean <- .jacobian_test_adaptive_integral(J, a, b, "mean")
  second <- .jacobian_test_adaptive_integral(J, a, b, "second")
  c(mean = mean, var = second - mean^2)
}


.jacobian_test_adaptive_score_jacobian <- function(J, a, b) {
  mean <- .jacobian_test_adaptive_integral(J, a, b, "mean")
  dmean_da <- .jacobian_test_adaptive_integral(J, a, b, "dmean_da")
  dmean_db <- .jacobian_test_adaptive_integral(J, a, b, "dmean_db")
  dsecond_da <- .jacobian_test_adaptive_integral(
    J, a, b, "dsecond_da"
  )
  dsecond_db <- .jacobian_test_adaptive_integral(
    J, a, b, "dsecond_db"
  )

  matrix(
    c(
      dmean_da, dmean_db,
      dsecond_da - 2 * mean * dmean_da,
      dsecond_db - 2 * mean * dmean_db
    ),
    nrow = 2L, byrow = TRUE,
    dimnames = list(c("dM1", "dV"), c("da", "db"))
  )
}


.jacobian_test_adaptive_five_point <- function(J, a, b, relative_step = 2e-4) {
  step_for <- function(parameter) {
    min(parameter / 4, relative_step * max(1, abs(parameter)))
  }
  five_point <- function(minus_two, minus_one, plus_one, plus_two, step) {
    (minus_two - 8 * minus_one + 8 * plus_one - plus_two) / (12 * step)
  }

  step_a <- step_for(a)
  step_b <- step_for(b)
  cbind(
    da = five_point(
      .jacobian_test_adaptive_moments(J, a - 2 * step_a, b),
      .jacobian_test_adaptive_moments(J, a - step_a, b),
      .jacobian_test_adaptive_moments(J, a + step_a, b),
      .jacobian_test_adaptive_moments(J, a + 2 * step_a, b),
      step_a
    ),
    db = five_point(
      .jacobian_test_adaptive_moments(J, a, b - 2 * step_b),
      .jacobian_test_adaptive_moments(J, a, b - step_b),
      .jacobian_test_adaptive_moments(J, a, b + step_b),
      .jacobian_test_adaptive_moments(J, a, b + 2 * step_b),
      step_b
    )
  )
}

# =============================================================================
# Score Function Tests
# =============================================================================

test_that("score_a computes correctly", {
  # s_a(α) = log(b) - ψ(a) + log(α)
  a <- 2.0
  b <- 1.0
  alpha <- 2.0

  # Manual calculation
  expected <- log(b) - digamma(a) + log(alpha)
  expect_equal(score_a(alpha, a, b), expected, tolerance = 1e-12)

  # Vectorized
  alphas <- c(0.5, 1.0, 2.0, 5.0)
  expected_vec <- log(b) - digamma(a) + log(alphas)
  expect_equal(score_a(alphas, a, b), expected_vec, tolerance = 1e-12)
})


test_that("score_b computes correctly", {
  # s_b(α) = a/b - α
  a <- 2.0
  b <- 1.0
  alpha <- 2.0

  # Manual calculation
  expected <- a / b - alpha
  expect_equal(score_b(alpha, a, b), expected, tolerance = 1e-12)

  # Vectorized
  alphas <- c(0.5, 1.0, 2.0, 5.0)
  expected_vec <- a / b - alphas
  expect_equal(score_b(alphas, a, b), expected_vec, tolerance = 1e-12)
})


test_that("score functions validate input", {
  expect_error(score_a(-1, 2, 1))
  expect_error(score_a(1, -2, 1))
  expect_error(score_a(1, 2, -1))
  expect_error(score_b(-1, 2, 1))
  expect_error(score_b(1, -2, 1))
  expect_error(score_b(1, 2, -1))
  expect_error(
    score_a(1, .Machine$double.xmin, .Machine$double.xmax),
    class = "dpprior_numerical_error"
  )
  expect_error(
    score_b(1, .Machine$double.xmax, .Machine$double.xmin),
    class = "dpprior_score_error"
  )
})


test_that("score_b expectation is approximately zero", {
  # E[s_b] = E[a/b - α] = a/b - E[α] = a/b - a/b = 0
  # This should be very close to zero with quadrature
  test_cases <- list(
    c(a = 1.0, b = 0.5),
    c(a = 2.0, b = 1.0),
    c(a = 1.5, b = 2.0),
    c(a = 3.0, b = 1.5)
  )

  for (tc in test_cases) {
    a <- tc["a"]
    b <- tc["b"]
    quad <- build_gamma_quadrature(a, b, 80)
    E_sb <- sum(quad$weights_normalized * score_b(quad$alpha_nodes, a, b))

    # Should be very close to zero (s_b is linear in α)
    expect_equal(E_sb, 0, tolerance = 1e-10)
  }
})


test_that("Score functions have zero expectation (adaptive check)", {
  # Use R's integrate() for independent verification
  a <- 2.0
  b <- 1.0

  sa <- function(x) score_a(x, a, b) * dgamma(x, shape = a, rate = b)
  sb <- function(x) score_b(x, a, b) * dgamma(x, shape = a, rate = b)

  E_sa <- integrate(sa, lower = 0, upper = Inf, subdivisions = 2000)$value
  E_sb <- integrate(sb, lower = 0, upper = Inf, subdivisions = 2000)$value

  # E_sa has larger error due to log(alpha) term near zero
  # E_sb is linear in alpha, so converges faster
  expect_equal(E_sa, 0, tolerance = 1e-6)
  expect_equal(E_sb, 0, tolerance = 1e-8)
})


# =============================================================================
# Jacobian Computation Tests
# =============================================================================

test_that("moments_with_jacobian returns correct structure", {
  result <- moments_with_jacobian(J = 50, a = 2.0, b = 1.0)

  expect_true(is.list(result))
  expect_true("mean" %in% names(result))
  expect_true("var" %in% names(result))
  expect_true("jacobian" %in% names(result))

  expect_true(is.numeric(result$mean))
  expect_true(is.numeric(result$var))
  expect_true(is.matrix(result$jacobian))

  expect_equal(nrow(result$jacobian), 2L)
  expect_equal(ncol(result$jacobian), 2L)
})


test_that("moments_with_jacobian matches exact_K_moments", {
  skip_on_cran()
  test_cases <- list(
    list(J = 30, a = 1.5, b = 0.5),
    list(J = 50, a = 2.0, b = 1.0),
    list(J = 100, a = 2.0, b = 1.0),
    list(J = 50, a = 3.0, b = 1.5)
  )

  for (tc in test_cases) {
    result_jac <- moments_with_jacobian(tc$J, tc$a, tc$b)
    result_mom <- exact_K_moments(tc$J, tc$a, tc$b)

    expect_equal(result_jac$mean, result_mom$mean, tolerance = 1e-10)
    expect_equal(result_jac$var, result_mom$var, tolerance = 1e-10)
  }
})


test_that("Jacobian (mean row) matches finite differences", {
  # Use higher M for derivatives involving log(alpha)
  J <- 50
  a <- 2.0
  b <- 1.0
  eps <- 1e-6
  M_use <- 200

  result <- moments_with_jacobian(J, a, b, M = M_use)

  m_pp <- exact_K_moments(J, a + eps, b, M = M_use)$mean
  m_pm <- exact_K_moments(J, a - eps, b, M = M_use)$mean
  dM1_da_num <- (m_pp - m_pm) / (2 * eps)

  m_mp <- exact_K_moments(J, a, b + eps, M = M_use)$mean
  m_mm <- exact_K_moments(J, a, b - eps, M = M_use)$mean
  dM1_db_num <- (m_mp - m_mm) / (2 * eps)

  expect_equal(result$jacobian[1, 1], dM1_da_num, tolerance = 1e-3)
  expect_equal(result$jacobian[1, 2], dM1_db_num, tolerance = 1e-6)
})


test_that("Jacobian matches finite differences (full matrix)", {
  skip_on_cran()
  eps <- 1e-6
  tol <- 0.01  # 1% relative tolerance

  test_cases <- list(
    list(J = 50, a = 2.0, b = 1.0),
    list(J = 50, a = 3.0, b = 1.5),
    list(J = 100, a = 2.0, b = 1.0)
  )

  for (tc in test_cases) {
    J <- tc$J
    a <- tc$a
    b <- tc$b

    # Use higher M for more accurate comparison
    M <- 200L
    result <- moments_with_jacobian(J, a, b, M = M)
    J_analytic <- result$jacobian

    # Numerical Jacobian with even higher M
    M_fd <- 250L
    m_a_plus <- exact_K_moments(J, a + eps, b, M_fd)
    m_a_minus <- exact_K_moments(J, a - eps, b, M_fd)
    m_b_plus <- exact_K_moments(J, a, b + eps, M_fd)
    m_b_minus <- exact_K_moments(J, a, b - eps, M_fd)

    dM1_da_num <- (m_a_plus$mean - m_a_minus$mean) / (2 * eps)
    dM1_db_num <- (m_b_plus$mean - m_b_minus$mean) / (2 * eps)
    dV_da_num <- (m_a_plus$var - m_a_minus$var) / (2 * eps)
    dV_db_num <- (m_b_plus$var - m_b_minus$var) / (2 * eps)

    J_numeric <- matrix(c(dM1_da_num, dM1_db_num, dV_da_num, dV_db_num),
                        nrow = 2, byrow = TRUE)

    # Compare with relative tolerance
    rel_err <- abs(J_analytic - J_numeric) / (abs(J_numeric) + 1e-10)
    max_rel_err <- max(rel_err)

    # Use expect_true with label (not info - deprecated in testthat 3.0)
    expect_true(
      max_rel_err < tol,
      label = sprintf("J=%d, a=%.1f, b=%.1f: max_rel_err=%.4f < %.4f",
                      J, a, b, max_rel_err, tol)
    )
  }
})


test_that("Jacobian is non-singular for typical parameters", {
  skip_on_cran()
  test_cases <- list(
    list(J = 30, a = 1.5, b = 0.5),
    list(J = 50, a = 2.0, b = 1.0),
    list(J = 100, a = 2.0, b = 1.0),
    list(J = 50, a = 3.0, b = 1.5)
  )

  for (tc in test_cases) {
    result <- moments_with_jacobian(tc$J, tc$a, tc$b)
    det_val <- det(result$jacobian)
    cond_val <- kappa(result$jacobian)

    # Use expect_true with label (not expect_lt with info)
    expect_true(
      abs(det_val) > 1e-10,
      label = sprintf("J=%d, a=%.1f, b=%.1f: det=%.2e > 1e-10",
                      tc$J, tc$a, tc$b, det_val)
    )

    expect_true(
      cond_val < 1e10,
      label = sprintf("J=%d, a=%.1f, b=%.1f: cond=%.2e < 1e10",
                      tc$J, tc$a, tc$b, cond_val)
    )
  }
})


test_that("Jacobian allows Newton convergence", {
  skip_on_cran()
  # Simple Newton iteration to verify the Jacobian works for moment matching
  J <- 50
  mu_target <- 5.0
  var_target <- 8.0

  # Start from rough initial guess
  a <- 2.0
  b <- 1.0

  for (iter in 1:15) {
    result <- moments_with_jacobian(J, a, b, M = 120L)
    F_vec <- c(result$mean - mu_target, result$var - var_target)
    norm_F <- sqrt(sum(F_vec^2))

    if (norm_F < 1e-8) break

    delta <- solve(result$jacobian, -F_vec)
    a <- a + delta[1]
    b <- b + delta[2]
  }

  # Should converge to target moments
  final <- exact_K_moments(J, a, b)
  expect_equal(final$mean, mu_target, tolerance = 1e-6)
  expect_equal(final$var, var_target, tolerance = 1e-6)
})


test_that("moments_with_jacobian handles different M values", {
  skip_on_cran()
  J <- 50
  a <- 2.0
  b <- 1.0

  result_40 <- moments_with_jacobian(J, a, b, M = 40)
  result_80 <- moments_with_jacobian(J, a, b, M = 80)
  result_120 <- moments_with_jacobian(J, a, b, M = 120)

  # Moments should converge with increasing M (tight tolerance)
  expect_equal(result_40$mean, result_80$mean, tolerance = 1e-6)
  expect_equal(result_80$mean, result_120$mean, tolerance = 1e-8)

  # =====================================================================
  # IMPORTANT: Jacobians converge MORE SLOWLY than moments!
  # =====================================================================
  # The score function s_a contains log(alpha) which is not smooth at alpha->0
  # This causes slower quadrature convergence for score-weighted integrands.
  # Use LOOSER tolerance (1e-2 instead of 1e-4) - this is EXPECTED BEHAVIOR
  # =====================================================================

  expect_equal(result_40$jacobian, result_80$jacobian, tolerance = 0.01)
  expect_equal(result_80$jacobian, result_120$jacobian, tolerance = 0.005)
})


test_that("moments_with_jacobian validates input", {
  expect_error(moments_with_jacobian(J = -1, a = 2, b = 1))
  expect_error(moments_with_jacobian(J = 50, a = -2, b = 1))
  expect_error(moments_with_jacobian(J = 50, a = 2, b = -1))
  expect_error(moments_with_jacobian(J = 50, a = 2, b = 1, M = 5))
})


# =============================================================================
# Golden Test Data (from adaptive integration reference)
# =============================================================================

test_that("Jacobian matches golden test values", {
  skip_on_cran()
  # Golden test data from Python adaptive integration (scipy.integrate.quad)
  # This is the GROUND TRUTH independent of quadrature
  golden <- list(
    list(J = 50, a = 2.0, b = 1.0,
         mean = 6.6396928911, var = 12.9545022869,
         dM1_da = 2.2455202979, dM1_db = -4.1355851664,
         dV_da = 2.9446327031, dV_db = -13.0382284995),

    list(J = 100, a = 2.0, b = 1.0,
         mean = 7.9785512638, var = 20.4068433344,
         dM1_da = 2.8965938003, dM1_db = -5.4201373588,
         dV_da = 5.5851245747, dV_db = -23.8421067085),

    list(J = 100, a = 3.0, b = 1.5,
         mean = 8.1073904979, var = 15.9908796535,
         dM1_da = 1.9408087472, dM1_db = -3.7036385429,
         dV_da = 2.8881654955, dV_db = -11.9313891758)
  )

  for (g in golden) {
    # Use high M for comparison with adaptive reference
    result <- moments_with_jacobian(g$J, g$a, g$b, M = 200)

    expect_equal(result$mean, g$mean, tolerance = 1e-6)
    expect_equal(result$var, g$var, tolerance = 1e-6)

    # Jacobian elements - looser tolerance due to quadrature approximation
    # of log(alpha) weighted integrands
    expect_equal(result$jacobian[1, 1], g$dM1_da, tolerance = 1e-3)
    expect_equal(result$jacobian[1, 2], g$dM1_db, tolerance = 1e-3)
    expect_equal(result$jacobian[2, 1], g$dV_da, tolerance = 1e-3)
    expect_equal(result$jacobian[2, 2], g$dV_db, tolerance = 1e-3)
  }
})


# =============================================================================
# Verification Function Tests
# =============================================================================

test_that("verify_jacobian runs without error", {
  result <- verify_jacobian(J = 50, a = 2.0, b = 1.0, verbose = FALSE)

  expect_true(is.list(result))
  expect_true("analytic" %in% names(result))
  expect_true("numeric" %in% names(result))
  expect_true("pass" %in% names(result))
})


test_that("verify_score_expectation runs without error", {
  result <- verify_score_expectation(a = 2.0, b = 1.0, verbose = FALSE)

  expect_true(is.list(result))
  expect_true("E_score_a" %in% names(result))
  expect_true("E_score_b" %in% names(result))
})


test_that("verify_jacobian_all completes", {
  skip_on_cran()
  result <- verify_jacobian_all(verbose = FALSE)
  expect_true(is.logical(result))
})


# =============================================================================
# Independent checks of the Jacobian and its conditioning
# =============================================================================

test_that("J=1 is exact and low-support Jacobians are diagnosed", {
  boundary <- moments_with_jacobian(J = 1, a = 0.1, b = 0.2, M = 80L)
  expect_identical(boundary$mean, 1)
  expect_identical(boundary$var, 0)
  expect_equal(boundary$jacobian, matrix(
    0, nrow = 2L, ncol = 2L,
    dimnames = list(c("dM1", "dV"), c("da", "db"))
  ))
  expect_identical(boundary$conditioning$status, "singular")
  expect_identical(boundary$conditioning$solver$rank, 0L)

  two_support <- moments_with_jacobian(J = 2, a = 2.5, b = 1, M = 160L)
  expect_identical(two_support$conditioning$status, "singular")
  expect_identical(two_support$conditioning$solver$rank, 1L)

  typical <- moments_with_jacobian(J = 50, a = 2.5, b = 1, M = 160L)
  expect_identical(typical$conditioning$status, "well_conditioned")
  expect_equal(
    typical$conditioning$solver_parameterization,
    "log-shape-log-rate"
  )
})


test_that("conditioning classes use the declared reciprocal-condition scale", {
  well <- .jacobian_matrix_condition(diag(c(1, 0.1)), "test")
  ill <- .jacobian_matrix_condition(diag(c(1, 1e-10)), "test")
  singular <- .jacobian_matrix_condition(diag(c(1, 1e-13)), "test")

  expect_identical(well$status, "well_conditioned")
  expect_identical(ill$status, "ill_conditioned")
  expect_identical(ill$rank, 2L)
  expect_identical(singular$status, "singular")
  expect_identical(singular$rank, 1L)
  expect_error(
    .jacobian_matrix_condition(matrix("x", 2L, 2L), "test"),
    class = "dpprior_jacobian_error"
  )
  expect_error(
    .jacobian_matrix_condition(matrix(c(1, 0, 0, Inf), 2L), "test"),
    class = "dpprior_numerical_error"
  )
})


test_that("score Jacobian meets the independent adaptive release grid", {
  skip_on_cran()
  phase3_grid <- expand.grid(
    J = c(2L, 20L, 100L),
    a = c(0.1, 0.5, 2.5, 10),
    b = c(0.2, 1, 5),
    grid = "phase3-primary",
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  discrepancy_grid <- expand.grid(
    J = c(2L, 20L, 100L),
    a = c(0.2, 1, 5),
    b = c(0.1, 1, 10),
    grid = "phase4-discrepancy",
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid <- rbind(phase3_grid, discrepancy_grid)
  if (!.full_comparisons()) {
    # Both grids, including the J = 2 case where the selected score fails.
    grid <- grid[c(1, 17, 36, 37, 50, 63), ]
  }

  metrics <- lapply(seq_len(nrow(grid)), function(index) {
    case <- grid[index, ]
    production <- moments_with_jacobian(
      case$J, case$a, case$b, M = 160L
    )
    reference <- .jacobian_test_adaptive_score_jacobian(
      case$J, case$a, case$b
    )
    error <- abs(production$jacobian - reference)
    budget <- 5e-5 / rep(pmax(c(case$a, case$b), 1), each = 2L) + 2e-3 * abs(reference)

    data.frame(
      max_abs = max(error),
      max_scaled_rel = max(error / pmax(abs(reference), 1e-5)),
      max_budget_ratio = max(error / budget),
      selected_within_budget = all(
        abs(production$derivative_diagnostics$selected - reference) <= budget
      ),
      independently_verified = isTRUE(production$derivative_diagnostics$independent$passed),
      derivative_status = production$derivative_diagnostics$status,
      conditioning_status = production$conditioning$status,
      stringsAsFactors = FALSE
    )
  })
  metrics <- do.call(rbind, metrics)

  expect_true(all(metrics$max_budget_ratio <= 1))
  expect_lt(max(metrics$max_scaled_rel), 0.002)
  expect_lt(max(metrics$max_abs), 0.08)
  # Even if the higher order is accurate, do not certify an inaccurate
  # selected score rule. This catches J=2, a=.2, b=.1 in this grid.
  expect_identical(metrics$derivative_status == "converged",
                   metrics$selected_within_budget)
  expect_identical(metrics$independently_verified, metrics$selected_within_budget)
  expect_true(all(metrics$conditioning_status[grid$J == 2L] == "singular"))
  expect_true(all(
    metrics$conditioning_status[grid$J > 2L] == "well_conditioned"
  ))
})


test_that("independent score identity agrees with adaptive five-point derivatives", {
  cases <- list(
    list(J = 100L, a = 0.1, b = 0.2),
    list(J = 100L, a = 0.2, b = 0.1),
    list(J = 20L, a = 0.2, b = 10),
    list(J = 50L, a = 2, b = 1)
  )

  errors <- vapply(cases, function(case) {
    score_reference <- .jacobian_test_adaptive_score_jacobian(
      case$J, case$a, case$b
    )
    finite_difference <- .jacobian_test_adaptive_five_point(
      case$J, case$a, case$b
    )
    max(abs(score_reference - finite_difference))
  }, numeric(1))

  expect_lt(max(errors), 1e-6)

  score_expectations <- c(
    .jacobian_test_adaptive_integral(20L, 0.1, 0.2, "score_a"),
    .jacobian_test_adaptive_integral(20L, 0.1, 0.2, "score_b")
  )
  expect_lt(max(abs(score_expectations)), 1e-8)
})


test_that("derivative diagnostics retain order provenance and honest status", {
  skip_on_cran()
  refined <- moments_with_jacobian(J = 100, a = 0.1, b = 0.2, M = 80L)
  expect_identical(refined$derivative_diagnostics$M_moments, 80L)
  expect_identical(refined$derivative_diagnostics$M_score, 80L)
  expect_identical(refined$derivative_diagnostics$M_verification, 160L)
  expect_true(refined$derivative_diagnostics$full_refinement)
  expect_identical(refined$derivative_diagnostics$status, "converged")
  expect_equal(
    refined$mean,
    exact_K_moments(100, 0.1, 0.2, M = 80L, M_verify = 160L, strict = TRUE)$mean,
    tolerance = 1e-12
  )

  ceiling_limited <- moments_with_jacobian(
    J = 20, a = 0.5, b = 1, M = 300L
  )
  expect_identical(
    ceiling_limited$derivative_diagnostics$status,
    "approximate"
  )
  expect_false(ceiling_limited$derivative_diagnostics$full_refinement)
  expect_identical(
    ceiling_limited$derivative_diagnostics$reason,
    "verification_unavailable"
  )

  verifier <- verify_jacobian(
    J = 1, a = 0.2, b = 0.1, M = 512L, verbose = FALSE
  )
  expect_identical(
    verifier$component_status[["order_refinement"]], "approximate"
  )
  expect_identical(
    verifier$component_status[["finite_difference"]], "converged"
  )
  expect_identical(verifier$status, "approximate")
  expect_false(verifier$pass)
})


test_that("refinement withholds convergence for an extreme in-domain case", {
  skip_on_cran()
  J <- 500L
  a <- 10^(-0.75)
  b <- 1e-3

  production <- moments_with_jacobian(J, a, b, M = 80L)
  diagnostics <- production$derivative_diagnostics
  expect_identical(diagnostics$M_score, 80L)
  expect_identical(diagnostics$M_verification, 160L)
  expect_identical(diagnostics$status, "approximate")
  expect_identical(diagnostics$reason, "order_disagreement")
  expect_gt(diagnostics$max_budget_ratio, 1)
  expect_equal(diagnostics$abs_tolerance, 5e-5)
  expect_equal(diagnostics$rel_tolerance, 2e-3)

  reference <- .jacobian_test_adaptive_score_jacobian(J, a, b)
  release_budget <- 5e-5 + 2e-3 * abs(reference)
  expect_gt(max(abs(production$jacobian - reference) / release_budget), 1)

  independent <- verify_jacobian(
    J, a, b, M = 80L, verbose = FALSE,
    abs_tol = 5e-5, rel_tol = 2e-3
  )
  expect_identical(
    independent$component_status[["order_refinement"]],
    "approximate"
  )
  expect_identical(independent$status, "approximate")
  expect_false(independent$pass)
})


test_that("Jacobian moments retain tiny non-degenerate marginal variance", {
  result <- moments_with_jacobian(
    J = 100L, a = 1e-6, b = 1e12, M = 80L
  )
  reference <- .marginal_moments_fixed(
    J = 100L, a = 1e-6, b = 1e12, M = 80L
  )

  expect_gt(result$var, 0)
  expect_equal(result$mean, reference$mean, tolerance = 1e-14)
  expect_equal(result$var, reference$var, tolerance = 1e-12)
})


test_that("Jacobian public controls fail with typed conditions", {
  expect_error(
    score_a(1, c(1, 2), 1),
    class = "dpprior_gamma_parameter_error"
  )
  expect_error(
    score_b(1, 1, NA_real_),
    class = "dpprior_gamma_parameter_error"
  )
  expect_error(
    moments_with_jacobian(20, c(1, 2), 1),
    class = "dpprior_gamma_parameter_error"
  )
  expect_error(
    moments_with_jacobian(20, NA_real_, 1),
    class = "dpprior_gamma_parameter_error"
  )
  expect_error(
    moments_with_jacobian(20, 1, Inf),
    class = "dpprior_gamma_parameter_error"
  )
  expect_error(
    moments_with_jacobian(20, 1, 1, M = 80.5),
    class = "dpprior_control_error"
  )
  expect_error(
    verify_jacobian(20, 1, 1, eps = 0, verbose = FALSE),
    class = "dpprior_control_error"
  )
  expect_error(
    verify_jacobian(20, 1, 1, abs_tol = -1, verbose = FALSE),
    class = "dpprior_control_error"
  )
  expect_error(
    verify_jacobian(
      20, 1, 1, abs_tol = 0, rel_tol = 0, verbose = FALSE
    ),
    class = "dpprior_bounds_error"
  )
  pure_relative_at_zero <- verify_jacobian(
    1, 1, 1, abs_tol = 0, rel_tol = 0.005, verbose = FALSE
  )
  # For J=1 the conditional and marginal laws are both exactly degenerate.
  expect_identical(pure_relative_at_zero$status, "converged")
  expect_true(all(pure_relative_at_zero$analytic == 0))
  expect_true(all(pure_relative_at_zero$numeric == 0))
  expect_true(all(pure_relative_at_zero$budget_ratio == 0))
  expect_true(all(is.finite(pure_relative_at_zero$budget_ratio)))
  expect_error(
    verify_score_expectation(1, 1, verbose = NA),
    class = "dpprior_control_error"
  )
})

# Near a fixed-concentration limit, an adaptive integral over (-Inf, Inf)
# can skip the peak. Integrate the Gamma Laplace transform instead.
.jacobian_test_laplace <- function(J, a, b) {
  i <- seq_len(J - 1L)
  harmonic <- c(0, cumsum(1 / i))
  # For p_i=alpha/(alpha+i), p_i*p_j=(j*p_j-i*p_i)/(j-i).
  c2 <- 1 + 2 * i * (harmonic[i] - harmonic[J - i])
  raw <- function(coeff) {
    integrand <- function(s) {
      t <- exp(s)
      kernel <- drop(exp(-outer(t, i)) %*% (i * coeff))
      t * (-expm1(-a * log1p(t / b))) * kernel
    }
    stats::integrate(integrand, -55, 5, rel.tol = 1e-12, abs.tol = 1e-11)$value
  }
  m <- raw(rep(1, J - 1L))
  c(1 + m, raw(c2) - m^2)
}

test_that("log-scale Jacobians are checked on both sides of the research CV cutoff", {
  skip_on_cran()
  cases <- list(
    c(50, 14408.961317393358, 12224.031663930095, 5, 3.2225),
    c(100, 9704.5882439956076, 7001.9346139945837, 6.5, 4.5245),
    c(50, 0.052633287609862918, 0.0090498701428254266, 5, 90),
    c(50, 0.0037740625857248977, 0.00012637090391940121, 2, 38.4)
  )
  for (case in cases) {
    J <- case[1L]
    pars <- case[2:3]
    result <- moments_with_jacobian(J, pars[1L], pars[2L], M = 160L)
    d <- result$derivative_diagnostics
    expect_true(d$moment_verification$passed)
    expect_equal(c(result$mean, result$var), case[4:5], tolerance = 1e-8)
    finite_difference <- function(h) {
      vapply(1:2, function(k) {
        f <- function(j) {
          p <- pars
          p[k] <- p[k] * exp(j * h)
          .jacobian_test_laplace(J, p[1L], p[2L])
        }
        (f(-2) - 8*f(-1) + 8*f(1) - f(2)) / (12*h)
      }, numeric(2L))
    }
    reference <- finite_difference(0.001)
    expect_lt(max(abs(reference - finite_difference(0.002))), 1e-7)
    budget <- rep(pmin(1, pars), each = 2L) * 5e-5 + 2e-3 * abs(reference)
    selected <- d$selected %*% diag(pars)
    refined <- d$verification %*% diag(pars)
    score_ok <- all(abs(selected-reference) <= budget & abs(refined-reference) <= budget)
    expect_identical(d$status == "converged", score_ok)
    if (pars[1L] > 9000) {
      expect_true(score_ok)
      expect_true(d$independent$passed)
      expect_lt(max(abs(refined-reference)), 1e-6)
    } else {
      expect_false(score_ok)
      expect_identical(d$status, "approximate")
    }
  }
})

test_that("equal quadrature orders' outcomes alone cannot certify a score", {
  x <- moments_with_jacobian(50, 0.052633287609862918, 0.0090498701428254266, 160L)
  d <- x$derivative_diagnostics
  expect_lte(d$max_budget_ratio, 1)
  expect_false(d$independent$selected$passed)
  expect_true(d$independent$refined$passed)
  expect_identical(d$reason, "independent_derivative_disagreement")
  expect_identical(d$status, "approximate")
})

test_that("fixed-mean slopes and reciprocal condition grades agree with independent references", {
  skip_on_cran()
  # Finite Gamma derivatives from differentiated Laplace integrals, also
  # checked by an independent central-moment expansion for large shapes.
  cases <- rbind(
    c(50, 3e6, 3e6, -2.6903228193565985e-6, 3.125079893388411e-7),
    c(50, 1e7, 1e7, -8.070969188393009e-7, 9.375245870435054e-8),
    c(50, 1906507.9900213243, 1617428.7301036259, -5.330763516966167e-6, 5.638370480060421e-7),
    c(50, 1e8, 1e8, -8.070969470089123e-8, 9.375248258111194e-9),
    c(50, 5e8, 5e8, -1.6141938990257556e-8, 1.875049694069818e-9),
    c(50, 7e8, 7e8, -1.1529956424167608e-8, 1.3393212122155628e-9),
    c(50, 1e9, 1e9, -8.070969498258735e-9, 9.375248496878828e-10),
    c(50, 2e9, 2e9, -4.0354847499118565e-9, 4.687624255071849e-10),
    c(50, 1e10, 1e10, -8.070969501075696e-10, 9.375248520755592e-11),
    c(3, 1e8, 1e8, -1.1764705837946942e-9, 1.2157598431534905e-9),
    c(3, 2750000, 27500, -1.3749680372858674e-10, 1.2235485289650232e-9),
    c(3, 2e6, 2e6/12, -8.890005099045469e-9, 1.4526811590092619e-8),
    c(10, 3e6, 93750, -2.8611204024573913e-7, 9.807849019359350e-8)
  )
  for (i in .comparison_cases(seq_len(nrow(cases)), c(1, 3, 7, 10, 13))) {
    J <- cases[i, 1]
    a <- cases[i, 2]
    b <- cases[i, 3]
    s <- cases[i, 4]
    rc <- cases[i, 5]
    grade <- if (rc <= sqrt(.Machine$double.eps)) "ill_conditioned" else "well_conditioned"
    v <- moments_with_jacobian(J, a, b)
    d <- v$derivative_diagnostics
    g <- d$independent
    if (i <= 3L) expect_identical(d$status, "converged")
    if (d$status == "converged") {
      expect_true(g$passed && v$conditioning$verified)
      expect_identical(v$conditioning$status, grade)
      expect_lte(g$rcond_interval$lower, rc)
      expect_gte(g$rcond_interval$upper, rc)
      for (checked in list(g$selected, g$refined)) {
        expect_lte(abs(checked$profile_sensitivity / s - 1), .10)
        expect_true(checked$condition_passed && checked$profile_passed)
      }
    } else {
      expect_identical(d$status, "approximate")
      expect_false(v$conditioning$verified)
      expect_identical(v$conditioning$status, "unverified")
      expect_identical(v$conditioning$solver$status, "unverified")
      expect_true(is.character(v$conditioning$solver$computed_status))
    }
    # The verifier's own default is M=200, independent of the M=80 above.
    w <- verify_jacobian(J, a, b, verbose = FALSE)
    if (w$pass) {
      x <- w$analytic %*% diag(c(a, b))
      slope <- x[2, 1] - x[1, 1] / x[1, 2] * x[2, 2]
      expect_lte(abs(slope / s - 1), .10)
      expect_identical(w$conditioning$status, grade)
    } else {
      expect_identical(w$conditioning$status, "unverified")
      expect_false(w$conditioning$verified)
    }
  }
})

test_that("the grade test catches a small slope change across a condition threshold", {
  J <- 3L
  a <- 3e6
  b <- 375000
  g <- moments_with_jacobian(J, a, b)$derivative_diagnostics$independent
  ref <- g$reference %*% diag(1 / c(a, b))
  changed <- ref
  changed[2, 1] <- changed[2, 1] + .055 * g$profile_sensitivity / a
  for (order in c("selected", "verification")) {
    z <- list(selected = ref, verification = ref)
    z[[order]] <- changed
    x <- .dp_jacobian_check(J, a, b, z)
    bad <- if (order == "selected") x$selected else x$refined
    good <- if (order == "selected") x$refined else x$selected
    expect_identical(x$rcond_interval$status, "ill_conditioned")
    expect_true(bad$profile_passed && bad$sign_agreement)
    expect_identical(bad$computed_status, "well_conditioned")
    expect_false(bad$condition_passed)
    expect_false(x$passed)
    expect_true(good$passed)
  }
})

test_that("ambiguous condition intervals and missing orders cannot certify conditioning", {
  for (threshold in c(1e-12, sqrt(.Machine$double.eps))) {
    band <- .jacobian_rcond_interval(diag(c(1, threshold)), matrix(threshold / 100, 2, 2))
    expect_lt(band$lower, threshold)
    expect_gt(band$upper, threshold)
    expect_identical(band$status, "unresolved")
  }
  unknown <- .jacobian_rcond_interval(diag(2), matrix(2, 2, 2))
  expect_identical(unknown$status, "unresolved")
  v <- moments_with_jacobian(50L, 1, 1, M = 257L)
  expect_identical(v$conditioning$status, "unverified")
  expect_identical(v$conditioning$raw$status, "unverified")
  expect_identical(v$conditioning$computed_status, "well_conditioned")
  expect_false(v$conditioning$verified)
})

test_that("score noise cannot create a second direction for Bernoulli support", {
  skip_on_cran()
  normal <- moments_with_jacobian(2L, 1, 1)
  expect_identical(normal$derivative_diagnostics$status, "converged")
  expect_identical(normal$conditioning$status, "singular")
  expect_identical(normal$conditioning$solver$rank, 1L)

  # At a=b=1 the mean derivative is nonzero. A perturbation orthogonal
  # to the exact proportionality can be tiny in components yet full rank.
  d <- normal$derivative_diagnostics
  for (order in c("selected", "verification")) {
    injected <- d
    injected[[order]][2, 1] <- injected[[order]][2, 1] + 1e-9
    g <- .dp_jacobian_check(2L, 1, 1, injected)
    bad <- if (order == "selected") g$selected else g$refined
    expect_true(all(bad$difference + g$error <= g$tolerance))
    expect_false(bad$condition_passed)
    expect_false(g$passed)
  }
  for (a in c(1e8, 1e9, 1e10)) {
    z <- moments_with_jacobian(2L, a, a)
    if (z$derivative_diagnostics$status == "converged") {
      expect_identical(z$conditioning$solver$rank, 1L)
      expect_identical(z$conditioning$status, "singular")
    } else {
      expect_false(z$conditioning$verified)
      if (z$conditioning$solver$rank != 1L) {
        expect_identical(z$conditioning$status, "unverified")
      }
    }
    w <- verify_jacobian(2L, a, a, verbose = FALSE)
    if (w$conditioning$solver$rank != 1L) expect_false(w$pass)
  }
})
