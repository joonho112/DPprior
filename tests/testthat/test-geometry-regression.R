test_that("endpoint scale separates attainable variance from the fixed-alpha floor", {
  skip_on_cran()
  # The same positive, finite Gamma priors as the independent moment series.
  for (p in list(c(5e-7, 2000), c(1e-6, 3000), c(1e-6, 5000))) {
    y <- exact_K_moments(500L, p[1], p[2], M = 80L, M_verify = 160L, strict = TRUE)
    d <- .dp_inverse_domain(500L, y$mean, y$var)
    expect_identical(d$status, "interior")
    expect_gt(y$var, d$lower_interval[["upper"]])
    expect_lt(diff(d$lower_interval), 1e-11 * (y$mean - 1))
  }
  cases <- list(c(1 + 1e-12, 2e-13, 5e-12), c(500 - 1e-11, 5e-12, 1.5e-11))
  for (r in cases) {
    below <- .dp_inverse_domain(500L, r[1], r[2])
    expect_identical(below$status, "infeasible")
    expect_identical(below$code, "variance_below_floor")
    expect_identical(.dp_inverse_domain(500L, r[1], r[3])$status, "interior")
    expect_identical(.dp_inverse_domain(500L, r[1], below$lower)$status, "boundary_uncertain")
    expect_identical(.dp_inverse_domain(500L, r[1], below$upper)$status, "boundary_limit")
    expect_identical(.dp_inverse_domain(500L, r[1], below$upper * (1 - 1e-8))$status, "interior")
    expect_identical(.dp_inverse_domain(500L, r[1], below$upper * (1 + 1e-8))$status, "infeasible")
  }
})

test_that("large parameters cannot inflate the tolerance of log derivatives", {
  skip_on_cran()
  a <- 1906507.9900213245
  b <- 1617428.7301036259
  out <- moments_with_jacobian(50L, a, b, M = 80L)
  d <- out$derivative_diagnostics
  expect_identical(d$status, "converged")
  g <- d$independent
  expect_true(g$passed)
  expect_equal(g$tolerance, 5e-5 + 2e-3 * abs(g$reference))
  expect_lt(g$profile_sensitivity + g$profile_error, 0)
  expect_lt(abs(g$profile_sensitivity + 5.330763516966167e-6), 1e-8)
  expect_lt(abs(out$jacobian[2, 1] * a - 2.202307706849037), 1e-6)
  for (bad in list(matrix(0, 2L, 2L), -out$jacobian, 1.01 * out$jacobian)) {
    z <- d
    z$selected <- bad
    v <- .dp_jacobian_check(50L, a, b, z)
    expect_false(v$passed)
    expect_false(v$selected$passed)
    expect_true(v$refined$passed)
    z <- d
    z$verification <- bad
    v <- .dp_jacobian_check(50L, a, b, z)
    expect_false(v$passed)
    expect_true(v$selected$passed)
    expect_false(v$refined$passed)
  }
  # Every component still fits the tolerance. The fixed-mean slope is positive.
  z <- d
  z$selected[2, 1] <- z$selected[2, 1] + 2e-5 / a
  v <- .dp_jacobian_check(50L, a, b, z)
  expect_true(all(v$selected$difference + v$error <= v$tolerance))
  expect_true(v$selected$sign_agreement)
  expect_gt(v$selected$profile_sensitivity, 0)
  expect_false(v$selected$profile_passed)
  expect_false(v$passed)
})

test_that("large-shape score errors cannot pass on raw absolute tolerance alone", {
  for (x in c(1e9, 1e11, 5e11)) {
    y <- moments_with_jacobian(50L, x, x, M = 80L)
    d <- y$derivative_diagnostics
    # Allow an accurate implementation even if the score rule later changes.
    slope <- (y$jacobian[2, 1] - y$jacobian[1, 1] / y$jacobian[1, 2] * y$jacobian[2, 2]) * x
    if (d$status == "converged") {
      expect_lt(slope, 0)
      expect_true(d$independent$passed)
      expect_lte(abs(y$jacobian[2, 1] * x - 2.027528864), 5e-5 + 2e-3 * 2.027528864)
    } else {
      expect_identical(d$status, "approximate")
      expect_false(isTRUE(d$independent$passed))
    }
  }
})

test_that("unavailable derivative orders are never clamped to the node ceiling", {
  original <- .jacobian_components_at_order
  calls <- integer()
  testthat::local_mocked_bindings(
    .jacobian_components_at_order = function(J, a, b, M) {
      calls <<- c(calls, M)
      original(J, a, b, M)
    },
    .package = "DPprior"
  )
  available <- moments_with_jacobian(50L, 1, 1, M = 256L)$derivative_diagnostics
  expect_identical(calls, c(256L, 512L))
  expect_identical(available$M_verification_required, 512L)
  expect_identical(available$orders$used, 512L)
  expect_true(available$verification_available)
  expect_identical(available$status, "converged")
  for (m in c(257L, 300L, 512L)) {
    calls <- integer()
    d <- moments_with_jacobian(50L, 1, 1, M = m)$derivative_diagnostics
    expect_identical(calls, m)
    expect_identical(d$orders$selected, m)
    expect_identical(d$orders$required, 2L * m)
    expect_identical(d$M_verification_required, 2L * m)
    expect_identical(d$orders$used, NA_integer_)
    expect_identical(d$M_verification, NA_integer_)
    expect_false(d$verification_available)
    expect_false(d$full_refinement)
    expect_null(d$verification)
    expect_identical(d$reason, "verification_unavailable")
    expect_identical(d$status, "approximate")
  }
})
