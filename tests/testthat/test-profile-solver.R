test_that("bounded profile search independently verifies the difficult targets", {
  skip_on_cran()
  targets <- rbind(
    c(50, 5, 3.5), c(50, 5, 10), c(50, 5, 3.2225), c(50, 5, 90),
    c(50, 2, 38.4), c(100, 6.5, 4.5245),
    c(20, 4, 15), c(20, 6, 25), c(50, 15, 70)
  )
  for (i in seq_len(nrow(targets))) {
    J <- as.integer(targets[i, 1L])
    x <- .dp_profile_solve(J, targets[i, 2L], targets[i, 3L])
    expect_true(x$ok, info = paste(i, x$reason))
    expect_identical(x$reason, "verified")
    expect_true(all(is.finite(c(x$a, x$b))) && x$a > 0 && x$b > 0)
    expect_true(log(x$a) >= x$bracket[1L] && log(x$a) <= x$bracket[2L])
    expect_true(x$moments$quadrature$verification_passed)
    expect_identical(x$moments$quadrature$M_selected, 80L)
    expect_identical(x$moments$quadrature$M_verification, 160L)
    expect_identical(x$target, c(mean = targets[i, 2L], variance = targets[i, 3L]))
    expect_identical(x$tolerance, 1e-8 + 1e-8 * pmax(abs(x$target), 1))
    expect_identical(names(x$residuals), c("selected", "verification", "legendre", "chebyshev"))
    for (delta in x$residuals) {
      expect_true(all(is.finite(delta) & abs(delta) <= x$tolerance))
    }
    for (engine in c("legendre", "chebyshev")) {
      y <- x$references[[engine]]
      expect_true(.dp_count_reference_ok(y, engine, J, x$a, x$b))
      expect_true(all(y$error[1:2] <= x$tolerance - abs(y$value[1:2] - x$target)))
    }
    expect_lte(x$cost$expansions, 32L)
    expect_lte(x$cost$outer_evaluations, 100L)
    expect_lte(x$cost$max_inner_evaluations, 100L)
    expect_identical(length(x$trace), 1L + x$cost$expansions + x$cost$outer_evaluations)
    expect_equal(x$cost$inner_evaluations, sum(vapply(x$trace, `[[`, integer(1), "evaluations")))
    expect_equal(x$cost$inner_iterations, sum(vapply(x$trace, `[[`, integer(1), "iterations")))
    expect_identical(x$cost$strict_calls, 1L)
    expect_gt(x$cost$verification_nodes, 0L)
  }
})

test_that("profile search uses rates on both sides of the support midpoint", {
  # Generate a fresh target without using the profile search's Laplace rule.
  ref <- .dp_integrate_gamma(20L, 3.27, .028, engine = "chebyshev")
  expect_true(ref$ok)
  expect_gt(ref$value[["mean"]], 10.5)
  x <- .dp_profile_solve(20L, ref$value[["mean"]], ref$value[["variance"]],
                         M = 160L, M_verify = 320L)
  expect_true(x$ok)
  expect_identical(x$moments$quadrature$M_verification, 320L)
  expect_equal(x$a, 3.27, tolerance = 1e-7)
  expect_equal(x$b, .028, tolerance = 1e-7)
})

test_that("bracket failures remain numerical limits, never infeasibility claims", {
  # This internal search is deliberately called without the public domain filter.
  shape <- .dp_profile_solve(50L, 5, 3)
  expect_false(shape$ok)
  expect_identical(shape$reason, "shape_not_bracketed")
  expect_identical(shape$cost$expansions, 32L)
  expect_identical(shape$cost$strict_calls, 0L)
  expect_null(shape$moments)
  rate <- .dp_profile_solve(50L, 5, 180)
  expect_false(rate$ok)
  expect_identical(rate$reason, "rate_not_bracketed")
  expect_lte(rate$cost$expansions, 32L)
  expect_lte(rate$cost$max_inner_evaluations, 100L)
  expect_null(rate$moments)
})

test_that("order ceilings and user precision apply before accepting a root", {
  blocked <- .dp_profile_solve(50L, 5, 90, M = 257L, M_verify = 512L)
  expect_false(blocked$ok)
  expect_identical(blocked$reason, "verification_unavailable")
  expect_length(blocked$trace, 0L)
  expect_identical(blocked$cost$strict_calls, 0L)
  exact <- .dp_profile_solve(50L, 5, 90, verification_abs_tol = 0, verification_rel_tol = 0)
  expect_false(exact$ok)
  expect_identical(exact$reason, "independent_disagreement")
  tight <- .dp_profile_solve(50L, 5, 90, tol_F = 1e-16, tol_rel = 0)
  expect_false(tight$ok)
  expect_true(tight$reason %in% c("target_residual", "independent_target_residual"))
  expect_identical(tight$cost$strict_calls, 1L)
})

test_that("a missing or stale reference prevents profile verification", {
  original <- .dp_integrate_gamma
  testthat::local_mocked_bindings(
    .dp_integrate_gamma = function(J, a, b, what = "moments", engine = "legendre") {
      x <- original(J, a, b, what, engine)
      if (engine == "chebyshev") x$inputs[["b"]] <- b * 2
      x
    }, .package = "DPprior"
  )
  x <- .dp_profile_solve(50L, 5, 90)
  expect_false(x$ok)
  expect_identical(x$reason, "chebyshev_verification_failed")
  expect_identical(x$cost$strict_calls, 0L)
  expect_null(x$moments)
})

test_that("independent agreement cannot override strict verification failure", {
  testthat::local_mocked_bindings(
    exact_K_moments = function(..., strict) {
      stop(if (isTRUE(strict)) "strict computation unavailable" else "missing strict")
    }, .package = "DPprior"
  )
  x <- .dp_profile_solve(50L, 5, 90)
  expect_false(x$ok)
  expect_identical(x$reason, "strict_verification_failed")
  expect_identical(x$detail, "strict computation unavailable")
  expect_identical(x$cost$strict_calls, 1L)
  expect_null(x$moments)
})

test_that("unresolved search calculations cannot create a successful result", {
  testthat::local_mocked_bindings(
    .dp_weight_log_laplace = function(...) stop("nonfinite Laplace evaluation"),
    .package = "DPprior"
  )
  x <- .dp_profile_solve(50L, 5, 90)
  expect_false(x$ok)
  expect_identical(x$reason, "profile_search_failed")
  expect_identical(x$detail, "nonfinite Laplace evaluation")
  expect_identical(x$cost$inner_evaluations, 1L)
  expect_identical(x$cost$strict_calls, 0L)
  expect_null(x$moments)
})

test_that("a nominally strict result without retained evidence is rejected", {
  strict_path <- exact_K_moments
  testthat::local_mocked_bindings(
    exact_K_moments = function(...) {
      y <- strict_path(...)
      y$quadrature$audit$independent$error <- NULL
      y
    }, .package = "DPprior"
  )
  x <- .dp_profile_solve(50L, 5, 90)
  expect_false(x$ok)
  expect_identical(x$reason, "strict_evidence_missing")
  expect_identical(x$cost$strict_calls, 1L)
})
