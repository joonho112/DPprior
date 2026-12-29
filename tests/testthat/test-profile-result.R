test_that("A2-MN distinguishes inadmissible targets from computational limits", {
  skip_on_cran()
  for (v in c(3, 180, 181)) {
    x <- tryCatch(DPprior_a2_newton(50, 5, v), error = identity)
    expect_s3_class(x, "dpprior_inverse_domain_error")
    expect_identical(x$status, if (v == 180) "boundary_limit" else "infeasible")
  }
  for (v in c(3.5, 10)) {
    x <- DPprior_a2_newton(50, 5, v)
    expect_identical(x$schema$version, 1L)
    expect_true(x$verified && x$usable)
  }
  x <- tryCatch(DPprior_a2_newton(10, 9.5, 4), error = identity)
  expect_s3_class(x, "dpprior_numerical_limit_error")
  expect_identical(x$domain$status, "interior")
  expect_identical(x$requested$var_K, 4)
  expect_false(x$verified || x$usable)
  expect_identical(x$reason, "profile_parameter_boundary")
})

test_that("profile recovery preserves requested moments and independent evidence", {
  skip_on_cran()
  cases <- rbind(c(50, 5, 90), c(50, 2, 38.4), c(50, 5, 3.2225),
                 c(100, 6.5, 4.5245), c(20, 4, 15), c(20, 6, 25), c(50, 15, 70))
  for (i in seq_len(nrow(cases))) {
    r <- cases[i, ]
    fit <- DPprior_a2_newton(r[1], r[2], r[3])
    expect_identical(fit$method, "A2-MN+profile")
    expect_identical(fit$schema$version, 2L)
    expect_true(fit$usable && fit$verified && fit$converged)
    expect_true(length(fit$computation$attempts) >= 1L)
    expect_true(fit$computation$fallback$used)
    expect_identical(fit$inverse$request$var_K, r[3])
    proof <- fit$verification$profile
    expect_named(proof$references, c("legendre", "chebyshev"))
    for (ref in proof$references) {
      expect_true(all(abs(ref$value[1:2] - r[2:3]) + ref$error[1:2] <= proof$tolerance))
    }
    expect_identical(.dpprior_validate_object(unserialize(serialize(fit, NULL))), fit)
  }
})

test_that("a profile wrapper records the requested scope without a GL success claim", {
  skip_on_cran()
  fit <- DPprior_fit(20L, 5, M = 80L)
  higher <- DPprior_fit(20L, 5, M = 160L)
  expect_identical(fit$method, "A2-MN+profile")
  expect_identical(higher$method, "A2-MN")
  expect_identical(fit$target$K$implied$variance, 10)
  expect_identical(fit$computation$resources$wrapper$contract,
                   "canonical_dpprior.result/2_profile")
  expect_identical(fit$diagnostics$authority$M_selected, 80L)
  expect_true(fit$verified && fit$usable)
  expect_identical(fit$verification$method, "profile_with_independent_integrals")
  expect_null(fit$verification$selected_snapshot)
  expect_identical(DPprior_a2_newton(50, 3, 10)$method, "A2-MN")
  k <- DPprior_fit(50, 5, confidence = "low", check_diagnostics = FALSE)
  expect_identical(k$schema$version, 2L)
  expect_false(k$computation$resources$wrapper$check_diagnostics)
  expect_false("diagnostics" %in% names(k))
  expect_true(k$usable && k$verified)
  expect_identical(k$target$K$implied$variance, 20)
  expect_identical(.dpprior_validate_object(k), k)
  no <- DPprior_a2_newton(50, 5, 90, use_fallback = FALSE)
  expect_false(no$usable)
  expect_identical(no$schema$version, 1L)
})

test_that("profile replay rejects changed requests, methods, estimates and evidence", {
  skip_on_cran()
  fit <- DPprior_fit(50, 5, 90, method = "A2-MN")
  check <- function(x) expect_error(.dpprior_validate_object(x), class = "dpprior_schema_error")
  x <- fit
  x$verification$profile$references$legendre$value[1] <- 0
  check(x)
  x <- fit
  x$verification$profile$references$chebyshev <- NULL
  check(x)
  x <- fit
  x$inverse$request$M_verify <- x$inverse$request$M
  check(x)
  x <- fit
  x$inverse$request$mu_K <- 6
  check(x)
  x <- fit
  x$inverse$trigger <- "not_a_solver_status"
  check(x)
  x <- fit
  x$parameters$a <- 99
  check(x)
  x <- fit
  x$computation$resources$wrapper$contract <- "canonical_dpprior.result/1_passthrough"
  check(x)
  x <- fit
  x$computation$resources$wrapper$check_diagnostics <- FALSE
  check(x)
  x <- fit
  x$diagnostics <- NULL
  check(x)
  x <- fit
  x$method <- "A2-MN"
  check(x)
  x <- fit
  x$schema$version <- 1L
  check(x)
  x <- fit
  x[[length(x) + 1L]] <- TRUE
  names(x)[length(x)] <- "verified"
  check(x)
})
