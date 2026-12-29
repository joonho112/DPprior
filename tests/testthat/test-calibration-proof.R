test_that("the first mass and rare variance agree with the two-site identity", {
  # E[(1+alpha)^(-1)] = b exp(b) E1(b) for shape 1, evaluated at
  # 110 decimal digits. K_2 - 1 is Bernoulli even after marginalizing.
  for (pair in list(c(1e-12, 2.705380545105507e-11), c(1e-100, 2.2968129363450304e-98))) {
    b <- pair[1L]
    truth <- pair[2L]
    for (M in c(80L, 160L)) {
      k <- exact_K_moments(2, 1, b, M = M, M_verify = 2L*M, strict = TRUE)
      p <- pmf_K_marginal(2, 1, b, compute_log_stirling(2), M, 2L*M, strict = TRUE)
      expect_lt(abs(p[2L]/truth - 1), 1e-9)
      expect_lt(abs(mean_w1(1, b, M = M)/truth - 1), 1e-9)
      expect_lt(abs(k$var/(truth * (1 - truth)) - 1), 1e-9)
      expect_identical(k$var, k$decomposition$within_alpha + k$decomposition$between_alpha)
      expect_identical(k$quadrature$engine, "log-gamma-legendre")
    }
  }
})

test_that("strict public log masses retain both tails when probabilities round to zero", {
  skip_on_cran()
  # Independent quadrature centered on the mode of each tilted density.
  for (z in list(c(100, 100, 1e-4, 1, -912.6261641747097),
                 c(500, 1, 1e4, 500, -4596.297265195821))) {
    J <- z[1L]
    lp <- log_pmf_K_marginal(J, z[2L], z[3L], compute_log_stirling(J),
                              M = 80L, M_verify = 160L, strict = TRUE)
    expect_lt(abs(lp[1L + z[4L]] - z[5L]), 1e-8)
    expect_identical(exp(lp[1L + z[4L]]), 0)
    expect_identical(attr(lp, "marginal_metadata")$engine, "log-gamma-legendre")
  }
  k <- exact_K_moments(100, 100, 1e-4, M = 80L, M_verify = 160L, strict = TRUE)
  expect_identical(k$quadrature$engine, "log-gamma-legendre")
  proof <- k$quadrature$audit$independent
  ok <- function(x) .dp_count_reference_ok(x, "legendre", 100, 100, 1e-4)
  expect_true(ok(proof))
  for (name in c("log_error", "log_grid_error", "log_p1_error", "tail_certificate")) {
    x <- proof
    x[[name]] <- NULL
    expect_false(ok(x))
  }
  x <- proof
  x$tail_certificate$upper <- .01
  expect_false(ok(x))
})

test_that("near-endpoint targets do not accept a large relative error in variance", {
  skip_on_cran()
  cases <- list(c(5e-7, 2000), c(1e-6, 3000), c(1e-6, 5000))
  for (params in .comparison_cases(cases, 1L)) {
    v <- exact_K_moments(500, params[1L], params[2L], M = 80L, M_verify = 160L, strict = TRUE)
    fit <- DPprior_a2_newton(500, v$mean, v$var)
    expect_true(fit$verified && fit$usable)
    expect_lt(abs(fit$achieved$K$variance/v$var - 1), 1e-7)
  }
  expect_error(DPprior_a2_newton(500, 1 + 1e-12, 5e-12),
               class = "dpprior_numerical_limit_error")
  expect_error(DPprior_a2_newton(500, 1 + 1e-12, 2e-13), class = "dpprior_infeasible_error")
  expect_error(DPprior_a2_newton(50, 5, 10, a0 = 1e-15, b0 = 1),
               class = "dpprior_initialization_error")
})

test_that("recovery rejects coordinated changes to trigger and earlier attempts", {
  skip_on_cran()
  fit <- DPprior_fit(50L, 5, 3.2225)
  expect_identical(.dpprior_validate_object(fit), fit)
  x <- fit
  x$inverse$trigger <- x$computation$fallback$reason_code <- "independent_quadrature_disagreement"
  expect_error(.dpprior_validate_object(x), class = "dpprior_schema_error")
  x <- fit
  x$inverse$previous[[1L]]$iterations <- 999L
  x$inverse$previous[[1L]]$reason <- "invented"
  x$computation$attempts <- x$inverse$previous
  expect_error(.dpprior_validate_object(x), class = "dpprior_schema_error")
  x <- DPprior_a2_newton(50, 5, 10, tol_F = 1, a0 = 1, b0 = 1)
  expect_identical(x$inverse$original[c("tol_F", "a0", "b0")],
                   list(tol_F = 1, a0 = 1, b0 = 1))
  expect_identical(x$inverse$request$tol_F, 1e-8)
  x <- DPprior_a2_newton(50L, 5, 10, tol_step = 1e-8)
  expect_identical(x$computation$resources$calibration_request$tol_step, 1e-8)
  expect_identical(x$tolerances$step, 1e-10)
})

test_that("replaced first masses remain attached to the GL moment snapshots", {
  skip_on_cran()
  for (fit in list(DPprior_fit(50, 5, 16), DPprior_a2_newton(50, 5, 16.5),
                   DPprior_a2_newton(50, 5, 17, use_fallback = FALSE),
                   DPprior_a2_newton(100, 4.592246877638229, 19.79529937679276))) {
    expect_identical(fit$schema$version, 2L)
    expect_identical(fit$integration$quantity, "first_mass")
    expect_identical(fit$integration$moments, "gauss-laguerre")
    expect_identical(fit$integration$selected, "log-gamma-legendre")
    expect_identical(fit$integration$verifier, "log-gamma-chebyshev")
    expect_identical(fit$integration$log_value, fit$integration$references$legendre$log_p1)
    expect_identical(.dpprior_validate_object(unserialize(serialize(fit, NULL))), fit)
    for (field in c("references", "attempts", "reason", "log_value")) {
      bad <- fit
      bad$integration[[field]] <- NULL
      expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
    }
    expect_error(.dpprior_validate_object(.dp_integration_view(fit)), class = "dpprior_schema_error")
  }
  expect_identical(DPprior_a2_newton(50, 5, 17, M = 160L)$schema$version, 1L)
})

test_that("KL snapshots, optimizer ledger and independent integral are bound together", {
  skip_on_cran()
  gen <- c(.318588035521155, .0551473079505973)
  p <- pmf_K_marginal(20, gen[1L], gen[2L], compute_log_stirling(20),
                      80L, 160L, strict = TRUE)
  x <- DPprior_fit(20, target_pmf = p[-1L], method = "A2-KL")
  expect_true(x$verified && x$usable)
  expect_identical(x$achieved$K$source, "log-gamma-legendre")
  expect_identical(x$verification$verifier_snapshot$source, "log-gamma-chebyshev")
  expect_identical(x$integration$quantity, "distribution")
  expect_false(any(grepl("cache_hit", names(unlist(x$integration)))))
  bad <- x
  bad$integration$selected_log_pmf[1L] <- -1
  expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
  bad <- x
  bad$verification$verifier_snapshot$source <- "independent_verifier"
  expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
  expect_error(.dpprior_validate_object(.dp_integration_view(x)), class = "dpprior_schema_error")
})
