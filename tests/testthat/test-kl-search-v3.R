test_that("A2-KL recovers induced diffuse PMFs from validated profile starts", {
  skip_on_cran()
  # P(1), P(J) come from the partial fractions of the conditional PMF
  # integrated using the upper incomplete Gamma function at 90 and 125 digits.
  cases <- list(
    c(50, .0526332876098629, .00904987014282543, .72280681471922485, 8.536659900310883e-5),
    c(50, .0037740625857248977, .00012637090391940121, .96137084353686942, .004391881205588748),
    c(20, .318588035521155, .0551473079505973, .2704279828406855, .0011732340877913791)
  )
  for (x in .comparison_cases(cases, 3L)) {
    J <- as.integer(x[1L])
    target <- pmf_K_marginal(J, x[2L], x[3L], compute_log_stirling(J),
                             M = 80L, M_verify = 160L, strict = TRUE)[-1L]
    expect_lt(max(abs(target[c(1L, J)] - x[4:5])), 1e-12)
    fit <- DPprior_a2_kl(J, target, method = "pmf", M = 80L)
    expect_identical(fit$status, "converged")
    expect_true(fit$verified && fit$usable)
    expect_identical(fit$schema$version, 2L)
    expect_identical(fit$integration$selected, "log-gamma-legendre")
    expect_identical(fit$integration$verifier, "log-gamma-chebyshev")
    expect_identical(fit$computation$resources$initialization_method, "A2-MN+profile")
    expect_identical(fit$computation$attempts[[1L]]$control$max_iter, 20L)
    expect_false(identical(fit$computation$resources$selected_source_candidate, "initialization"))
    expect_lt(max(abs(log(c(fit$a, fit$b) / x[2:3]))), 1e-6)
    expect_lt(.a2_kl_compute_kl(target, fit$achieved$K$pmf), 1e-12)
    expect_lt(sum(abs(target - fit$achieved$K$pmf)), 1e-8)
    expect_true(.dpprior_validate_object(fit, collect = TRUE)$valid)
  }
})

test_that("a profile initializer must have complete, validated evidence", {
  init <- DPprior_a2_newton(50L, 5, 90, M = 80L)
  expect_identical(init$schema$version, 2L)
  expect_true(.a2_kl_initializer_evidence(init)$verified_success)
  for (key in c("usable", "verified")) {
    bad <- init
    bad[[key]] <- FALSE
    expect_null(.a2_kl_initializer_evidence(bad))
  }
  bad <- init
  bad$parameters$a <- bad$parameters$a * 2
  expect_null(.a2_kl_initializer_evidence(bad))
  bad <- init
  bad$verification$profile <- NULL
  expect_null(.a2_kl_initializer_evidence(bad))
})

test_that("the KL search and final check request the same higher order", {
  skip_on_cran()
  f <- .a2_kl_induced_log_pmf
  calls <- integer()
  testthat::local_mocked_bindings(
    .a2_kl_induced_log_pmf = function(J, a, b, logS, M, M_verify = NULL, ...) {
      calls <<- c(calls, if (is.null(M_verify)) NA_integer_ else M_verify)
      f(J, a, b, logS, M, M_verify, ...)
    },
    .package = "DPprior"
  )
  target <- pmf_K_marginal(50L, 1, 1, compute_log_stirling(50L),
                           M = 80L, M_verify = 180L, strict = TRUE)[-1L]
  fit <- DPprior_a2_kl(50L, target, method = "pmf", M = 80L, M_verify = 180L)
  expect_identical(fit$status, "converged")
  expect_gt(length(calls), 3L)
  expect_true(all(calls == 180L))
})
