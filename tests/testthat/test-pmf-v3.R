test_that("verified PMFs and quantiles recover missing lower-tail mass", {
  skip_on_cran()
  # Independent mixture of conditional Bernoulli sums. Values include
  # heavy Gamma tails where both Laguerre orders miss the same region.
  cases <- data.frame(
    a = c(1, .037, .01, .445, .01, 1, 1),
    b = c(1, .037, 1e-4, .003, 1e-18, 1e-12, 1e-14),
    p1 = c(.168208974572602, .833580075866820, .897391231905843,
           .036911552840577, .650102611338921, 2.04001736547e-13, 2.04001736547e-15),
    q = c(8L, 1L, 1L, 86L, 100L, 100L, 100L)
  )
  logS <- compute_log_stirling(100)
  for (i in seq_len(nrow(cases))) {
    row <- cases[i, ]
    result <- summary_K_marginal(100, row$a, row$b, logS, probs = .83,
                                 M = 80L, M_verify = 160L, strict = TRUE)
    m <- result$metadata
    v <- m$verification
    expect_identical(m$status, "converged")
    expect_true(v$passed && v$direct_passed && v$represented_passed)
    expect_true(v$moment_consistency$passed && v$l1_passed && v$tv_passed)
    expect_lte(v$tv + v$tv_error, 1e-6)
    expect_lte(v$P1_difference + v$uncertainty[[3L]], 1e-8)
    expect_identical(result$pmf[[1L]], 0)
    expect_lte(abs(result$pmf[[2L]] - row$p1), min(1e-8, row$p1 * 1e-7))
    expect_identical(result$quantiles[[1L]], row$q)
    expect_true(m$discrete_verification$quantile$reference_resolved)
    expect_identical(m$orders$used, 160L)
    if (i == 1L) {
      expect_identical(m$reason, "higher_order_agreement")
      expect_true(v$attempts$selected_vs_legendre$passed)
      expect_true(v$attempts$verification_vs_legendre$passed)
    } else {
      expect_identical(m$engine, "log-gamma-legendre")
      expect_identical(v$attempts$original_reason, "first_mass_lower_bound")
      expect_true(v$attempts$fallback$passed)
      expect_identical(v$attempts$chebyshev$engine, "chebyshev")
    }
  }
})


test_that("linear agreement alone cannot certify a PMF", {
  # With a rare event, both orders can meet the absolute linear budget
  # while their log probabilities and relative variances disagree.
  x <- pmf_K_marginal(2, 1, 1e-10, compute_log_stirling(2),
                      M_verify = 160L, strict = TRUE)
  m <- attr(x, "marginal_metadata")
  a <- m$verification$attempts
  raw <- a$gauss_laguerre$comparison
  expect_true(raw$l1_passed && raw$P1_passed && raw$tv_passed)
  expect_false(raw$log_mass_passed)
  expect_false(raw$small_variance_passed)
  expect_false(raw$passed)
  expect_identical(raw$reason, "log_mass_or_variance_disagreement")
  expect_false(a$selected_vs_legendre$passed)
  expect_false(a$verification_vs_legendre$passed)
  expect_true(a$fallback$passed)
  expect_true(a$fallback$log_mass_passed && a$fallback$small_variance_passed)
  expect_lt(abs(x[[2L]] - 2.244863526738378e-9), 1e-18)
  expect_identical(m$reason, "alternative_independently_verified")
})

test_that("a strict log PMF verifies rare events at either end of the support", {
  skip_on_cran()
  for (r in list(c(100, 100, 1e-4, 1, -912.6261641747097),
                 c(500, 1, 1e4, 500, -4596.297265195821))) {
    J <- as.integer(r[1L])
    x <- log_pmf_K_marginal(J, r[2L], r[3L], compute_log_stirling(J),
                            M = 80L, M_verify = 160L, strict = TRUE)
    v <- attr(x, "marginal_metadata")$verification
    expect_true(v$performed && v$passed)
    expect_lt(abs(x[r[4L]+1L] - r[5L]), 1e-8)
    expect_identical(exp(x[[r[4L]+1L]]), 0)
    expect_true(v$attempts$fallback$log_mass_passed)
    for (name in c("legendre", "chebyshev")) {
      evidence <- v$attempts[[name]]
      expect_length(evidence$log_error, J)
      expect_true(all(evidence$log_error > 0 & evidence$log_error <= 1e-8))
    }
  }
})


test_that("a missing GL rule can be replaced only by two independent integrations", {
  x <- pmf_K_marginal(2, .01, 1e-310, compute_log_stirling(2),
                      M_verify = 160L, strict = TRUE)
  m <- attr(x, "marginal_metadata")
  expect_identical(m$verification$attempts$original_reason, "quadrature_unavailable")
  expect_true(m$verification$attempts$fallback$passed)
  expect_lt(abs(x[[2L]] - .00079899251394932255), 1e-12)
})


test_that("unverified quadrature warns for clear violations and skips independent integration", {
  testthat::local_mocked_bindings(
    .dp_integrate_gamma = function(...) stop("trial evaluation invoked verification"),
    .package = "DPprior"
  )
  logS <- compute_log_stirling(100)
  expect_warning(x <- quantile_K_marginal(.83, 100, .037, .037, logS),
                 class = "dpprior_marginal_warning")
  m <- attr(x, "marginal_metadata")
  expect_identical(m$reason, "first_mass_lower_bound")
  expect_false(m$verification$performed)
  expect_identical(m$status, "approximate")
  expect_identical(x[[1L]], 2L)
  expect_silent(pmf_K_marginal(100, 1, 1, logS))
  err <- tryCatch(pmf_K_marginal(100, 1, 1, logS, M = 257L, strict = TRUE),
                  error = identity)
  expect_s3_class(err, "dpprior_marginal_verification_error")
  expect_identical(err$code, "verification_unavailable")
})


test_that("same-order integrity and raw normalization cannot be bypassed by fallback", {
  s <- compute_log_stirling(20)
  s[21, 5] <- s[21, 5] + .1
  error <- tryCatch(pmf_K_marginal(20, .037, .037, s, M_verify = 160L,
                                   strict = TRUE), error = identity)
  expect_s3_class(error, "dpprior_marginal_convergence_error")
  expect_identical(error$code, "stirling_table_mismatch")
  testthat::local_mocked_bindings(
    log_pmf_K_given_alpha = function(J, ...) c(-Inf, rep(log(.5 / J), J)),
    .package = "DPprior"
  )
  err <- tryCatch(pmf_K_marginal(20, 1, 1, compute_log_stirling(20), M_verify = 160L),
                  error = identity)
  expect_s3_class(err, "dpprior_marginal_pmf_error")
  expect_identical(err$code, "invalid_conditional_mass")
})


test_that("missing or imprecise alternative evidence prevents verification", {
  integrate <- .dp_integrate_gamma
  defect <- "omission"
  testthat::local_mocked_bindings(
    .dp_integrate_gamma = function(J, a, b, what, engine) {
      x <- integrate(J, a, b, what, engine)
      if (engine == "chebyshev") {
        if (defect == "omission") x$omitted_mass <- NULL
        if (defect == "self") x$engine <- "legendre"
        if (defect == "cost") x$nodes[[2]] <- 65537L
        if (defect == "uncertainty") x$tv_error <- 1e-7
        if (defect == "error") x$error[[1L]] <- Inf
      }
      x
    }, .package = "DPprior"
  )
  logS <- compute_log_stirling(20)
  for (defect in c("omission", "self", "cost", "uncertainty", "error")) {
    expect_error(
      pmf_K_marginal(20, .01, 1e-18, logS, M_verify = 160L, strict = TRUE),
      class = "dpprior_marginal_convergence_error"
    )
  }
})


test_that("a CDF boundary within integration uncertainty cannot certify a quantile", {
  logS <- compute_log_stirling(2)
  # Both orders give the same integer answer just below P(K=1), but the
  # remaining error of the independent integral straddles that probability.
  p <- .596347362323194 - 3e-15
  expect_warning(
    q <- quantile_K_marginal(p, 2, 1, 1, logS, M_verify = 160L),
    class = "dpprior_marginal_warning"
  )
  m <- attr(q, "marginal_metadata")
  expect_identical(m$status, "approximate")
  expect_false(m$discrete_verification$quantile$reference_resolved)
  expect_false(m$verification$passed)
  expect_error(quantile_K_marginal(p, 2, 1, 1, logS, M_verify = 160L, strict = TRUE),
               class = "dpprior_marginal_convergence_error")
})

test_that("PMF order records preserve the 512 ceiling and the unverified request", {
  s <- compute_log_stirling(10)
  x <- pmf_K_marginal(10, 1, 1, s, M = 256L, M_verify = 512L, strict = TRUE)
  orders <- attr(x, "marginal_metadata")$orders
  expect_identical(orders$selected, 256L)
  expect_identical(orders$required, 512L)
  expect_identical(orders$used, 512L)
  expect_warning(y <- pmf_K_marginal(10, 1, 1, s, M = 257L),
                 class = "dpprior_marginal_warning")
  metadata <- attr(y, "marginal_metadata")
  expect_identical(metadata$reason, "verification_unavailable")
  expect_identical(metadata$orders$selected, 257L)
  expect_identical(metadata$orders$required, 514L)
  expect_identical(metadata$orders$used, NA_integer_)
  expect_false(metadata$verification$performed)
})


test_that("both independent PMF engines reject corrupt or incomplete error records", {
  skip_on_cran()
  integrate <- .dp_integrate_gamma
  s <- compute_log_stirling(10)
  corrupt <- list(
    duplicate = function(x) c(x, list(error = x$error)),
    reversed = function(x) { x$error <- rev(x$error); x },
    absent = function(x) { x$grid_error <- NULL; x },
    understated = function(x) { x$error <- x$error / 2; x },
    variance = function(x) { x$within_alpha <- x$within_alpha + 1; x },
    missing_tilt = function(x) { x$tail_certificate$upper <- NULL; x },
    invalid_tilt = function(x) { x$tail_certificate$lower <- -1; x },
    missing_log_grid = function(x) { x$log_grid_error <- NULL; x },
    partial_log_tail = function(x) {
      names(x)[names(x) == "log_tail_error"] <- "log_tail_error_hint"
      x
    },
    bad_last_log = function(x) { x$log_error[length(x$log_error)] <- 0; x },
    log_first = function(x) { x$log_p1_error <- 0; x },
    log_length = function(x) { x$log_error <- x$log_error[-1L]; x },
    partial = function(x) {
      names(x)[names(x) == "tv_error"] <- "tv_error_extra"
      x
    },
    tv_grid = function(x) { x$tv_grid_error <- NULL; x },
    tv_rounding = function(x) { x$tv_rounding_error <- 0; x },
    tv_normalization = function(x) { x$tv_normalization_error <- 1e-4; x },
    tv_total = function(x) { x$tv_error <- x$tv_error / 2; x }
  )
  testthat::local_mocked_bindings(
    .dp_integrate_gamma = function(J, a, b, what, engine) {
      x <- integrate(J, a, b, what, engine)
      if (engine == target) corrupt[[defect]](x) else x
    }, .package = "DPprior"
  )
  for (target in c("legendre", "chebyshev")) {
    # Exercise the ordinary verifier on a regular case and the second
    # independent integration on one with unresolved lower-tail mass.
    a <- if (target == "legendre") 1 else .01
    b <- if (target == "legendre") 1 else 1e-18
    for (defect in names(corrupt)) {
      err <- tryCatch(pmf_K_marginal(10, a, b, s, M_verify = 160L, strict = TRUE),
                      error = identity)
      expect_true(inherits(err, "dpprior_marginal_convergence_error"),
                  info = paste(target, defect))
      if (inherits(err, "error")) {
        expect_identical(err$value[[target]]$reason, "invalid_integration_evidence")
      }
    }
  }
})
