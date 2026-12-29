test_that("a tied mode is reported as the smallest count and marked", {
  skip_on_cran()
  # With J = 3 and a mean of 2, counts 1 and 3 have the same probability.
  fit <- DPprior_fit(3, 2, 0.8)
  a <- fit$parameters$a
  b <- fit$parameters$b
  expect_true(fit$diagnostics$K$verified)
  d <- DPprior_diagnostics(fit)
  s <- summary(d)
  expect_true(s$verified && s$usable)
  expect_identical(s$Mode_K_J, 1L)
  expect_true(s$Mode_K_J_tied)
  expect_true(any(grepl("mode 1 (tied with 3)", capture.output(print(d)), fixed = TRUE)))

  expect_identical(.dpprior_compute_summary(fit = fit)$K$mode, 1L)
  near <- DPprior_fit(3, 2 + 5e-11, 0.8)
  expect_identical(summary(DPprior_diagnostics(near))$Mode_K_J, 3L)
  expect_identical(.dpprior_compute_summary(fit = near)$K$mode, 3L)

  S <- compute_log_stirling(3)
  k <- mode_K_marginal(3, a, b, S, M_verify = 160L, strict = TRUE)
  expect_identical(as.vector(k), 1L)
  expect_identical(attr(k, "marginal_metadata")$discrete_verification$mode$tied, c(1L, 3L))
  x <- summary_K_marginal(3, a, b, S, M_verify = 160L, strict = TRUE)
  expect_identical(x$mode, 1L)
  expect_identical(x$metadata$discrete_verification$mode$tied, c(1L, 3L))

  # The record cannot be edited, and an ordinary mode carries no mark.
  y <- d
  y$computation$resources$diagnostic_evidence$K$discrete$mode_tied <- NULL
  expect_error(summary(y), class = "dpprior_schema_error")
  z <- summary(DPprior_diagnostics(DPprior_fit(3, 2, 0.5)))
  expect_identical(z$Mode_K_J, 2L)
  expect_false(z$Mode_K_J_tied)
})

test_that("only probabilities equal within a small error count as tied", {
  audit <- function(p, error, selected, verification = selected, ...) {
    .marginal_record_discrete_verification(
      list(status = "converged", verification = list(passed = TRUE)), "mode",
      selected, verification, reference = list(pmf = p, error = error), ...
    )$discrete_verification$mode
  }
  equal <- c(0, 0.4, 0.2, 0.4)
  x <- audit(equal, 1e-13, 3L, 1L)
  expect_true(x$passed && x$reference_resolved)
  expect_identical(x[c("selected", "verification", "tied")],
                   list(selected = 1L, verification = 1L, tied = c(1L, 3L)))
  # A selected count outside the tie is still an error.
  expect_false(audit(equal, 1e-13, 2L)$passed)
  # A gap above the error is an ordinary mode.
  x <- audit(c(0, 0.4, 0.2 - 1e-12, 0.4 + 1e-12), 1e-13, 3L)
  expect_true(x$passed)
  expect_null(x$tied)
  # A large error cannot turn different probabilities into a tie.
  expect_false(audit(c(0, 0.4, 0.2 - 1e-7, 0.4 + 1e-7), 1e-6, 3L)$passed)
  # Results of 3.0.0 left the tie undecided.
  x <- audit(equal, 1e-13, 1L, ties = FALSE)
  expect_false(x$passed || x$reference_resolved)
  expect_null(x$tied)
})

test_that("a tie that the calculation cannot resolve still stops", {
  testthat::local_mocked_bindings(.MODE_TIE_MAX_ERROR = 0, .package = "DPprior")
  S <- compute_log_stirling(2L)
  expect_error(mode_K_marginal(2L, 2, 1.5596113972117658, S, 80L, 160L, strict = TRUE),
               class = "dpprior_marginal_convergence_error")
})
