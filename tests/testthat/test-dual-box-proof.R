test_that("a box restriction cannot turn a count error into a completed calculation", {
  skip_on_cran()
  parent <- DPprior_fit(50L, 5, 10)
  bounds <- c(-2.7, 1)
  soft <- function(order, allow = FALSE)
    DPprior_dual_soft(parent,
      list(metric = "wsb_tail", threshold = .5, relation = "target", value = .90),
      lambda = .01, log_bounds = bounds, M_fit = order, allow_approximate = allow)
  hard <- function(order, allow = FALSE)
    DPprior_dual_hard(parent,
      list(metric = "wsb_tail", threshold = .5, relation = ">=", bound = .89),
      log_bounds = bounds, M = order, allow_approximate = allow)
  # Compare both optimizers in the full run. The soft fit exercises both
  # quadrature orders and both treatments of an approximate result here.
  for (fun in .comparison_cases(list(soft, hard), 1L)) {
    # At 80 nodes the count check fails and the search is repeated.
    recovered <- fun(80L)
    expect_identical(as.data.frame(recovered)$scope, "boundary_review")
    expect_true(recovered$origin$independent_K$passed)
    expect_identical(recovered$computation$resources$K_integration$reason,
                     "independent_count_disagreement")

    # The check itself must still block the first result.
    blocked <- function(expr) testthat::with_mocked_bindings(
      expr, .dp_dual_retry_reason = function(result) NULL, .package = "DPprior"
    )
    problem <- tryCatch(blocked(fun(80L)), error = identity)
    expect_s3_class(problem, if (identical(fun, soft)) "dpprior_dual_soft_approximation_error"
                    else "dpprior_dual_approximation_error")
    for (fit in list(problem$result, blocked(fun(80L, TRUE)))) {
      state <- as.data.frame(fit)
      expect_identical(fit$status, "approximate")
      expect_identical(state$scope, "blocked")
      expect_false(state$complete || fit$verified || fit$usable || fit$verification$passed)
      expect_identical(fit$verification$reason, "independent_count_disagreement")
      expect_identical(fit$origin$independent_K$passed, FALSE)
      expect_identical(fit$computation$termination$boundary_reason,
                       "declared_log_parameter_boundary")
      for (text in list(capture.output(print(fit)), capture.output(summary(fit)))) {
        expect_true(all(c("Scope: blocked; complete: no",
                          "Recorded calculation: boundary; usable: yes; verified: yes",
                          "The recorded flags precede the independent K check.",
                          "Search boundary: declared_log_parameter_boundary.") %in% text))
        expect_true(any(grepl(fit$verification$reason, text, fixed = TRUE)))
      }
    }
    # Higher orders verify the calculation. The box still limits its use.
    fit <- unserialize(serialize(fun(160L), NULL))
    state <- as.data.frame(fit)
    expect_identical(state$scope, "boundary_review")
    expect_true(state$complete && fit$verification$passed && fit$origin$independent_K$passed)
    expect_false(fit$usable || fit$verified)
    expect_false(any(grepl("verification failed", capture.output(print(fit)), fixed = TRUE)))
    fit$origin$independent_K <- NULL
    expect_error(as.data.frame(fit), class = "dpprior_schema_error")
  }
})
