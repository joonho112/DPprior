test_that("soft, hard, and grid targets reject incompatible fields", {
  fit <- DPprior_a2_newton(20L, 4, 8)
  spec <- list(metric = "wsb_tail", threshold = 0.5)
  wrong_hard <- c(spec, list(relation = "<=", value = 0.3))
  wrong_soft <- c(spec, list(relation = "target", bound = 0.3))
  for (err in list(
    tryCatch(DPprior_dual_hard(fit, wrong_hard), error = identity),
    tryCatch(DPprior_dual_soft(fit, wrong_soft, 1), error = identity),
    tryCatch(compute_tradeoff_curve(20L, list(mu_K = 4, var_K = 8),
                                    target = wrong_soft, lambda_seq = 1),
             error = identity)
  )) {
    expect_s3_class(err, "dpprior_dual_control_error")
    expect_identical(err$code, "unknown_component")
    expect_null(err$result)
  }
})

test_that("grid positions retain target identity and reject legacy losses", {
  skip_on_cran()
  k <- list(mu_K = 4, var_K = 8)
  old <- list(prob = list(threshold = 0.5, value = 0.3))
  target <- list(metric = "wsb_tail", threshold = 0.5,
                 relation = "target", value = 0.3)
  x <- compute_tradeoff_curve(20L, k, old, 1, 100L, 80L, FALSE, NULL,
                              NULL, 160L, .LOG_BOUNDS_DEFAULT, list(), TRUE)
  y <- compute_tradeoff_curve(20L, k, NULL, 1, 100L, 80L, FALSE, NULL,
                              target, 160L)
  z <- compute_tradeoff_curve(20L, k, lambda_seq = 1, M = 80L,
                              target = target, M_verify = 160L)
  expect_identical(nrow(x), 1L)
  expect_true(x$verified && x$usable)
  for (field in c("point_id", "lambda", "metric", "relation", "target_value",
                  "a", "b", "total_loss", "status", "usable", "verified")) {
    expect_length(x[[field]], 1L)
    expect_identical(x[[field]], y[[field]])
    expect_identical(x[[field]], z[[field]])
  }
  both <- tryCatch(compute_tradeoff_curve(20L, k, old, target = target),
                   error = identity)
  expect_s3_class(both, "dpprior_dual_soft_invalid_input")
  expect_identical(both$code, "dual_soft_conflicting_target")
  for (loss in c("relative", "adaptive", "absolute")) {
    err <- tryCatch(compute_tradeoff_curve(20L, k, old, 1, 100L, 80L,
                                           FALSE, loss), error = identity)
    expect_s3_class(err, "dpprior_dual_soft_invalid_input")
    expect_identical(err$code, "dual_soft_legacy_loss_type")
    expect_identical(err$argument, "loss_type")
  }
})

test_that("conditional and marginal functions explain a missing Stirling table", {
  functions <- list(log_pmf_K_given_alpha, pmf_K_given_alpha, mode_K_given_alpha,
                    cdf_K_given_alpha, quantile_K_given_alpha, pmf_K_marginal,
                    cdf_K_marginal, mode_K_marginal, quantile_K_marginal,
                    summary_K_marginal)
  logS <- compute_log_stirling(20L)
  # Compare full objects (including node-rule metadata) on the same cache state.
  invisible(pmf_K_marginal(20L, 2, 1, logS))
  for (f in functions) {
    fields <- names(formals(f))
    args <- if ("alpha" %in% fields) list(J = 20L, alpha = 2) else
      list(J = 20L, a = 2, b = 1)
    if ("p" %in% fields) args <- c(list(p = 0.5), args)
    err <- tryCatch(do.call(f, args), error = identity)
    expect_s3_class(err, "dpprior_missing_error")
    expect_s3_class(err, "dpprior_stirling_table_error")
    expect_identical(err$code, "missing_logS")
    expect_identical(err$argument, "logS")
    expect_identical(err$expected, "compute_log_stirling(J)")
    args$logS <- logS
    named <- do.call(f, args)
    expect_gt(length(named), 0L)
    expect_identical(named, do.call(f, unname(args)))
  }
  for (x in list(pmf_K_given_alpha(20L, 2, logS), pmf_K_marginal(20L, 2, 1, logS))) {
    expect_length(x, 21L)
    expect_equal(x[[1L]], 0)
    expect_equal(sum(x), 1, tolerance = 1e-12)
  }
  bad <- tryCatch(pmf_K_marginal(20L, 2, 1, NULL), error = identity)
  expect_s3_class(bad, "dpprior_stirling_table_error")
  expect_identical(bad$code, "type")
})
