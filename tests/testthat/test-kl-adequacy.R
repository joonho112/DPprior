test_that("stable PMFs can fail distribution adequacy without changing the target", {
  skip_on_cran()
  interval <- function(type) {
    DPprior_target_K(100L, mu_K = 6.5, K_interval = list(
      lower = 3L, upper = 10L, type = type, coverage = .8, family = "maxent"
    ))
  }
  targets <- list(DPprior_target_K(50L, target_pmf = rep(.02, 50L)),
                  interval("central_mass"), interval("equal_tail"))
  for (target in .comparison_cases(targets, 1L)) {
    # The wrapper must preserve both the rejection and its independent
    # evidence. A failed request cannot silently become a moment fit.
    err <- tryCatch(DPprior_fit(target$J, target_K = target), error = identity)
    expect_s3_class(err, "dpprior_calibration_unusable")
    expect_identical(err$code, "calibration_unusable")
    fit <- err$result
    expect_s3_class(fit, "DPprior_fit")
    expect_identical(fit$target$K, target)
    expect_identical(fit$mode, "a2_kl")
    expect_identical(fit$status, "approximate")
    expect_false(fit$usable)
    expect_false(fit$verified)
    v <- fit$verification
    expect_true(v$performed)
    expect_false(v$passed)
    expect_true(v$components$order_stability$passed)
    expect_false(v$components$pmf_adequacy$passed)
    p <- target$pmf
    selected <- v$selected_snapshot$achieved$K$pmf
    refined <- v$verifier_snapshot$achieved$K$pmf
    expect_identical(fit$achieved$K$pmf, selected)
    expect_lte(sum(abs(selected - refined)), 1e-10 + 1e-8)
    for (q in list(selected, refined)) {
      expect_length(q, length(p))
      expect_gt(sum(p * (log(p) - log(q))), .015)
      expect_gt(sum(abs(p - q)), .11)
    }
    restored <- unserialize(serialize(fit, NULL))
    expect_true(.dpprior_validate_object(restored, collect = TRUE)$valid)
    restored$verification$components$pmf_adequacy$passed <- TRUE
    expect_error(.dpprior_validate_object(restored), class = "dpprior_schema_error")
  }
  conflict <- tryCatch(DPprior_fit(100L, target_K = targets[[2L]], method = "A2-MN"),
                       error = identity)
  expect_s3_class(conflict, "dpprior_target_method_conflict")
  expect_identical(conflict$result, targets[[2L]])
  expect_false(inherits(conflict$result, "DPprior_fit"))
})

test_that("a verified induced PMF still passes both KL checks", {
  skip_on_cran()
  p <- pmf_K_marginal(50L, 1.5, 1, compute_log_stirling(50L),
                      M = 160L, M_verify = 320L, strict = TRUE)
  expect_identical(p[[1L]], 0)
  target <- p[-1L]
  fit <- DPprior_fit(50L, target_pmf = target, check_diagnostics = FALSE)
  expect_identical(fit$target$K$pmf, target)
  expect_identical(fit$mode, "a2_kl")
  expect_true(fit$verification$components$order_stability$passed)
  expect_true(fit$verification$components$pmf_adequacy$passed)
  expect_true(fit$verified)
  expect_true(fit$usable)
})
