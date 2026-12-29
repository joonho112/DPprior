# The injected limit affects the independent diagnostic PMF only. Numerical
# calibration, verification tolerances and the validator are not mocked.
.request_budget <- function(orders, env = parent.frame()) {
  integrate <- .dp_integrate_gamma
  gated <- function(J, a, b, what = "moments", engine = "legendre") {
    if (identical(what, "pmf")) {
      for (frame in rev(sys.frames())) {
        if (all(c("M_selected", "M_verification", "absolute", "relative") %in% ls(frame))) {
          if (frame$M_selected %in% orders)
            return(list(ok = FALSE, reason = "test PMF limit"))
          break
        }
      }
    }
    integrate(J, a, b, what, engine)
  }
  testthat::local_mocked_bindings(.dp_integrate_gamma = gated, .package = "DPprior", .env = env)
}

.request_call <- function(...) {
  tryCatch(suppressWarnings(DPprior_fit(50L, 5, confidence = "low", ...)), error = identity)
}

.request_soft <- function(x) DPprior_dual_soft(x, list(
  metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.25), lambda = 1)

test_that("a failed full request cannot become a verified parent", {
  skip_on_cran()
  .request_budget(80L)
  err <- .request_call(M = 80L)
  expect_s3_class(err, "dpprior_diagnostics_approximation_error")
  saved <- unserialize(serialize(err$result, NULL))
  expect_no_error(.dpprior_validate_object(saved))
  rec <- saved$request_state
  expect_identical(rec$diagnostics, "failed")
  expect_true(rec$calibration_verified)
  expect_false(rec$components[["K"]])
  expect_false(rec$complete)
  expect_true(rec$M_explicit)
  expect_null(rec$previous)
  expect_identical(rec$error$code, err$code)
  expect_identical(saved$status, "incomplete")
  expect_false(saved$usable)
  expect_false(saved$verified)
  expect_error(.request_soft(saved), class = "dpprior_error")
  expect_error(DPprior_dual_hard(saved, list(metric = "wsb_tail",
    threshold = 0.5, relation = "<=", bound = 0.30)), class = "dpprior_error")
  expect_error(suppressWarnings(DPprior_dual(saved,
    list(prob = list(threshold = 0.5, value = 0.25)), lambda = 0.5)),
    class = "dpprior_error")
  for (field in c("verified", "usable")) {
    changed <- saved
    changed[[field]] <- TRUE
    expect_error(.dpprior_validate_object(changed), class = "dpprior_schema_error")
  }
})

test_that("implicit low retries once without rewriting prior failures", {
  skip_on_cran()
  .request_budget(80L)
  result <- .request_call()
  rec <- result$request_state
  expect_true(rec$complete)
  expect_true(result$verified && result$usable)
  expect_true(all(rec$components))
  expect_false(rec$M_explicit)
  expect_identical(rec$M_requested, 80L)
  expect_identical(result$computation$orders$M_selected, 160L)
  expect_identical(result$computation$orders$M_verification_used, 320L)
  expect_identical(rec$target_request, rec$previous$request_state$target_request)
  expect_false(rec$previous$request_state$complete)
  expect_no_error(.dpprior_validate_object(unserialize(serialize(result, NULL))))
  changed <- result
  changed$request_state$previous$verified <- TRUE
  expect_error(.dpprior_validate_object(changed), class = "dpprior_schema_error")
  changed <- result
  changed$request_state$previous <- NULL
  expect_error(.dpprior_validate_object(changed), class = "dpprior_schema_error")
})

test_that("a deliberate fit-only request can support a new verified analysis", {
  skip_on_cran()
  fit <- .request_call(check_diagnostics = FALSE)
  expect_identical(fit$request_state$diagnostics, "not_requested")
  expect_true(fit$request_state$complete && fit$usable && fit$verified)
  result <- unserialize(serialize(.request_soft(fit), NULL))
  expect_true(result$origin$ready)
  expect_identical(result$origin$parent, fit)
  expect_no_error(.dpprior_validate_object(result))
  changed <- result
  changed$origin$parent$request_state$complete <- FALSE
  expect_error(.dpprior_validate_object(changed), class = "dpprior_schema_error")
  result$origin <- NULL
  expect_error(.dpprior_validate_object(result), class = "dpprior_schema_error")
})

test_that("diagnostic computation errors carry the original fit and cause", {
  testthat::local_mocked_bindings(.dpprior_fit_diagnostics_extension = function(...) {
    stop(.dpprior_new_condition(message = "component failed",
      classes = c("dpprior_error", "error"), code = "component_failure"))
  }, .package = "DPprior")
  err <- .request_call()
  expect_s3_class(err, "dpprior_diagnostics_computation_error")
  expect_identical(err$cause$code, "component_failure")
  expect_identical(err$result$request_state$error$stage, "diagnostics")
  expect_false(err$result$usable)
  expect_true(err$result$request_state$calibration_verified)
  expect_no_error(.dpprior_validate_object(err$result))
})

test_that("profile and induced KL endpoints replay the accepted integrals", {
  skip_on_cran()
  fit <- DPprior_a2_newton(50L, 5, 90, M = 80L)
  expect_identical(fit$method, "A2-MN+profile")
  p <- pmf_K_marginal(50L, fit$a, fit$b, compute_log_stirling(50L),
                      M = 80L, M_verify = 160L, strict = TRUE)[-1L]
  kl <- DPprior_a2_kl(50L, p, method = "pmf", M = 80L)
  expect_true(kl$verified && kl$usable)
  for (parent in list(fit, kl)) {
    child <- .request_soft(parent)
    expect_true(child$verified && child$usable)
    expect_identical(child$parameters, parent$parameters)
    expect_identical(child$origin$parent, parent)
    expect_identical(child$provenance$input_fit$schema, "dpprior.result/2")
    expect_no_error(.dpprior_validate_object(unserialize(serialize(child, NULL))))
    altered <- child
    altered$provenance$input_fit$selected_snapshot$achieved_K$variance <- 90.01
    expect_error(.dpprior_validate_object(altered), class = "dpprior_schema_error")
  }
})

test_that("unavailable endpoint evidence fails without a schema exception", {
  skip_on_cran()
  fit <- DPprior_fit(50L, 5, 10, check_diagnostics = FALSE)
  testthat::local_mocked_bindings(.dpprior_soft_eval = function(...)
    list(ok = FALSE, reason = "test evaluation limit"), .package = "DPprior")
  err <- tryCatch(.request_soft(fit), error = identity)
  expect_s3_class(err, "dpprior_dual_soft_computation_error")
  expect_identical(err$result$origin$parent, fit)
  expect_false(err$result$usable)
  expect_no_error(.dpprior_validate_object(err$result))
})
