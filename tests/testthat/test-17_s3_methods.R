# Canonical S3 consumer tests -------------------------------------------------

.s3_17_no_candidate <- .consumer_fixture(function() {
  condition <- tryCatch(
    DPprior_dual_hard(
      .consumer_a2(),
      list(
        metric = "wsb_tail", threshold = 0.5,
        relation = "<=", bound = 1e-8
      ),
      M = 20L, M_verify = 60L, log_bounds = c(-2, 2),
      control = list(
        scan_points = 7L, scan_keep = 5L,
        profile_starts = 2L, maxit = 40L
      )
    ),
    error = identity
  )
  expect_s3_class(condition, "dpprior_dual_infeasible")
  condition$result
})

.s3_17_expect_canonical <- function(fit, mode) {
  expect_s3_class(fit, "DPprior_fit")
  expect_s3_class(fit, "dpprior_result")
  expect_identical(unclass(fit)[["mode", exact = TRUE]], mode)
  expect_silent(.dpprior_validate_result_v1(fit))
}

.s3_17_with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

test_that("fixtures exercise the five canonical fit modes", {
  skip_on_cran()
  fits <- list(
    a1 = .consumer_a1(), a2 = .consumer_a2(), hard = .consumer_hard(),
    soft = .consumer_soft(), legacy = .consumer_legacy()
  )
  modes <- c("a1_proxy", "a2_moment", "dual_hard", "dual_soft", "dual_legacy")
  Map(.s3_17_expect_canonical, fits, modes)
})

test_that("print, summary, and data-frame methods expose canonical authority", {
  skip_on_cran()
  for (fit in list(
    .consumer_a1(), .consumer_a2(), .consumer_hard(),
    .consumer_soft(), .consumer_legacy()
  )) {
    raw <- unclass(fit)
    printed <- capture.output(visible <- withVisible(print(fit)))
    expect_false(visible$visible)
    expect_identical(visible$value, fit)
    expected <- "dpprior.result/2"
    state <- .dp_effective_state(raw)
    expect_true(any(grepl(paste("Schema:", expected), printed, fixed = TRUE)))
    expect_true(any(grepl(raw[["mode", exact = TRUE]], printed, fixed = TRUE)))
    expect_true(any(grepl(raw[["status", exact = TRUE]], printed, fixed = TRUE)))

    summary <- summary(fit, print_output = FALSE)
    expect_s3_class(summary, "summary.DPprior_fit")
    expect_identical(summary$schema, expected)
    expect_identical(summary$mode, raw[["mode", exact = TRUE]])
    expect_identical(summary$status, raw[["status", exact = TRUE]])
    expect_identical(summary$verified, state$verified)
    expect_identical(summary$complete, state$complete)
    expect_identical(summary$scope, state$scope)
    expect_true(any(grepl(paste("Scope:", state$scope), printed, fixed = TRUE)))
    expect_identical(
      summary$gamma_prior,
      unclass(raw[["parameters", exact = TRUE]])[c("a", "b")]
    )

    frame <- as.data.frame(fit)
    expect_identical(nrow(frame), 1L)
    expect_identical(frame$schema, expected)
    expect_identical(frame$mode, raw[["mode", exact = TRUE]])
    expect_identical(frame$status, raw[["status", exact = TRUE]])
    expect_identical(frame$verified, state$verified)
    expect_identical(frame$complete, state$complete)
    expect_identical(frame$scope, state$scope)
    expect_identical(frame$usable, state$usable)
    expect_identical(frame$converged, summary$converged)
  }
})

test_that("summary print is status-aware", {
  summary <- summary(.consumer_a1(), print_output = FALSE)
  output <- capture.output(visible <- withVisible(print(summary)))
  expect_false(visible$visible)
  expect_true(any(grepl("DPprior Prior Elicitation Summary", output)))
  expect_true(any(grepl("approximate", output)))
  expect_true(any(grepl("verified: no", output, fixed = TRUE)))
})

test_that("the S3 plot method passes the canonical object without an adapter", {
  skip_on_cran()
  fit <- .consumer_a2()
  received <- NULL
  testthat::local_mocked_bindings(
    plot_alpha_prior = function(fit, ...) {
      received <<- fit
      structure(list(), class = "captured_plot")
    },
    .package = "DPprior"
  )
  result <- plot(fit, type = "alpha", engine = "base", show = FALSE)
  expect_s3_class(result, "captured_plot")
  expect_identical(received, fit)
})

test_that("auto dispatch selects dual comparison only for current hard and soft", {
  skip_on_cran()
  received <- character()
  testthat::local_mocked_bindings(
    plot_prior_dashboard = function(fit, ...) {
      received <<- c(received, paste0("single:", unclass(fit)[["mode"]]))
      invisible(NULL)
    },
    plot_dual_comparison = function(fit_dual, ...) {
      received <<- c(received, paste0("dual:", unclass(fit_dual)[["mode"]]))
      invisible(NULL)
    },
    .package = "DPprior"
  )
  invisible(plot(.consumer_a1(), type = "auto", engine = "base", show = FALSE))
  invisible(plot(.consumer_a2(), type = "auto", engine = "base", show = FALSE))
  invisible(plot(.consumer_hard(), type = "auto", engine = "base", show = FALSE))
  invisible(plot(.consumer_soft(), type = "auto", engine = "base", show = FALSE))
  invisible(plot(.consumer_legacy(), type = "auto", engine = "base", show = FALSE))
  expect_identical(received, c(
    "single:a1_proxy", "single:a2_moment", "dual:dual_hard",
    "dual:dual_soft", "single:dual_legacy"
  ))
})

.s3_17_base_plots <- function(single, dual) {
  for (fit in single) {
    for (type in c("auto", "dashboard", "alpha", "K", "w1")) {
      expect_null(plot(fit, type = type, engine = "base", show = FALSE))
    }
  }
  for (fit in dual) {
    for (type in c("auto", "dual", "comparison")) {
      expect_null(plot(fit, type = type, engine = "base", show = FALSE))
    }
  }
}

test_that("S3 base plot types cover count and dual fits", {
  skip_on_cran()
  .s3_17_base_plots(list(.consumer_a2()), list(.consumer_soft()))
})

test_that("S3 base plot types also cover A1, legacy and hard fits", {
  skip_on_cran()
  .s3_17_base_plots(list(.consumer_a1(), .consumer_legacy()), list(.consumer_hard()))
})

.s3_17_ggplot_plots <- function(single, dual) {
  for (fit in single) {
    expect_s3_class(plot(fit, type = "alpha", show = FALSE), "ggplot")
    expect_s3_class(plot(fit, type = "K", show = FALSE), "ggplot")
    expect_s3_class(plot(fit, type = "w1", show = FALSE), "ggplot")
  }
  for (fit in dual) {
    result <- .s3_17_with_null_device(plot(fit, type = "auto", show = FALSE))
    expect_true(inherits(result, "gtable") || is.list(result))
  }
}

test_that("S3 ggplot plot types cover count and dual fits", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  .s3_17_ggplot_plots(list(.consumer_a2()), list(.consumer_soft()))
})

test_that("S3 ggplot plot types also cover A1, legacy and hard fits", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  .s3_17_ggplot_plots(list(.consumer_a1(), .consumer_legacy()), list(.consumer_hard()))
})

test_that("legacy comparison has typed unavailable lineage", {
  skip_on_cran()
  for (type in c("dual", "comparison")) {
    condition <- tryCatch(
      plot(.consumer_legacy(), type = type, engine = "base", show = FALSE),
      error = identity
    )
    expect_s3_class(condition, "dpprior_s3_unavailable_error")
    expect_s3_class(condition, "dpprior_visualization_data_error")
    expect_identical(condition$code, "canonical_comparison_lineage_unavailable")
  }
})

test_that("non-dual comparison fails typed instead of falling back", {
  skip_on_cran()
  condition <- tryCatch(
    plot(.consumer_a2(), type = "comparison", engine = "base", show = FALSE),
    error = identity
  )
  expect_s3_class(condition, "dpprior_visualization_input_error")
  expect_identical(condition$code, "visualization_not_dual_fit")
})

test_that("candidate-unavailable canonical objects fail before plotting", {
  skip_on_cran()
  fit <- .s3_17_no_candidate()
  for (type in c("auto", "dashboard", "alpha", "K", "w1")) {
    condition <- tryCatch(
      plot(fit, type = type, engine = "base", show = FALSE),
      error = identity
    )
    expect_s3_class(condition, "dpprior_s3_unavailable_error")
    expect_s3_class(condition, "dpprior_visualization_data_error")
    expect_identical(condition$code, "canonical_fit_candidate_unavailable")
  }
})

test_that("flat and unknown DPprior_fit records are rejected by the schema gate", {
  flat <- structure(
    list(a = 2, b = 1, J = 20L, status = "converged"),
    class = "DPprior_fit"
  )
  for (operation in list(
    function() print(flat),
    function() summary(flat, print_output = FALSE),
    function() as.data.frame(flat),
    function() plot(flat, engine = "base", show = FALSE)
  )) {
    condition <- tryCatch(operation(), error = identity)
    expect_s3_class(condition, "dpprior_schema_unsupported_error")
    expect_s3_class(condition, "dpprior_serialization_error")
  }
})

test_that("dual detection is canonical mode detection", {
  skip_on_cran()
  expect_false(.dpprior_is_dual(.consumer_a1()))
  expect_false(.dpprior_is_dual(.consumer_a2()))
  expect_true(.dpprior_is_dual(.consumer_hard()))
  expect_true(.dpprior_is_dual(.consumer_soft()))
  expect_true(.dpprior_is_dual(.consumer_legacy()))
  expect_false(.dpprior_is_dual(list(dual_anchor = list(init = list()))))
})

test_that("A1 keeps its scaling and the original calculation is separate", {
  skip_on_cran()
  for (scaling in c("log", "harmonic", "digamma")) {
    x <- DPprior_a1(50L, 5, 8, scaling = scaling)
    tab <- as.data.frame(x)
    info <- summary(x, print_output = FALSE)
    expect_identical(tab$scaling, scaling)
    expect_identical(info$scaling$method, scaling)
    expect_identical(tab$scope, "initialization_only")
    expect_true(tab$complete)
    expect_true(tab$recorded_usable)
    expect_false(tab$usable)
    expect_false(info$converged)
  }
  expect_true(verify_s3_methods(verbose = FALSE))
})

test_that("a verified active inequality succeeds for sensitivity analysis", {
  skip_on_cran()
  x <- unserialize(serialize(.consumer_hard(), NULL))
  tab <- as.data.frame(x)
  expect_identical(tab$status, "boundary")
  expect_identical(tab$scope, "sensitivity_only")
  expect_true(tab$converged && tab$verified && tab$usable && tab$complete)
  expect_match(tab$guidance, "active hard constraint", fixed = TRUE)
  expect_true(summary(x, print_output = FALSE)$converged)
  expect_output(print(x), "sensitivity analysis only")
  expect_output(summary(x), "sensitivity analysis only")
})

test_that("a failed diagnostic request cannot borrow calibration approval", {
  skip_on_cran()
  testthat::local_mocked_bindings(
    .diagnostic_pmf_verified = function(K) FALSE, .package = "DPprior")
  condition <- tryCatch(
    DPprior_fit(20L, 5, 8, method = "A2-MN", M = 80L, check_diagnostics = TRUE),
    error = identity
  )
  expect_s3_class(condition, "dpprior_diagnostics_approximation_error")
  x <- unserialize(serialize(condition$result, NULL))
  tab <- as.data.frame(x)
  expect_identical(tab$scope, "incomplete")
  expect_true(tab$recorded_verified)
  expect_false(tab$complete || tab$usable || tab$verified || tab$converged)
  expect_output(print(x), "Scope: incomplete")
  expect_output(summary(x), "Scope: incomplete")
})

test_that("a search boundary retains the calculation and requires review", {
  skip_on_cran()
  source <- .consumer_a2()
  limits <- range(log(c(source$parameters$a, source$parameters$b))) + c(-0.02, 0.02)
  soft <- DPprior_dual_soft(
    source, list(metric = "wsb_mean", relation = "target", value = 0.9),
    lambda = 0.2, M_fit = 80L, M_verify = 160L,
    log_bounds = limits, allow_approximate = TRUE
  )
  target <- exact_K_moments(50L, exp(-15), 1, M = 80L)
  direct <- DPprior_a2_newton(
    50L, target$mean, target$var, a0 = exp(-15), b0 = 1,
    max_iter = 1L, use_fallback = FALSE, M = 80L, verbose = FALSE
  )
  for (x in list(soft, direct)) {
    tab <- as.data.frame(unserialize(serialize(x, NULL)))
    expect_identical(tab$status, "boundary")
    expect_identical(tab$scope, "boundary_review")
    expect_true(tab$complete)
    expect_true(tab$recorded_verified)
    expect_false(tab$usable || tab$verified || tab$converged)
    expect_output(print(x), "Scope: boundary_review")
    expect_output(summary(x), "search boundary")
    expect_identical(.dpprior_visualization_fit_view(x)$core$scope, tab$scope)
  }
})
