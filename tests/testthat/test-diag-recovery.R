test_that("K and rho diagnostics report the selected and independent engines", {
  skip_on_cran()
  for (z in list(c(50, .0526332876098635, .00904987014282563),
                 c(100, .01, 1e-18), c(100, 1, 1e-14))) {
    J <- as.integer(z[1L])
    a <- z[2L]
    b <- z[3L]
    K <- compute_K_diagnostics(J, a, b, M = 80L, M_verify = 160L)
    expect_true(K$verified && K$provenance$is_fallback)
    expect_false(grepl("gauss-laguerre", K$method))
    for (part in c("pmf", "moments")) {
      engines <- K$provenance[[part]]
      expect_identical(engines$selected, "log-gamma-legendre")
      expect_identical(engines$verification, "chebyshev")
      expect_true(engines$is_fallback)
    }
    expect_true(K$verification$pmf$attempts$fallback$passed)
    expect_true(K$verification$discrete$passed)
    expect_gt(K$verification$discrete$reference_error, 0)
    audit <- K$verification$moments$audit
    delta <- abs(audit$independent$value - audit$alternative_verifier$value)
    expect_identical(K$residuals$mean_refinement_difference, delta[["mean"]])
    expect_identical(K$residuals$variance_refinement_difference, delta[["variance"]])

    rho <- compute_coclustering_diagnostics(a, b, M = 80L, M_verify = 160L)
    summary <- summary_rho(a, b, M = 80L, M_verify = 160L, strict = TRUE)
    expect_true(rho$verified && rho$provenance$is_fallback)
    expect_identical(rho$method, "log-laplace-marginal-moments")
    expect_identical(rho$provenance$verification_method, "legendre")
    expect_identical(rho$verification, summary$verification)
    expect_identical(rho$provenance$evidence, summary$provenance$evidence)
    expect_null(rho$provenance$selected_order)
    expect_null(rho$provenance$verification_order)
    ev <- rho$provenance$evidence
    expect_identical(ev$orders$attempted, 160L)
    expect_true(all(ev$fallback_test$passed))
    expect_true(all(ev$fallback_test$uncertainty > 0))
    expect_identical(rho$verification$mean$verification,
                     ev$fallback_verifier$value[["mean"]])
    expect_identical(rho$verification$variance$verification,
                     ev$fallback_verifier$value[["var_rho"]])
    expect_identical(rho$verification$variance$difference,
                     abs(rho$var - ev$fallback_verifier$value[["var_rho"]]))
  }
})

test_that("order agreement alone cannot certify a marginal median", {
  # The distance from P(K=1) to 0.5 is smaller than the independent
  # integration uncertainty. This is a forward probability for J=2.
  b <- 1.5596113972117658
  K <- compute_K_diagnostics(2L, 2, b, M = 80L, M_verify = 160L)
  d <- K$verification$discrete
  expect_true(K$verification$pmf$passed)
  expect_lt(abs(K$pmf[1L] - .5), d$reference_error)
  expect_false(d$quantiles_resolved || d$passed)
  # Counts 1 and 2 are equally probable. The smaller one is reported.
  expect_true(d$mode_resolved)
  expect_identical(d$mode_tied, 1:2)
  expect_identical(K$status, "approximate")
  expect_false(K$verified || K$usable)
  S <- compute_log_stirling(2L)
  expect_error(quantile_K_marginal(.5, 2L, 2, b, S, 80L, 160L, strict = TRUE),
               class = "dpprior_marginal_convergence_error")
  k <- mode_K_marginal(2L, 2, b, S, 80L, 160L, strict = TRUE)
  expect_identical(as.vector(k), 1L)
  ok <- compute_K_diagnostics(2L, 2, 2, M = 80L, M_verify = 160L)
  expect_true(ok$verified && ok$verification$discrete$passed)
  expect_false(ok$provenance$is_fallback)
  pm <- .get_K_pmf_support(2L, 2, 2, 80L, 160L)
  pm$reference <- NULL
  expect_false(.diagnostic_K_discrete(pm)$passed)
})

test_that("both public entry points withhold an unresolved K decision", {
  skip_on_cran()
  # Construct a genuine A1 fit whose P1 is at the median transition.
  rate <- stats::uniroot(function(b) {
    .dp_integrate_gamma(20L, 2, b, what = "pmf")$pmf[2L] - .5
  }, c(1, 20), tol = 1e-13)$root
  m <- 2 * log(20) / rate
  fit <- DPprior_a1(20L, m + 1, m + m^2 / 2)
  direct <- tryCatch(DPprior_diagnostics(fit), error = identity)
  wrapper <- tryCatch(DPprior_fit(20L, m + 1, m + m^2 / 2, method = "A1"),
                      error = identity)
  for (e in list(direct, wrapper)) {
    expect_s3_class(e, "dpprior_diagnostics_approximation_error")
    expect_false(e$result$diagnostics$K$verified)
    expect_identical(e$result$diagnostics$K$status, "approximate")
    expect_no_error(.dpprior_validate_object(e$result))
  }
  ev <- direct$result$computation$resources$diagnostic_evidence
  expect_identical(wrapper$result$diagnostics$authority$evidence, ev)
  expect_false(ev$K$discrete$quantiles_resolved)
  expect_true(is.na(summary(direct$result)$Mode_K_J))
})

test_that("saved component evidence is deterministic, bound, and replayed", {
  skip_on_cran()
  for (v in c(10, 90)) {
    fit <- DPprior_fit(50L, 5, v, check_diagnostics = TRUE)
    diag <- DPprior_diagnostics(fit)
    evidence <- diag$computation$resources$diagnostic_evidence
    expect_identical(fit$diagnostics$authority$evidence, evidence)
    expect_identical(evidence$K$is_fallback, v == 90)
    expect_identical(evidence$coclustering$is_fallback, v == 90)
    expect_identical(evidence$K$difference[["K.pmf_l1"]],
                     diag$residuals$diagnostics[["K.pmf_l1"]])
    expect_identical(evidence$coclustering$difference[["mean"]],
                     diag$residuals$diagnostics[["coclustering.mean"]])
    expect_identical(evidence$coclustering$verification[["var_rho"]],
                     diag$verification$verifier_snapshot$achieved$coclustering$variance)
    expect_true(evidence$K$independent_pass)
    if (v == 90) {
      expect_identical(evidence$K$verification_engine, "chebyshev")
      expect_identical(evidence$coclustering$verification_engine, "legendre")
      expect_gt(evidence$coclustering$legendre_error[["mean"]], 0)
      expect_true(any(grepl("log_laplace", capture.output(print(diag)))))
      expect_identical(diag$computation$attempts[[2L]]$method,
                       "log-gamma-legendre+chebyshev")
    } else {
      expect_identical(diag$computation$attempts[[2L]]$method,
                       .DPPRIOR_DIAGNOSTIC_ATTEMPT_METHODS[["K"]])
    }
    for (x in list(fit, diag)) {
      restored <- unserialize(serialize(x, NULL, version = 3L))
      expect_identical(.dpprior_validate_object(restored), x)
    }
    for (change in list(
      function(e) { e$K$selected_engine <- "other"; e },
      function(e) { e$K$discrete$passed <- FALSE; e },
      function(e) { e$coclustering$difference[1L] <- .2; e },
      function(e) { e$coclustering$verification_engine <- "other"; e },
      function(e) NULL
    )) {
      modified <- change(evidence)
      bad <- fit
      bad$diagnostics$authority$evidence <- modified
      expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
      bad <- diag
      bad$computation$resources$diagnostic_evidence <- modified
      expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
    }
  }
})
