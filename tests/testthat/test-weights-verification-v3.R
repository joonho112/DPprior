test_that("W_SB and rho have one mean and separately checked variances", {
  cases <- rbind(
    c(1, 1, .596347362323194, .114407314320112, .0830493720882416),
    c(.037, .037, .900277652006527, .0697019263320477, .065247471047691),
    c(.01, .0001, .917356874464577, .0694404518399352, .0681268398253457),
    c(.445, .003, .115741484523215, .0635107734965184, .0580177239202879),
    c(.01, 1e-18, .664573026485292, .218293248001408, .217341443796239),
    c(8, 1, .122897550126523, .0141238570932834, .00448819088984116),
    c(54.2432515840017, .745977776925961, .0138135592012781,
      .000192414706331669, 8.80544323973102e-06)
  )
  for (i in seq_len(nrow(cases))) {
    a <- cases[i, 1]
    b <- cases[i, 2]
    w <- summary_w1(a, b, M = 160L)
    r <- summary_rho(a, b, M = 160L, M_verify = 320L, strict = TRUE)
    d <- compute_weight_diagnostics(a, b, M = 160L, M_verify = 320L)
    spec <- list(metric = "wsb_mean", estimand = "W_SB", units = "probability")
    dual <- .dpprior_v2_eval_metric(spec, a, b, M = 160L)
    expect_true(r$verified && d$size_biased$verified && w$provenance$verification$verified)
    expect_identical(mean_w1(a, b, 160L), mean_rho(a, b, 160L))
    expect_lt(max(abs(c(w$mean, r$mean, d$mean, dual$value) - cases[i, 3])), 1e-10)
    expect_lt(max(abs(c(w$var, var_w1(a, b, 160L)) - cases[i, 4])), 1e-10)
    expect_lt(max(abs(c(r$var, var_rho(a, b, 160L)) - cases[i, 5])), 1e-10)
    expect_gt(w$var, r$var)
    expect_gte(d$mean, max(d$size_biased$thresholds * d$size_biased$tail_probability))
  }
})

test_that("independent recovery retains the failed Laguerre evidence", {
  r <- summary_rho(.01, 1e-18, M = 160L, M_verify = 320L, strict = TRUE)
  ev <- r$provenance$evidence
  expect_true(r$provenance$is_fallback)
  expect_identical(ev$orders$selected, 160L)
  expect_identical(ev$orders$used, 320L)
  expect_lt(ev$selected$value[["mean"]], exp(ev$log_lower_bound))
  expect_lt(ev$refinement$value[["mean"]], exp(ev$log_lower_bound))
  expect_identical(ev$laguerre_reason, "laguerre_domain_or_bound")
  expect_identical(ev$laplace$engine, "log_laplace")
  expect_identical(ev$fallback_verifier$engine, "legendre")
  expect_true(all(ev$fallback_test$passed))
  expect_true(all(ev$fallback_test$uncertainty > 0))
  expect_true(all(ev$fallback_verifier$nodes <= 65536L))
  expect_true(compute_weight_diagnostics(.01, 1e-18)$provenance$is_fallback)
  ok <- summary_rho(8, 1, strict = TRUE)
  expect_true(ok$provenance$evidence$selected$coverage_risk)
  expect_false(ok$provenance$is_fallback)
})

test_that("tiny rates and concentrated priors retain useful relative accuracy", {
  for (row in list(
    c(1, 1e-10, 2.24486352673838e-9, 1.12467023655876e-10),
    c(.95, 5e-11, 2.18705353447292e-9, 1.78732883863644e-10),
    c(1, 1e-12, 2.70538054510551e-11, 1.12467028847825e-12),
    c(1, 1e-14, 3.16589756370154e-13, 1.12467028922725e-14),
    c(.01, 1e-320, .000634662242507096, .000628936055490078)
  )) {
    r <- summary_rho(row[1], row[2], strict = TRUE)
    expect_true(r$verified)
    expect_lt(abs(r$mean / row[3] - 1), 1e-9)
    expect_lt(abs(r$var / row[4] - 1), 1e-9)
  }
  expect_false(r$provenance$plugin_available)
  expect_true(is.na(r$conditional_at_alpha_mean$alpha))
  expect_lt(abs(var_rho(1e-8, 1e8, M = 256L) / (1e-16 / 3) - 1), 1e-7)
  expect_lt(abs(var_rho(100, 1e-108, M = 256L) / (1e-216 / (99^2 * 98)) - 1), 1e-9)
})

test_that("explicit refinement limits and exact tolerances cannot be bypassed", {
  expect_error(summary_rho(1, 1, M = 257L, strict = TRUE),
               class = "dpprior_marginal_verification_error")
  expect_error(compute_weight_diagnostics(1, 1, M = 257L, M_verify = 512L),
               class = "dpprior_marginal_verification_error")
  expect_error(summary_rho(1, 1, M = 80L, M_verify = 159L),
               class = "dpprior_marginal_verification_error")
  expect_warning(out <- summary_rho(.01, 1e-18, M = 257L), "unverified")
  expect_false(out$verified || out$usable || out$provenance$is_fallback)
  expect_identical(out$provenance$evidence$orders$required, 514L)
  expect_identical(out$provenance$evidence$orders$used, NA_integer_)
  expect_null(out$provenance$evidence$fallback_verifier)
  expect_error(summary_rho(1, 1, strict = TRUE, abs_tol = 0, rel_tol = 0),
               class = "dpprior_rho_convergence_error")
  expect_warning(d <- compute_weight_diagnostics(1, 1, abs_tol = 0, rel_tol = 0),
                 "unverified")
  expect_false(d$verified || d$usable)
})

test_that("incomplete or over-budget evidence cannot certify weights", {
  ref <- .dp_weight_laplace(1, 1)
  ref$error <- NULL
  testthat::local_mocked_bindings(
    .dp_weight_laplace = function(a, b) ref, .package = "DPprior"
  )
  expect_error(mean_w1(1, 1), class = "dpprior_weight_verification_error")
  expect_error(var_rho(1, 1), class = "dpprior_weight_verification_error")
  expect_error(summary_rho(1, 1, strict = TRUE), class = "dpprior_rho_convergence_error")
})

test_that("rejected quadrature cannot certify its own replacement", {
  ref <- .dp_integrate_gamma(2L, .01, 1e-18, what = "weights")
  testthat::local_mocked_bindings(
    .dp_integrate_gamma = function(...) ref, .package = "DPprior"
  )
  ref$nodes[1] <- 65537L
  expect_error(mean_w1(.01, 1e-18), class = "dpprior_weight_verification_error")
  ref$nodes[1] <- 32L
  ref$engine <- "log_laplace"
  expect_error(mean_rho(.01, 1e-18), class = "dpprior_weight_verification_error")
  ref$engine <- "legendre"
  ref$value[["var_rho"]] <- .11
  expect_error(var_rho(.01, 1e-18), class = "dpprior_weight_verification_error")
  expect_equal(mean_w1(.01, 1e-18), .664573026485292, tolerance = 1e-10)
})

test_that("agreeing orders within analytic bounds still require independent checks", {
  biased <- .dp_weight_gl(1, 1, 80L)
  biased$value[["mean"]] <- .58
  testthat::local_mocked_bindings(
    .dp_weight_gl = function(a, b, M) {
      biased$order <- M
      biased
    }, .package = "DPprior"
  )
  d <- compute_weight_diagnostics(1, 1)
  ev <- d$size_biased$provenance$evidence
  expect_true(ev$selected$value[["mean"]] > exp(ev$log_lower_bound))
  expect_true(all(ev$order_test$passed))
  expect_identical(ev$laguerre_reason, "independent_disagreement")
  expect_true(d$verified && d$provenance$is_fallback)
  expect_equal(d$mean, .596347362323194, tolerance = 1e-10)
  expect_equal(mean_rho(1, 1), d$mean, tolerance = 1e-12)
})
