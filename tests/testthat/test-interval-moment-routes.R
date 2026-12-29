# The same endpoints can describe different objectives.
interval_band <- function(family, type = "central_mass", coverage = .8) {
  list(lower = 3L, upper = 10L, type = type, coverage = coverage, family = family)
}

test_that("a normal width defines two moments without imposing its coverage", {
  skip_on_cran()
  band <- interval_band("normal_proxy")
  target <- DPprior_target_K(100L, K_interval = band)
  expect_identical(target$kind, "moments")
  expect_identical(target$request$K_interval, band)
  expect_null(target$request$mu_K)
  expect_identical(target$normalized$source_interval$mu_K, 6.5)
  expect_identical(target$derivation$request_to_normalized$evidence$mean_source,
                   "midpoint")
  expect_equal(target$implied$variance, (3.5 / qnorm(.9))^2, tolerance = 1e-12)
  expect_null(target$pmf)
  expect_null(target$achieved_interval)
  expect_false(target$assumptions$interval_mass_constrained)
  asymmetric <- DPprior_target_K(100L, 6, K_interval = band)
  expect_identical(asymmetric$implied$mean, 6)
  expect_identical(asymmetric$implied$variance, target$implied$variance)
  nested <- DPprior_target_K(100L, K_interval = c(band, list(mu_K = 6L)))
  expect_identical(nested$implied, asymmetric$implied)
  expect_identical(nested$request$K_interval$mu_K, 6L)
  expect_error(DPprior_target_K(100L, 7, K_interval = c(band, list(mu_K = 6L))),
               class = "dpprior_interval_mean_conflict")
  expect_error(DPprior_target_K(100L, 6, K_interval = band, var_K = 12),
               class = "dpprior_elicitation_source_error")
  fit <- DPprior_fit(100L, target_K = target)
  expect_identical(fit$target$K, target)
  expect_identical(fit$mode, "a2_moment")
  expect_identical(fit$computation$resources$wrapper$target_route, "interval_moments")
  expect_true(fit$usable && fit$verified)
  p <- pmf_K_marginal(100L, fit$parameters$a, fit$parameters$b,
                      compute_log_stirling(100L), M = 160L,
                      M_verify = 320L, strict = TRUE)
  expect_length(p, 101)
  expect_equal(unname(p[[1L]]), 0)
  expect_equal(sum(p[4:11]), 0.869922152146249, tolerance = 1e-6)
  expect_gt(abs(sum(p[3:10]) - sum(p[4:11])), 1e-3)
  back <- .dp_backcheck_K_interval(p, target$normalized$source_interval, J = 100L)
  expect_equal(back$selected$achieved$inside_mass, sum(p[4:11]))
  expect_false(back$selected$passed)
  expect_error(DPprior_fit(100L, 6.5, K_interval = interval_band("normal_proxy", coverage = .95)),
               class = "dpprior_infeasible_error")
})

test_that("maxent moment conversion and PMF fitting are explicit separate choices", {
  skip_on_cran()
  ref <- c(central_mass = 23.9283342339784, equal_tail = 23.7381289646355)
  for (type in names(ref)) {
    full <- DPprior_target_K(100L, 6.5, K_interval = interval_band("maxent", type))
    band <- interval_band("maxent_moments", type)
    converted <- DPprior_target_K(100L, 6.5, K_interval = band)
    expect_identical(full$kind, "interval")
    expect_identical(full$support, seq_len(100L))
    expect_length(full$pmf, 100L)
    expect_equal(sum(full$pmf[3:10]), .8, tolerance = 1e-9)
    expect_identical(converted$kind, "moments")
    expect_identical(converted$implied, full$implied)
    expect_identical(converted$derivation$normalized_to_used$evidence$source_pmf,
                     full$pmf)
    expect_lt(abs(converted$implied$variance - ref[[type]]), 1e-6)
    expect_null(converted$pmf)
    expect_null(converted$achieved_interval)
    fit <- DPprior_fit(100L, 6.5, K_interval = band, check_diagnostics = FALSE)
    expect_identical(fit$target$K, converted)
    expect_true(fit$usable && fit$verified)
    expect_identical(fit$mode, "a2_moment")
    expect_error(DPprior_fit(100L, target_K = full, method = "A2-MN"),
                 class = "dpprior_target_method_conflict")
  }
})

test_that("an invalid interval is never silently converted to a different family", {
  normal <- interval_band("normal_proxy")
  expect_error(DPprior_target_K(100L, K_interval = interval_band("normal_proxy", "equal_tail")),
               class = "dpprior_interval_semantic_conflict_error")
  expect_error(DPprior_target_K(100L, K_interval = within(normal, upper <- lower)),
               class = "dpprior_interval_semantic_conflict_error")
  expect_error(DPprior_target_K(100L, K_interval = within(normal, lower <- 0L)),
               class = "dpprior_interval_support_error")
  expect_error(DPprior_target_K(100L, K_interval = within(normal, family <- "normal")),
               class = "dpprior_interval_family_error")
  expect_error(DPprior_target_K(100L, K_interval = within(normal, coverage <- 80)),
               class = "dpprior_interval_probability_error")
  expect_error(DPprior_target_K(100L, K_interval = within(normal, lower <- structure(3, units = "x"))),
               class = "dpprior_type_error")
  expect_error(DPprior_target_K(100L, K_interval = interval_band("maxent_moments")),
               class = "dpprior_interval_missing_mean_error")
  hard <- list(lower = 3L, upper = 10L, type = "hard_bounds", family = "maxent_moments")
  expect_error(DPprior_target_K(100L, 6.5, K_interval = hard),
               class = "dpprior_interval_semantic_conflict_error")
  left <- interval_band("maxent_moments", "equal_tail")
  left$lower <- 1L
  expect_error(DPprior_target_K(100L, 6.5, K_interval = left),
               class = "dpprior_interval_empty_tail_error")
})

test_that("interval provenance is replayed in targets and embedded fits", {
  skip_on_cran()
  for (route in c("normal_proxy", "maxent_moments")) {
    x <- DPprior_target_K(100L, 6.5, K_interval = interval_band(route))
    x <- unserialize(serialize(x, NULL))
    expect_identical(.dpprior_validate_target_v1(x), x)
    bad <- x
    bad$assumptions$variance_unit <- "clusters"
    expect_error(.dpprior_validate_target_v1(bad), class = "dpprior_schema_error")
    bad <- x
    bad$support <- 0:99
    expect_error(.dpprior_validate_target_v1(bad), class = "dpprior_schema_error")
    bad <- x
    bad$request$K_interval$coverage <- .7
    bad$derivation$request_to_normalized$before <- bad$request
    bad$normalized$source_interval$coverage <- .7
    bad$derivation$request_to_normalized$after <- bad$normalized
    bad$derivation$normalized_to_used$before <- bad$normalized
    expect_error(.dpprior_validate_target_v1(bad), class = "dpprior_schema_error")
    bad <- x
    if (route == "normal_proxy") {
      bad$derivation$normalized_to_used$evidence$width <- 8
    } else {
      bad$derivation$normalized_to_used$evidence$source_pmf <- rev(
        bad$derivation$normalized_to_used$evidence$source_pmf
      )
    }
    expect_error(DPprior_fit(100L, target_K = bad), class = "dpprior_schema_error")
    fit <- DPprior_fit(100L, target_K = x, check_diagnostics = FALSE)
    fit$target$K <- bad
    expect_error(.dpprior_validate_object(fit), class = "dpprior_schema_error")
  }
})
