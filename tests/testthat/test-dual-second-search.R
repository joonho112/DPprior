# The reference values in this file were calculated with 40 digits.
.second_target <- list(metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.25)

test_that("a hard search recovers an optimum at a small Gamma rate", {
  skip_on_cran()
  bound <- list(metric = "wsb_tail", threshold = 0.5, relation = "<=", bound = 0.25)
  # At 160 nodes 3.0.0 returned a = 1, where the count loss is 78 times larger.
  # At 80 nodes it stopped without an answer.
  for (M in c(80L, 160L)) {
    x <- DPprior_dual_hard(DPprior_fit(6, 3.66879, 2.93082, M = M), bound, M = M)
    expect_true(as.data.frame(x)$complete && x$verified && x$usable)
    expect_equal(unlist(x$parameters[c("a", "b")]),
                 c(a = 0.54898101063, b = 0.06030741553), tolerance = 1e-6)
    expect_equal(x$constraint$optimality$selected_K_loss, 7.50637142e-4, tolerance = 1e-6)
    record <- x$computation$resources$K_integration
    expect_identical(record[names(.DP_DUAL_INTEGRATION)], .DP_DUAL_INTEGRATION)
  }
  # The record is checked when the result is read.
  y <- unserialize(serialize(x, NULL))
  expect_true(as.data.frame(y)$complete)
  edits <- list(
    function(r) NULL,
    function(r) { r$reason <- "another reason"; r },
    function(r) { r$reason <- "laguerre_unavailable"; r },
    function(r) { r$laguerre <- list(status = "boundary"); r },
    function(r) { names(r$reason) <- "reason"; r },
    function(r) { r$laguerre$a <- -7; r },
    function(r) { r$laguerre$a <- 1e99; r }
  )
  for (edit in edits) {
    z <- y
    z$computation$resources$K_integration <- edit(record)
    expect_error(as.data.frame(z), class = "dpprior_schema_error")
  }
  y$provenance$backend$package_version <- "3.0.0"
  expect_error(as.data.frame(y), class = "dpprior_schema_error")
})

test_that("a zero tolerance does not exclude the solution by rounding", {
  skip_on_cran()
  parent <- DPprior_fit(6, 3.66879, 2.93082)
  zero <- list(abs = 0, rel = 0)
  upper <- DPprior_dual_hard(
    parent, list(metric = "wsb_tail", threshold = 0.5, relation = "<=", bound = 0.25),
    constraint_tol = zero
  )
  expect_true(upper$verified && upper$usable)
  expect_lte(prob_w1_exceeds(0.5, upper$parameters$a, upper$parameters$b), 0.25)
  expect_equal(upper$constraint$optimality$selected_K_loss, 7.50637142e-4, tolerance = 1e-6)

  lower <- list(metric = "wsb_tail", threshold = 0.5, relation = ">=", bound = 0.35)
  strict <- DPprior_dual_hard(parent, lower, constraint_tol = zero)
  usual <- DPprior_dual_hard(parent, lower)
  expect_gte(prob_w1_exceeds(0.5, strict$parameters$a, strict$parameters$b), 0.35)
  expect_equal(strict$constraint$optimality$selected_K_loss,
               usual$constraint$optimality$selected_K_loss, tolerance = 1e-6)
})

test_that("a limit that no Gamma prior reaches is refused", {
  # At zero tolerance a quantile that rounds to one would otherwise pass.
  zero <- list(abs = 0, rel = 0)
  parent <- DPprior_fit(6, 3.66879, 2.93082, check_diagnostics = FALSE)
  for (goal in list(
    list(metric = "wsb_quantile", probability = 0.5, relation = ">=", bound = 1),
    list(metric = "wsb_tail", threshold = 0.5, relation = "<=", bound = 0),
    list(metric = "wsb_mean", relation = "<=", bound = 0)
  )) {
    problem <- tryCatch(DPprior_dual_hard(parent, goal, constraint_tol = zero),
                        error = identity)
    expect_s3_class(problem, "dpprior_dual_weight_value_error")
    expect_identical(problem$code, "unattainable_bound")
  }
  bound <- function(metric, relation, value, probability = 0.5) {
    list(metric = metric, relation = relation, value = value,
         probability = probability, threshold = 0.5)
  }
  expect_false(.dpprior_v2_unattainable_bound(bound("wsb_quantile", "at_least", 1), 1e-17))
  expect_false(.dpprior_v2_unattainable_bound(bound("wsb_quantile", "at_least", 1, 1), 0))
  expect_false(.dpprior_v2_unattainable_bound(bound("wsb_quantile", "at_most", 1), 0))
  expect_false(.dpprior_v2_unattainable_bound(bound("wsb_tail", "at_least", 0.99), 0))
})

test_that("a soft fit is compared with the verified count fit", {
  skip_on_cran()
  # The count fit has a rate near 1e-6 and loss 0.21125. Two agreeing
  # Gauss-Laguerre orders put its loss at 1.38.
  parent <- DPprior_fit(6, 2.74292, 5.19117, check_diagnostics = FALSE)
  target <- list(metric = "wsb_quantile", probability = 0.95,
                 relation = "target", value = 0.35)
  # The scan of the parameter space would find the better solution first.
  for (bounds in list(c(-15, 15), c(-10, 15))) {
    # Search limits that exclude the count fit do not change the comparison.
    problem <- testthat::with_mocked_bindings(
      tryCatch(DPprior_dual_soft(parent, target, 0.5, start = c(2, 1), log_bounds = bounds),
               error = identity),
      .dp_soft_better_start = function(...) NULL, .package = "DPprior"
    )
    expect_s3_class(problem, "dpprior_dual_soft_approximation_error")
    optimality <- problem$result$tradeoff$optimality
    expect_equal(optimality$start_objective, 0.21125, tolerance = 1e-6)
    expect_false(optimality$no_worse_start)
  }
  x <- DPprior_dual_soft(parent, target, 0.5, start = c(2, 1))
  expect_true(x$verified && x$usable)
  expect_equal(x$tradeoff$total_loss, 0.21125, tolerance = 1e-6)
  x <- DPprior_dual_soft(parent, target, 0.5)
  expect_true(x$verified && x$usable)
  expect_equal(x$tradeoff$total_loss, 0.21125, tolerance = 1e-6)
})

test_that("a failed slope check does not prevent a second search", {
  skip_on_cran()
  x <- DPprior_dual_soft(
    DPprior_fit(50, 5, 10),
    list(metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.90),
    0.01, control = list(stationarity_tol = 1e-8)
  )
  expect_true(x$verified && x$usable)
  expect_identical(x$computation$resources$K_integration$reason,
                   "independent_count_disagreement")
})

test_that("a soft search recovers an optimum at a small Gamma rate", {
  skip_on_cran()
  x <- DPprior_dual_soft(DPprior_fit(11, 3.62389, 12.0122), .second_target, 0.05)
  expect_true(x$verified && x$usable)
  expect_equal(unlist(x$parameters[c("a", "b")]), c(a = 0.51538948524, b = 0.07385762528), tolerance = 1e-6)
  expect_identical(x$computation$resources$K_integration$reason, "laguerre_order_disagreement")
  y <- x
  y$computation$resources$K_integration <- NULL
  expect_error(as.data.frame(y), class = "dpprior_schema_error")
})

test_that("a second soft search accepts zero objective tolerances", {
  skip_on_cran()
  x <- DPprior_dual_soft(
    DPprior_fit(11, 3.62389, 12.0122), .second_target, 0.05,
    control = list(objective_abs_tol = 0, objective_rel_tol = 0)
  )
  expect_true(x$verified && x$usable)
  expect_false(is.null(x$computation$resources$K_integration))
  expect_true(as.data.frame(x)$usable)
})

test_that("a failed slope check alone also leads to a second search", {
  skip_on_cran()
  x <- DPprior_dual_soft(
    DPprior_fit(50, 5, 10),
    list(metric = "wsb_tail", threshold = 0.5, relation = ">=", value = 0.85),
    0.05, control = list(stationarity_tol = 1e-9)
  )
  expect_true(x$verified && x$usable)
  expect_identical(x$computation$resources$K_integration$reason, "optimality_unverified")
})

test_that("the lambda = 1 endpoint cannot carry a search record", {
  record <- c(.DP_DUAL_INTEGRATION, list(
    reason = "laguerre_order_disagreement",
    laguerre = list(status = "failed", a = NULL, b = NULL)
  ))
  raw <- list(mode = "dual_soft", tradeoff = list(lambda = 1),
              computation = list(resources = list(K_integration = record)))
  expect_error(.dp_dual_integration(raw), class = "dpprior_schema_error")
  raw$tradeoff$lambda <- 0.5
  expect_identical(.dp_dual_integration(raw), record)
})

test_that("a curve does not keep a point worse than its neighbours", {
  skip_on_cran()
  # The search at 0.01 that started from the fit at 0.60 ended at a rate near
  # 4e-6 with loss 0.110. The best loss, at a fixed concentration, is 0.0107988.
  x <- suppressWarnings(compute_tradeoff_curve(
    4, list(mu_K = 1.26845, var_K = 0.470099), target = .second_target,
    lambda_seq = c(0.01, 0.02, seq(0.1, 1, 0.1)), M = 160L, allow_approximate = TRUE
  ))
  expect_equal(x$total_loss[1], 0.0107988384, tolerance = 1e-6)
  expect_identical(x$status[1], "boundary")
  expect_true(x$usable[1] && x$verified[1])
})

test_that("a soft search stops close enough to the optimum", {
  skip_on_cran()
  # Both tail probabilities are very close to 0.4, one on each side. With the
  # defaults of optim() the errors were near 1e-7 here, and larger after a
  # start from a neighbouring fit.
  cases <- list(
    list(J = 50, mu = 4.97931, var = 10, lambda = 0.30, tail = 0.399999845863),
    list(J = 13, mu = 2.2159, var = 2.57918, lambda = 0.09, tail = 0.400000788410)
  )
  for (z in cases) {
    x <- DPprior_dual_soft(DPprior_fit(z$J, z$mu, z$var), .second_target, z$lambda)
    expect_lt(abs(prob_w1_exceeds(0.5, x$parameters$a, x$parameters$b) - z$tail), 1e-8)
    expect_null(x$computation$resources$K_integration)
  }
  # Settings given by the user are kept.
  control <- .dpprior_soft_control(list(primary = list(factr = 1e7)), 100L)
  expect_identical(control$primary$factr, 1e7)
})

test_that("a hard result is withheld while a better candidate is unverified", {
  skip_on_cran()
  bound <- list(metric = "wsb_tail", threshold = 0.5, relation = "<=", bound = 0.25)
  parent <- DPprior_fit(6, 3.66879, 2.93082, M = 160L)
  testthat::local_mocked_bindings(
    .dp_dual_retry_reason = function(result) NULL, .package = "DPprior"
  )
  problem <- tryCatch(DPprior_dual_hard(parent, bound, M = 160L), error = identity)
  expect_s3_class(problem, "dpprior_dual_approximation_error")
  expect_identical(problem$result$verification$reason, "better_candidate_unverified")
  expect_identical(as.data.frame(problem$result)$scope, "blocked")
})

test_that("the search moments agree with the independent integrals", {
  for (z in list(c(2, 0.3, 0.01), c(6, 0.55, 0.06), c(50, 2, 1), c(500, 40, 3))) {
    grid <- unlist(.dp_dual_moments(as.integer(z[1]), z[2], z[3], "search")[c("mean", "var")])
    for (role in c("selected", "verifier")) {
      full <- unlist(.dp_dual_moments(as.integer(z[1]), z[2], z[3], role)[c("mean", "var")])
      expect_equal(grid, full, tolerance = 1e-10)
    }
  }
})
