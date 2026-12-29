test_that("dual solutions cannot publish an unchecked count variance", {
  skip_on_cran()
  fit <- DPprior_fit(50, 5, 10)
  soft <- list(metric = "wsb_tail", threshold = .5, relation = "target", value = .90)
  hard <- list(metric = "wsb_tail", threshold = .5, relation = ">=", bound = .89)
  check_blocked <- function(error, kind) {
    expect_s3_class(error, kind)
    x <- error$result
    expect_identical(x$status, "approximate")
    expect_false(x$verified || x$usable || x$verification$passed)
    expect_identical(x$verification$reason, "independent_count_disagreement")
    e <- x$origin$independent_K
    expect_false(e$passed || e$tests[["selected"]])
    ref <- e$audit$independent$value[["variance"]]
    expect_gt(abs(x$achieved$K$variance - ref), 1e-10 + 1e-8 * abs(ref))
    expect_identical(as.data.frame(unserialize(serialize(x, NULL)))$scope, "blocked")
    x$usable <- x$verified <- TRUE
    expect_error(as.data.frame(x), class = "dpprior_schema_error")
  }
  # Test the check on the first search alone. The hard result would also be
  # stopped by the comparison with better candidates, so switch that off too.
  testthat::with_mocked_bindings({
    check_blocked(tryCatch(DPprior_dual_soft(fit, soft, .01), error = identity),
                  "dpprior_dual_soft_approximation_error")
    check_blocked(tryCatch(DPprior_dual_hard(fit, hard), error = identity),
                  "dpprior_dual_approximation_error")
  }, .dp_dual_retry_reason = function(result) NULL,
  .dp_unverified_better = function(raw) NULL, .package = "DPprior")

  # Verification at a higher requested order recovers this case.
  x <- DPprior_dual_soft(fit, soft, .01, M_fit = 160L)
  expect_true(x$verified && x$usable && x$origin$independent_K$passed)
  x$origin$independent_K <- NULL
  expect_error(as.data.frame(x), class = "dpprior_schema_error")
})

test_that("a second search recovers a result with an unchecked count variance", {
  skip_on_cran()
  fit <- DPprior_fit(50, 5, 10)
  soft <- list(metric = "wsb_tail", threshold = .5, relation = "target", value = .90)
  hard <- list(metric = "wsb_tail", threshold = .5, relation = ">=", bound = .89)
  again <- DPprior_dual_soft(fit, soft, .01)
  expect_true(again$verified && again$usable && again$origin$independent_K$passed)
  expect_identical(again$computation$resources$K_integration$reason,
                   "independent_count_disagreement")
  expect_equal(again$parameters$a,
               DPprior_dual_soft(fit, soft, .01, M_fit = 160L)$parameters$a, tolerance = 1e-6)
  expect_true(DPprior_dual_hard(fit, hard)$origin$independent_K$passed)
  path <- compute_tradeoff_curve(50, list(mu_K = 5, var_K = 10), target = soft,
                                 lambda_seq = c(.01, .05, .3, 1))
  expect_true(all(path$usable))
  expect_identical(path$usable, path$verified)
})

test_that("a shared first-mass failure requires two independent alternative integrals", {
  skip_on_cran()
  fit <- DPprior_fit(50, 49.99, .01)
  x <- DPprior_dual_soft(fit,
    list(metric = "wsb_tail", threshold = .5, relation = "target", value = .25), .9)
  ev <- x$origin$independent_K
  expect_true(x$usable && x$verified && all(ev$tests))
  expect_identical(ev$engine, "log-gamma-legendre")
  expect_false(ev$audit$selected$ok || ev$audit$verification$ok)
  expect_true(ev$audit$independent$ok && ev$audit$alternative_verifier$ok)
  x$origin$independent_K$audit$alternative_verifier <- NULL
  expect_error(as.data.frame(x), class = "dpprior_schema_error")
})
