# The optimizers improve one starting point. A scan of the parameter space
# finds the cases where they stop on a flat part of the loss.
.scan_parent <- function() DPprior_fit(9, 3.13002, 1.6292, check_diagnostics = FALSE)

test_that("the scan uses the same loss as the fit", {
  skip_on_cran()
  fit <- .scan_parent()
  goals <- list(
    list(metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.25),
    list(metric = "wsb_mean", relation = "<=", value = 0.3),
    list(metric = "wsb_quantile", probability = 0.5, relation = "target", value = 0.2),
    list(metric = "wmax_tail_upper", threshold = 0.6, relation = "<=", value = 0.3)
  )
  for (goal in goals) {
    x <- DPprior_dual_soft(fit, goal, 0.4)
    target <- .dpprior_soft_normalize_target(goal)
    loss <- .dp_soft_scan_loss(9L, list(mu_K = 3.13002, var_K = 1.6292), target, 0.4,
                               c(mean = 3.13002, variance = 1.6292))
    expect_equal(loss(log(c(x$parameters$a, x$parameters$b))), x$tradeoff$total_loss,
                 tolerance = 1e-7)
    # The two rules for the integrals agree where one replaces the other.
    expect_equal(loss(log(c(999.9, 400))), loss(log(c(1000.1, 400.08))), tolerance = 1e-5)
  }
})

test_that("a saturated statistic does not end the search", {
  skip_on_cran()
  # The quantile of the count fit is one to rounding, so the loss is flat there.
  goal <- list(metric = "wsb_quantile", probability = 0.95, relation = "target", value = 0.25)
  x <- DPprior_dual_soft(DPprior_fit(3, 2, 0.8), goal, 0.03)
  expect_true(x$verified && x$usable)
  expect_lt(x$tradeoff$total_loss, 0.01416)

  # Here the upper bound for the largest weight is one around the start.
  goal <- list(metric = "wmax_tail_upper", threshold = 0.2, relation = "<=", value = 0.1)
  x <- DPprior_dual_soft(.scan_parent(), goal, 1e-6, start = rep(exp(15), 2))
  expect_lt(x$tradeoff$total_loss, 1e-5)
})

test_that("a curve leaves the search limit when a smaller shape is better", {
  skip_on_cran()
  goal <- list(metric = "wsb_quantile", probability = 0.5, relation = "<=", value = 0.005)
  alone <- DPprior_dual_soft(.scan_parent(), goal, 1e-4)
  curve <- compute_tradeoff_curve(9, list(mu_K = 3.13002, var_K = 1.6292),
                                  target = goal, lambda_seq = c(1e-4, 0.2))
  expect_equal(curve$total_loss[1], alone$tradeoff$total_loss, tolerance = 1e-5)
  expect_equal(curve$a[1], alone$parameters$a, tolerance = 0.01)
})

test_that("a curve through incomplete and fixed-concentration points can be drawn", {
  skip_on_cran()
  goal <- list(metric = "wsb_tail", threshold = 0.2, relation = "target", value = 0.005)
  curve <- suppressWarnings(compute_tradeoff_curve(
    9, list(mu_K = 3.13002, var_K = 1.6292), target = goal,
    lambda_seq = c(0.1, 0.2, 0.9999999), max_iter = 1
  ))
  expect_silent(plot_tradeoff_curve(curve, show = FALSE))
  goal <- list(metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.25)
  curve <- compute_tradeoff_curve(9, list(mu_K = 3.13002, var_K = 1.6292),
                                  target = goal, lambda_seq = c(0.01, 0.03))
  expect_identical(curve$status, rep("boundary", 2))
  expect_true(all(curve$usable & curve$converged))
  expect_silent(plot_tradeoff_curve(curve, show = FALSE))
})

test_that("the search limits must leave room for the local checks", {
  goal <- list(metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.25)
  expect_error(
    DPprior_dual_soft(.scan_parent(), goal, 0.5, log_bounds = c(14.9993, 15)),
    class = "dpprior_invalid_input"
  )
})

test_that("a density plot shows a very narrow prior", {
  x <- .dpprior_alpha_grid(8, 500, 3269017, 1683622)
  y <- stats::dgamma(x, 3269017, 1683622)
  expect_gt(max(y), 0.99 * stats::dgamma(3269016 / 1683622, 3269017, 1683622))
  expect_equal(sum(diff(x) * (y[-1] + y[-length(y)]) / 2), 1, tolerance = 0.02)
  # An ordinary prior keeps its evenly spaced grid.
  expect_identical(.dpprior_alpha_grid(8, 500, 1.6, 1.2), seq(0.001, 8, length.out = 500))
})

test_that("the second search does not start with inaccurate integrals", {
  skip_on_cran()
  # Gauss-Laguerre is wrong near the best solution, where the rate is at its
  # lower limit. It led the search back to a fixed concentration.
  goal <- list(metric = "wmax_tail_upper", threshold = 0.1, relation = "target", value = 0.3788)
  x <- DPprior_dual_soft(DPprior_fit(5, 2.414, 1.218, check_diagnostics = FALSE), goal,
                         0.1502369261)
  expect_lt(x$tradeoff$total_loss, 0.2103)
  expect_identical(as.data.frame(x)$scope, "boundary_review")
})
