# The smallest soft loss can belong to a fixed concentration. The fit at the
# upper search limit is then a close approximation of that solution.
.fixed_target <- list(metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.25)

test_that("a fit close to a fixed concentration is usable", {
  skip_on_cran()
  x <- DPprior_dual_soft(DPprior_fit(9, 3.13002, 1.6292), .fixed_target, 0.03)
  state <- as.data.frame(x)
  expect_identical(state$status, "boundary")
  expect_identical(state$scope, "verified")
  expect_true(state$usable && state$verified && state$complete)
  expect_identical(x$computation$termination$boundary_reason, "fixed_concentration")
  expect_output(print(x), "leaves almost no uncertainty")

  # The best fixed concentration, found from the formulas alone.
  loss <- function(alpha) {
    j <- 0:8
    0.03 * (((sum(alpha / (alpha + j)) - 3.13002) / 3.13002)^2 +
              ((sum(alpha * j / (alpha + j)^2) - 1.6292) / 1.6292)^2) +
      0.97 * (0.5^alpha - 0.25)^2
  }
  best <- optimize(loss, c(0.5, 5), tol = 1e-10)
  expect_equal(x$parameters$a / x$parameters$b, best$minimum, tolerance = 1e-4)
  expect_lt(abs(x$tradeoff$total_loss - best$objective), 1e-6)

  # A saved fit reads the same, and its explanation cannot be exchanged.
  expect_identical(as.data.frame(unserialize(serialize(x, NULL))), state)
  x$computation$termination$boundary_reason <- "declared_log_parameter_boundary"
  expect_error(as.data.frame(x), class = "dpprior_schema_error")
})

test_that("a narrower search limit still needs review", {
  skip_on_cran()
  x <- DPprior_dual_soft(DPprior_fit(9, 3.13002, 1.6292), .fixed_target, 0.03,
                         log_bounds = c(-15, 7))
  expect_identical(as.data.frame(x)$scope, "boundary_review")
  expect_false(x$usable)
  x$computation$termination$boundary_reason <- "fixed_concentration"
  expect_error(as.data.frame(x), class = "dpprior_schema_error")
})

test_that("closeness is judged for every weight statistic and both moments", {
  target_K <- list(mean = 3, variance = 2)
  near <- function(a, b, metric, ..., shift = c(0, 0, 0)) {
    target <- list(metric = metric, ...)
    achieved <- .dpprior_v2_eval_metric(
      .dpprior_soft_normalize_target(c(target, list(
        relation = if (metric == "wmax_tail_upper") "at_most" else "target", value = 0.2))),
      a = a, b = b, J = 20L, M = 160L)$value
    alpha <- a / b
    .dp_near_fixed_concentration(
      20L, a, b, list(mean = mean_K_given_alpha(20, alpha) + shift[1],
                      variance = var_K_given_alpha(20, alpha) + shift[2]),
      achieved + shift[3], target_K, target)
  }
  top <- exp(15)
  expect_true(near(top, top / 2, "wsb_tail", threshold = 0.5))
  expect_true(near(top, top / 2, "wsb_mean"))
  expect_true(near(top, top / 2, "wsb_quantile", probability = 0.5))
  expect_true(near(top, top / 2, "wmax_tail_upper", threshold = 0.6))
  expect_true(near(top / 2, top, "wsb_tail", threshold = 0.5))
  # Each difference counts, in the scale of the loss.
  expect_false(near(top, top / 2, "wsb_tail", threshold = 0.5, shift = c(4e-4, 0, 0)))
  expect_false(near(top, top / 2, "wsb_tail", threshold = 0.5, shift = c(0, 3e-4, 0)))
  expect_false(near(top, top / 2, "wsb_tail", threshold = 0.5, shift = c(0, 0, 2e-4)))
  # A tiny shape with a large rate also gives values that hardly change.
  expect_false(near(1e-3, top, "wsb_tail", threshold = 0.5))
})

test_that("the message does not depend on reaching the limit", {
  skip_on_cran()
  # This search can stop before the limit, where the loss is already flat.
  x <- DPprior_dual_soft(DPprior_fit(4, 1.65089, 0.523368), .fixed_target, 0.4)
  expect_gt(x$parameters$a, 1e4)
  expect_true(x$usable)
  expect_match(x$message, "almost the same as fixing the concentration")
})
