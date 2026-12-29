# A saved result can be read on another computer, where the last digits of the
# same calculation may differ. The file was made on Linux with an Intel
# processor; test-v300-records.R reads results made on a Mac.
test_that("results saved on another computer can be read", {
  saved <- readRDS(test_path("fixtures", "linux-records.rds"))
  for (x in saved) {
    expect_identical(.dpprior_validate_object(x), x)
    expect_identical(suppressWarnings(upgrade_DPprior_object(x)), x)
  }
  expect_true(.dp_is_profile(unclass(saved$profile)))
  expect_true(all(vapply(saved[c("profile", "kl", "hard", "soft")],
                         function(x) as.data.frame(x)$usable, logical(1))))
  # The saved fit can be the start of a new calculation.
  goal <- list(metric = "wsb_tail", threshold = 0.5, relation = "target", value = 0.25)
  x <- DPprior_dual_soft(saved$profile, goal, 0.3)
  expect_true(x$usable)
})

test_that("only rounding error is accepted in a saved number", {
  x <- list(a = 1, b = c(m = 2, v = 1e-13), k = 3L, s = "ok")
  y <- x
  y$a <- 1 + 1e-13
  y$b[["v"]] <- 0
  expect_true(.dp_same_record(x, y))
  for (change in list(list(a = 1 + 1e-9), list(b = c(m = 2, w = 0)), list(k = 4L),
                      list(k = 3), list(s = "no"), list(a = NA_real_), list(a = Inf))) {
    expect_false(.dp_same_record(x, utils::modifyList(x, change)))
  }
  expect_false(.dp_same_record(x, x[c("b", "a", "k", "s")]))
  expect_false(.dp_same_record(1e-9, 0))
  expect_true(.dp_same_record(1e-9, 0, spread = 1e4))
  expect_true(.dp_same_record(list(zero_normalized_weights = 90L), list(zero_normalized_weights = 91L)))
  expect_false(.dp_same_record(list(zero_normalized_weights = 90L), list(zero_normalized_weights = 95L)))
  expect_false(.dp_same_record(c(NaN, 1), c(NA_real_, 1)))
})

test_that("a saved search path has to lead to the saved solution", {
  fit <- DPprior_a2_newton(50L, 5, 3.2225)
  profile <- fit$verification$profile
  expect_identical(.dpprior_validate_object(fit), fit)
  reject <- function(profile) {
    x <- fit
    x$verification$profile <- profile
    x$computation$resources$profile <- profile$cost
    expect_error(.dpprior_validate_object(x), class = "dpprior_schema_error")
  }
  p <- profile
  p$cost$inner_iterations <- p$cost$inner_iterations + 1L
  reject(p)
  p <- profile
  p$trace <- p$trace[-1L]
  reject(p)
  p <- profile
  p$trace[[1L]]$variance <- p$trace[[1L]]$variance + 1e-6
  reject(p)
  p <- profile
  p$trace[[2L]]$stage <- "other"
  reject(p)
  p <- profile
  p$a <- p$a * (1 + 1e-7)
  reject(p)
  p <- profile
  p$bracket <- p$bracket + 0.1
  reject(p)
  p <- profile
  p$trace <- list()
  reject(p)
  x <- fit
  x$inverse$previous[[1L]]$iterations <- 21L
  x$computation$attempts <- x$inverse$previous
  expect_error(.dpprior_validate_object(x), class = "dpprior_schema_error")
})
