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

test_that("rounding can decide an unresolved quantile or mode", {
  # The probability of one cluster is 0.25, so the first quartile is 1 or 2.
  fit <- tryCatch(DPprior_fit(3L, 2.2, 0.66), error = function(e) e$result)
  record <- function(x, side, key, value) {
    x$diagnostics$authority$evidence$K$discrete[[side]][[key]] <- value
    x
  }
  found <- fit$diagnostics$authority$evidence$K$discrete
  expect_false(found$quantiles_resolved)
  q <- found$selected$quantiles
  for (first in 1:2) for (side in c("selected", "verification")) {
    q[["q25"]] <- first
    x <- record(fit, side, "quantiles", q)
    expect_identical(.dpprior_validate_object(x), x)
  }
  q[["q25"]] <- 3L
  expect_error(.dpprior_validate_object(record(fit, "selected", "quantiles", q)),
               class = "dpprior_schema_error")
  expect_error(.dpprior_validate_object(record(fit, "selected", "median", 3L)),
               class = "dpprior_schema_error")
  # The mode of this fit is clear.
  expect_error(.dpprior_validate_object(record(fit, "selected", "mode", 1L)),
               class = "dpprior_schema_error")

  # Here 3.0.0 recorded 1 or 3 for a mode shared by both.
  old <- readRDS(test_path("fixtures", "v300-records.rds"))$tie_fit
  for (mode in c(1L, 3L)) {
    x <- record(old, "selected", "mode", mode)
    expect_identical(.dpprior_validate_object(x), x)
  }
  expect_error(.dpprior_validate_object(record(old, "selected", "mode", 2L)),
               class = "dpprior_schema_error")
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
