test_that("dual calibrations require the original K-only parent even at a matching endpoint", {
  skip_on_cran()
  x <- DPprior_fit(50, 5, 10, M = 80L)
  target <- list(metric = "wsb_tail", threshold = .5, relation = "target", value = .25)
  loose <- list(metric = "wsb_tail", threshold = .5, relation = "<=", bound = .8)
  endpoint <- DPprior_dual_soft(x, target, lambda = 1)
  inactive <- DPprior_dual_hard(x, loose)
  expect_true(endpoint$verified && endpoint$usable)
  expect_false(inactive$constraint$active)
  expect_identical(as.data.frame(inactive)$scope, "sensitivity_only")
  for (parent in list(endpoint, inactive)) {
    wire <- serialize(parent, NULL)
    restored <- unserialize(wire)
    for (e in list(
      tryCatch(DPprior_dual_soft(restored, target, .3), error = identity),
      tryCatch(DPprior_dual_hard(restored), error = identity)
    )) {
      expect_s3_class(e, "dpprior_dual_fit_error")
      expect_identical(e$code, "input_fit_requires_k_only")
      expect_match(conditionMessage(e), "original K-only fit", fixed = TRUE)
    }
    expect_identical(serialize(restored, NULL), wire)
  }
})

test_that("a printed or exported dual comparison preserves the box restriction", {
  skip_on_cran()
  x <- DPprior_fit(50, 5, 10, M = 160L)
  target <- list(metric = "wsb_tail", threshold = .5, relation = "target", value = .25)
  box <- DPprior_dual_soft(x, target, lambda = .3, M_fit = 80L, log_bounds = c(-2, .83))
  tab <- dual_anchor_diagnostics(box)
  expect_identical(attr(tab, "fit_state"), .dp_effective_state(box))
  expect_output(print(tab), "boundary_review")
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path), add = TRUE)
  utils::write.csv(tab, path, row.names = FALSE)
  saved <- utils::read.csv(path, stringsAsFactors = FALSE)
  expect_identical(saved$dual_status, rep("boundary", 7L))
  expect_identical(saved$dual_scope, rep("boundary_review", 7L))
  expect_identical(saved$dual_usable, rep(FALSE, 7L))
  expect_identical(saved$dual_verified, rep(FALSE, 7L))
})
