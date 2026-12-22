test_that("round-tripping an exact face does not expand the search domain", {
  bounds <- c(-2, .8)
  expect_identical(.dp_box_log(exp(bounds), bounds), bounds)
  expect_gt(.dp_box_log(exp(.8) * (1 + 1e-14), bounds), .8)
  expect_lt(.dp_box_log(exp(-2) * (1 - 1e-14), bounds), -2)
})

test_that("a fitted solution on the search boundary remains restricted", {
  skip_on_cran()
  bounds <- c(-2, .8)
  fit <- DPprior_fit(50, 5, 10, M = 160L)
  expect_null(fit$diagnostics[["M"]])
  expect_identical(fit$diagnostics$authority$M_selected, 160L)
  bad <- fit
  bad$diagnostics$authority$M_selected <- NULL
  expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
  soft <- DPprior_dual_soft(
    fit, list(metric = "wsb_tail", threshold = .5, relation = "target", value = .25),
    .3, M = 80L, log_bounds = bounds
  )
  expect_identical(.dp_effective_state(soft)$scope, "boundary_review")
  expect_false(soft$usable)
  expect_false(soft$verified)
  hard <- tryCatch(DPprior_dual_hard(
    fit, list(metric = "wsb_tail", threshold = .5, relation = "<=", bound = .25),
    M = 80L, M_verify = 160L, log_bounds = bounds
  ), dpprior_dual_approximation_error = function(e) e$result)
  expect_invisible(.dpprior_validate_object(hard))
  expect_true(.dp_effective_state(hard)$scope %in% c("blocked", "boundary_review"))
  expect_false(hard$usable)
})
