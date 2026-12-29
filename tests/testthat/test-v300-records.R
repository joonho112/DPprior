# Results saved by DPprior 3.0.0 that 3.0.1 would calculate differently. They
# are read as they were written, and only a new calculation uses the new rules.
test_that("results saved by 3.0.0 can still be read", {
  skip_on_cran()
  old <- readRDS(test_path("fixtures", "v300-records.rds"))
  expect_true(all(vapply(old, .dp_v300_backend, logical(1))))
  state <- function(x) {
    d <- as.data.frame(x)
    list(d$status, d$scope, d$usable, d$verified)
  }
  expect_identical(state(old$floor), list("converged", "verified", TRUE, TRUE))
  expect_identical(state(old$hard_wrong), list("converged", "sensitivity_only", TRUE, TRUE))
  expect_identical(state(old$soft_far), list("approximate", "blocked", FALSE, FALSE))
  expect_identical(state(old$tie_fit), list("incomplete", "incomplete", FALSE, FALSE))
  expect_identical(state(old$tie_diag), list("approximate", "blocked", FALSE, FALSE))
  expect_true(is.na(summary(old$tie_diag)$Mode_K_J))
  for (x in old) {
    expect_identical(suppressWarnings(upgrade_DPprior_object(x)), x)
    y <- x
    y$provenance$backend$package_version <- "3.0.1"
    # The old label is what permits the old rules.
    if (!identical(x, old$soft_far)) expect_error(as.data.frame(y), class = "dpprior_schema_error")
  }
})
