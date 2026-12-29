test_that("a variance just above its floor identifies the Gamma shape", {
  skip_on_cran()
  # The variance exceeds the floor by 9e-8, less than the usual tolerance.
  # The reference shape was calculated with 40 digits.
  x <- DPprior_fit(10, 9.99, 0.00998602)
  expect_true(x$usable && x$verified)
  # Which search finds the solution can differ between computers. Both moments
  # agree to within 1e-5 of the excess, so the shape agrees to within 2e-5.
  expect_true(x$method %in% c("A2-MN+NM", "A2-MN+profile"))
  expect_equal(x$parameters$a, 962.235210397, tolerance = 2e-5)
  expect_identical(as.data.frame(unserialize(serialize(x, NULL)))$a, x$parameters$a)

  # Rounding hides an excess of 6e-21. No shape can be verified there.
  problem <- tryCatch(DPprior_fit(50, 49.9999999, 1.0000000089922801e-7), error = identity)
  expect_s3_class(problem, "dpprior_numerical_limit_error")
  expect_identical(problem$reason, "variance_floor_unresolved")

  # The same holds for a Newton search that starts at a wrong shape.
  problem <- tryCatch(
    DPprior_a2_newton(50, 49.999999, 9.99999971e-7, a0 = 1e4, b0 = 8.1624491818811612e-6),
    error = identity
  )
  expect_s3_class(problem, "dpprior_numerical_limit_error")

  # Here the inputs determine the shape to within 0.02%. The reference was
  # calculated from the exact values of the two doubles.
  x <- DPprior_a2_newton(50, 49.999, 0.00099997308140341605,
                         a0 = 48599, b0 = 0.039672905491618768)
  expect_identical(x$method, "A2-MN+profile")
  expect_equal(x$parameters$a, 48652.4673047, tolerance = 1e-5)

  # An ordinary target keeps the Newton result.
  expect_identical(DPprior_fit(50, 5, 8)$method, "A2-MN")
  expect_true(.dp_floor_ok(50L, c(5, 8), list(c(5, 8) + 1e-8)))
  expect_false(.dp_floor_ok(10L, c(9.99, 0.00998602),
                            list(c(9.99, 0.00998602 + 1e-9))))
})
