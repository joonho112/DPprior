test_that("an impossible cross-check cannot verify a tiny mixed maximum tail", {
  for (ab in list(c(.3, 1e-40), c(1, 1e-12), c(1.5, 1e-9))) {
    z <- prob_wmax_exceeds(.5, a = ab[1], b = ab[2])
    expect_true(z$bounds_usable && z$lower_bound > 0)
    expect_false(z$verified || z$usable || z$estimate_usable)
    expect_true(all(is.na(c(z$estimate, z$lower, z$upper, z$abs_error_bound))))
    expect_match(z$reason, "independent_verification")
  }
  good <- prob_wmax_exceeds(.5, a = 1, b = 1)
  expect_true(good$verified && good$estimate_usable)
  expect_true(good$numerical$check_in_bounds && good$numerical$check_scale)
  expect_identical(good$numerical$relative_limit, 1e-7)
  expect_true(good$lower <= good$estimate && good$estimate <= good$upper)
})

test_that("outward bounds still contain the true tail next to one", {
  # High-precision reference values evaluated at the exact binary inputs.
  for (case in list(
    list(x = prob_wmax_exceeds(1 - 2^-53, a = 1.5, b = 2),
         ref = .011731657404080182347),
    list(x = prob_wmax_exceeds(1 - 2^-52, a = 1, b = .5),
         ref = .013682266375394803087),
    list(x = prob_wmax_exceeds(1 - 2^-53, alpha = .2),
         ref = .000644290972057077024))) {
    z <- case$x
    expect_lte(z$lower_bound, case$ref)
    expect_gte(z$upper_bound, case$ref)
    if (z$estimate_usable) {
      expect_lte(z$lower, case$ref)
      expect_gte(z$upper, case$ref)
    } else expect_true(is.na(z$estimate))
  }
})

test_that("print withholds an estimate when the interval is malformed", {
  z <- prob_wmax_exceeds(.5, alpha = 1)
  expect_equal(z$estimate, log(2), tolerance = 1e-12)
  expect_match(paste(capture.output(print(z)), collapse = " "), "Verified: yes")
  for (pair in list(c(NA_real_, .8), c(.8, .7), c(.7, .8), c(-1, 1), c(.55, .75))) {
    z$lower <- pair[1]
    z$upper <- pair[2]
    lines <- trimws(capture.output(print(z)))
    expect_true(all(c("Verified: no", "Estimate: unavailable") %in% lines))
    expect_false(any(startsWith(lines, "Reported interval:")))
  }
  for (t in c(0, 1)) {
    edge <- prob_wmax_exceeds(t, alpha = 1, method = "monte_carlo", seed = NULL)
    expect_identical(edge$estimate, 1 - t)
    expect_identical(edge$method, "probability_boundary_identity")
  }
})
