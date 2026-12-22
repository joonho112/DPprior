test_that("scaled verification retains representable narrow fixed-alpha tails", {
  # At t=.5, use the positive series divided by 2^-alpha.
  # Truncation error after k=100 is at most 2^-100.
  for (a in c(20, 50, 100, 500, 1000)) {
    k <- 0:100
    ref <- 2^(-a) * sum(2^(-k) * a / (a + k))
    z <- prob_wmax_exceeds(.5, alpha = a)
    expect_true(z$verified && z$estimate_usable)
    expect_lte(abs(z$estimate / ref - 1), 1e-10)
    expect_lte(z$abs_error_bound / ref, 1e-7)
    expect_lte(z$lower, ref)
    expect_gte(z$upper, ref)
  }
  expect_true(prob_wmax_exceeds(.5, alpha = 1e-200)$estimate_usable)
  x <- prob_wmax_exceeds(.5, alpha = 1060)
  expect_false(x$estimate_usable)
  expect_true(is.na(x$estimate))
})
