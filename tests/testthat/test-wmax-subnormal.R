test_that("subnormal maximum-weight tails enclose independent 90-digit values", {
  # Divide by 2^-1074 before comparing, to retain fractional oracle units.
  # Reference: (1-t)^a * 2F1(1,a;a+1;1-t), exact binary64 t and a.
  u <- .Machine$double.xmin * .Machine$double.eps
  skip_if(u == 0, "Subnormals flushed to zero")
  examples <- rbind(
    c(.5, 1042.75, 5102721493.74275955),
    c(.5, 1051.49, 11934470.3141118409),
    c(.5, 1051.73, 10105458.9767345124),
    c(.75, 0x1.053bcef2fbp+9, 748596737.958580295)
  )
  for (i in seq_len(nrow(examples))) {
    ref <- examples[i, 3]
    z <- prob_wmax_exceeds(examples[i, 1], alpha = examples[i, 2])
    if (i %in% c(1, 4)) expect_true(z$estimate_usable)
    if (!z$estimate_usable) {
      expect_false(z$verified)
      next
    }
    expect_lte(z$lower / u, ref)
    expect_gte(z$upper / u, ref)
    expect_lte(z$numerical$independent_lower / u, ref)
    expect_gte(z$numerical$independent_upper / u, ref)
    expect_lte(abs(z$estimate / u - ref), z$abs_error_bound / u)
    expect_lte(abs(z$estimate / u - ref) / ref, 1e-7)
  }
  expect_false(prob_wmax_exceeds(.5, alpha = 1060)$estimate_usable)
  expect_equal(prob_wmax_exceeds(.5, alpha = 1)$estimate, log(2), tolerance = 1e-12)
  expect_true(prob_wmax_exceeds(.5, a = 1, b = 2)$estimate_usable)
})
