test_that("public KL verifies the induced log distribution before dropping metadata", {
  skip_on_cran()
  # Count-cell modes and integration in log(alpha), independently of GL.
  p <- c(1, numeric(99))
  x <- kl_divergence_K(p, .01, 1e-18, 100L, 160L)
  expect_lte(x, .01 * log1p(sum(1 / (1:99)) / 1e-18))
  expect_equal(x, .4306250649531521, tolerance = 1e-9)
  expect_equal(x, kl_divergence_K(c(0, p), .01, 1e-18, 100L, 160L))
  expect_equal(kl_divergence_K(rep(.01, 100), .01, 1e-18, 100L, 160L),
               2.7597136736402916, tolerance = 1e-9)
  expect_equal(kl_divergence_K(c(1, 0), 1, 1e-10, 2L),
               19.91462110747152, tolerance = 1e-9)
  expect_equal(kl_divergence_K(rep(.002, 500), 54.2432515840017,
                              .745977776925961, 500L, 160L),
               74.39171873927214, tolerance = 1e-9)
  expect_error(kl_divergence_K(p, 2, 1, 100L, 257L),
               class = "dpprior_marginal_verification_error")
})

test_that("forward calculations preserve names as inputs and reject unit-bearing parameters", {
  cases <- list(
    function(a, b) exact_K_moments(10L, a, b),
    function(a, b) pmf_K_marginal(10L, a, b, compute_log_stirling(10L)),
    function(a, b) mean_w1(a, b),
    function(a, b) prob_wsb_exceeds(.5, a, b),
    function(a, b) prob_wmax_exceeds(.5, a = a, b = b),
    function(a, b) DPprior_error_bounds(10L, a, b),
    function(a, b) a1_moment_error(10L, a, b),
    function(a, b) kl_divergence_K(rep(.1, 10), a, b, 10L),
    function(a, b) moments_with_jacobian(10L, a, b)
  )
  for (f in cases) {
    expect_error(f(structure(2, units = "u"), 1), class = "dpprior_type_error")
    expect_error(f(2, structure(1, units = "u")), class = "dpprior_type_error")
    rate <- if (.full_comparisons()) 1 else 8
    expect_no_error(f(c(shape = 2), c(rate = rate)))
  }
})

test_that("weights, count limits and KL inputs do not discard units or dimensions", {
  p <- rep(.1, 10)
  for (decorate in list(function(x) structure(x, units = "percent"),
                        function(x) structure(x, class = "units", units = "u"),
                        function(x) matrix(x, ncol = 1))) {
    for (fun in list(cdf_w1, density_w1, prob_w1_exceeds, prob_wsb_exceeds)) {
      expect_error(fun(decorate(.5), 2, 1), class = "dpprior_type_error")
    }
    expect_error(kl_divergence_K(decorate(p), 2, 1, 10), class = "dpprior_type_error")
    expect_error(kl_divergence_pmf(decorate(p), p), class = "dpprior_type_error")
    expect_error(kl_divergence_pmf(p, decorate(p)), class = "dpprior_type_error")
    expect_error(compute_log_stirling(decorate(10)), class = "dpprior_type_error")
  }
  # A logical NA and the usual vectorized boundaries remain supported.
  x <- c(-Inf, 0, .5, 1, Inf, NA_real_, NaN)
  for (fun in list(cdf_w1, density_w1, prob_w1_exceeds, prob_wsb_exceeds)) {
    expect_true(is.na(fun(NA, 2, 1)))
    expect_length(fun(numeric(), 2, 1), 0)
    expect_identical(fun(x, 2, 1), fun(stats::setNames(x, letters[1:7]), 2, 1))
  }
  q <- pmf_K_marginal(10L, 2, 1, compute_log_stirling(10L), M_verify = 160L, strict = TRUE)
  expect_lt(kl_divergence_K(q, 2, 1, 10L), 1e-10)
})
