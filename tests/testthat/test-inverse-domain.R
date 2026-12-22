test_that("Bernoulli inversion separates nonidentification from impossible moments", {
  status <- function(mu, v) .dp_inverse_domain(2L, mu, v)$status
  expect_identical(status(1.3, .21), "nonidentifiable")
  expect_identical(status(1.4, .24), "nonidentifiable")
  expect_identical(status(1.4, .21), "infeasible")
  v <- (1.3 - 1) * (2 - 1.3)
  expect_identical(status(1.3, v + 63 * .Machine$double.eps), "nonidentifiable")
  expect_identical(status(1.3, v + 65 * .Machine$double.eps), "infeasible")
  expect_identical(status(1.3, .21 + 2e-14), "infeasible")
  expect_identical(status(1.3, .21 + 5e-13), "infeasible")
  for (mu in c(1 + 1e-15, 2 - 1e-15)) {
    expect_identical(status(mu, 0), "infeasible")
    expect_identical(status(mu, -1e-16), "infeasible")
  }
  x <- tryCatch(DPprior_fit(2, 1.3, .21), error = identity)
  expect_s3_class(x, "dpprior_nonidentifiable_error")
  expect_identical(x$status, "nonidentifiable")
  expect_identical(x$requested, list(J = 2L, mu_K = 1.3, var_K = .21))
  expect_identical(x$code, x$domain$code)
  expect_match(x$reason, "Bernoulli")
  expect_false(x$verified)
  expect_false(x$usable)
  expect_null(x$result)
  expect_error(DPprior_fit(2, 1.4, .21), class = "dpprior_infeasible_error")
  expect_error(DPprior_fit(2, 1.4, confidence = "low"),
               class = "dpprior_moment_feasibility_error")
  expect_error(DPprior_fit(2, 1.4, 0), class = "dpprior_moment_target_error")
  expect_error(DPprior_fit(2, 1.4, cv_K = sqrt(.24) / 1.4),
               class = "dpprior_nonidentifiable_error")

  # J=2 is a regular forward model for known a and b.
  pmf <- pmf_K_marginal(2, 1, 1, compute_log_stirling(2),
                        M_verify = 160L, strict = TRUE)
  expect_identical(attr(pmf, "marginal_metadata")$status, "converged")
  expect_lt(abs(pmf[[2L]] - .596347362323194), 1e-10)
})


test_that("a finite positive Gamma opens both variance endpoints for J >= 3", {
  domain <- .dp_assert_inverse(50L, 5, 3.5)
  expect_identical(domain$status, "interior")
  expect_identical(domain$upper, 180)
  expect_lt(abs(domain$lower - 3.22179466923624), 1e-13)
  expect_lte(domain$lower_interval[[1L]], 3.22179466923624)
  expect_gte(domain$lower_interval[[2L]], 3.22179466923624)
  expect_lt(diff(domain$lower_interval), 1e-10)
  # A decimal approximation does not encode an exact fixed-alpha target.
  expect_identical(.dp_inverse_domain(50, 5, 3.221794669)$status, "infeasible")
  expect_identical(.dp_inverse_domain(50, 5, domain$lower)$status, "boundary_uncertain")
  expect_identical(.dp_inverse_domain(50, 5, domain$lower - 5e-9)$status, "infeasible")
  expect_identical(.dp_inverse_domain(50, 5, domain$lower + 5e-9)$status, "interior")
  expect_error(.dp_assert_inverse(50, 5, domain$lower),
               class = "dpprior_boundary_uncertain_error")
  expect_error(.dp_assert_inverse(50, 5, 180), class = "dpprior_boundary_limit_error")
  expect_error(.dp_assert_inverse(50, 5, 181), class = "dpprior_moment_feasibility_error")
  expect_error(.dp_assert_inverse(50, 5, 3), class = "dpprior_infeasible_error")
  expect_identical(.dp_inverse_domain(50, 5.1, 184.09)$status, "boundary_limit")
  expect_identical(.dp_inverse_domain(50, 1.3, 14.61)$status, "boundary_limit")
  expect_identical(.dp_inverse_domain(50, 1 + 1e-15, 0)$status, "infeasible")
  expect_identical(.dp_inverse_domain(3, 11 / 6, 17 / 36)$status, "boundary_uncertain")
  for (v in c(3.2225, 3.5, 10, 90)) {
    expect_identical(.dp_inverse_domain(50, 5, v)$status, "interior")
  }
  expect_identical(.dp_inverse_domain(50, 2, 38.4)$status, "interior")
  expect_identical(.dp_inverse_domain(100, 6.5, 4.5245)$status, "interior")
})


test_that("the profile brackets the root near either mean endpoint", {
  J <- 500L
  i <- seq_len(J - 1L)
  for (mu in c(1 + .Machine$double.eps, 2, 150, 498, 500 - 2^-44)) {
    x <- .dp_inverse_domain(J, mu, 1)
    bounds <- x$alpha_bracket
    expect_true(all(is.finite(bounds) & bounds > 0))
    expect_lt(bounds[[1L]], bounds[[2L]])
    if (mu < J / 2) {
      expect_lte(sum(bounds[[1L]] / (bounds[[1L]] + i)), mu - 1)
      expect_gte(sum(bounds[[2L]] / (bounds[[2L]] + i)), mu - 1)
    } else {
      expect_gte(sum(i / (bounds[[1L]] + i)), J - mu)
      expect_lte(sum(i / (bounds[[2L]] + i)), J - mu)
    }
  }
  expect_gt(x$alpha, 1e15)
  expect_error(.dp_inverse_domain(50, 5, NA_real_), class = "dpprior_missing_error")
  expect_error(.dp_inverse_domain(50, 5, Inf), class = "dpprior_nonfinite_error")
  expect_error(.dp_inverse_domain(50, 5, c(1, 2)), class = "dpprior_length_error")
  expect_error(.dp_inverse_domain(50.5, 5, 1), class = "dpprior_integer_error")
})
