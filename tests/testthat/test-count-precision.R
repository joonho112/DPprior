test_that("strict moments verify both variance components independently", {
  for (input in list(c(2,2.0001,1e-150,3.369337948048049*1e-298),
                     c(2,6,1e-150,1e-302),c(3,6,.1,.0007329320522355526))) {
    fit <- exact_K_moments(input[1],input[2],input[3],M=80L,M_verify=160L,strict=TRUE)
    expect_identical(fit$status,"converged")
    expect_lt(abs(fit$decomposition$between_alpha / input[4] - 1),1e-7)
    expect_identical(fit$var,sum(unlist(fit$decomposition)))
  }
  ref <- .dp_integrate_gamma(3L,6,.1)
  expect_true(.dp_count_reference_ok(ref,"legendre",3L,6,.1))
  broken <- ref
  broken$component_grid_error <- NULL
  expect_false(.dp_count_reference_ok(broken,"legendre",3L,6,.1))
  same_total <- ref
  same_total$between_alpha <- ref$between_alpha/2
  same_total$within_alpha <- ref$within_alpha + ref$between_alpha/2
  expect_false(.dp_component_agreement(same_total,ref,1e-10,1e-8))
})

test_that("when P1 rounds to one the logarithm preserves the complement", {
  skip_on_cran()
  for (input in list(c(2L,1,1e20), c(3L,1,1e15), c(3L,1,1e300),
                     c(500L,1,1e20), c(2L,1e-12,1e100), c(2L,1e-12,1e305))) {
    J <- as.integer(input[1])
    a <- input[2]
    b <- input[3]
    exact <- exact_K_moments(J,a,b,M=80L,M_verify=160L,strict=TRUE)
    lp <- log_pmf_K_marginal(J,a,b,compute_log_stirling(J),M=80L,M_verify=160L,strict=TRUE)
    expected <- -(a/b)*sum(1/seq_len(J-1L))
    for (value in c(exact$quadrature$audit$reported$log_p1, lp[[2L]])) {
      expect_lt(value,0)
      expect_lte(abs(value-expected),
                 max(1e-10*abs(expected),8*.Machine$double.eps*.Machine$double.xmin))
    }
  }
  expect_error(.dp_near_first_mass(2L,1,1e20,1e-16),"unresolved")
  expect_error(.dp_near_first_mass(2L,1,1e20,-1.01e-20),"unresolved")
  expect_identical(.dp_check_count_limits(2L,-20,-20-1e-14,1.5,.25),
                   "first_mass_uncertain")
})

test_that("first-mass evidence is required only where the analytic interval is applied", {
  for (a in c(1, 999, 1001, 5000, 9999)) {
    x <- .dp_integrate_gamma(2L, a, 1e10)
    expect_true(.dp_count_reference_ok(x, "legendre", 2L, a, 1e10))
    expect_identical(!is.null(x$first_mass_enclosure), a <= 999)
    if (a <= 999) {
      altered <- x
      altered$first_mass_enclosure$width <- 1
      expect_false(.dp_count_reference_ok(altered, "legendre", 2L, a, 1e10))
      x$first_mass_enclosure <- NULL
      expect_false(.dp_count_reference_ok(x, "legendre", 2L, a, 1e10))
    }
  }
})
