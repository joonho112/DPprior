test_that("tilted endpoint bounds cover the entire log PMF", {
  skip_on_cran()
  # Independent mode-centered integration on each k separately. Columns
  # following J, shape and rate are log masses at 1, J/2 and J respectively.
  cases <- list(
    c(100, 100, 1e-4, -912.6261641747097, -418.3507408429735, -.004999703265881061),
    c(500, 200, .1, -675.261115428557, -166.49280715305616, -52.361343362939635),
    c(500, 1, 1e4, -.00067883546599856, -2072.511450886081, -4596.297265195821),
    c(500, 10, 100, -.6494852818653452, -903.0889718391087, -2280.9806680042943),
    c(500, 54.2432515840017, .745977776925961,
      -107.029114549192, -24.591171396195755, -375.8814666465481)
  )
  for (v in .comparison_cases(cases, c(1L, 3L))) {
    J <- as.integer(v[1L])
    a <- v[2L]
    b <- v[3L]
    refs <- lapply(c("legendre", "chebyshev"), function(e) {
      x <- .dp_integrate_gamma(J, a, b, "pmf", e)
      expect_true(x$ok, info = x$reason)
      expect_lt(max(abs(x$log_pmf[1L + c(1L, J/2, J)] - v[4:6])), 1e-8)
      expect_lt(abs(x$log_p1 - v[4L]), 1e-9)
      expect_identical(x$log_pmf[1L], -Inf)
      expect_true(all(is.finite(x$log_pmf[-1L])))
      expect_lt(abs(sum(x$pmf) - 1), 1e-12)
      expect_true(x$panels <= 4096L && all(x$nodes <= 65536L))
      expect_true(all(diff(x$nodes) > 0))
      expect_identical(x$tail_certificate$method, "tilted_log_alpha")
      expect_length(x$log_error, J)
      expect_identical(x$log_p1_error, x$log_error[1L])
      expect_true(all(x$log_tail_error > 0 & x$log_tail_error < 1e-20))
      expect_true(all(x$log_error <= 1e-8 & x$log_error > 0))
      expect_equal(x$log_error, x$log_grid_error + x$log_tail_error +
                     x$log_rounding_error, tolerance = 0)
      edge <- exp(x$range)
      i <- seq_len(J-1L)
      expect_gt(a - b*edge[1L] - sum(edge[1L]/(edge[1L]+i)), 0)
      expect_lt(a - b*edge[2L] + sum(i/(edge[2L]+i)), 0)
      x
    })
    expect_true(all(refs[[1L]]$range != refs[[2L]]$range))
    expect_lt(max(abs(refs[[1L]]$log_pmf[-1L] - refs[[2L]]$log_pmf[-1L])), 1e-8)
  }
})

test_that("linear underflow does not discard the log integrand", {
  # P1 / b^3 tends to the integral of 12*x^2 / prod(x+1:4).
  # Partial fractions give the following limit. Near x=7, the Gamma
  # density itself is below the smallest representable positive double.
  b <- 1e-150
  truth <- 3*log(b) + log(88*log(2) - 54*log(3))
  for (e in c("legendre", "chebyshev")) {
    x <- .dp_integrate_gamma(5L, 3, b, "pmf", e)
    expect_true(x$ok)
    expect_identical(x$pmf[2L], 0)
    expect_lt(max(abs(c(x$log_pmf[2L], x$log_p1) - truth)), 1e-9)
    y <- .dp_integrate_gamma(2L, 1, 1e-100, "pmf", e)
    p <- 2.2968129363450304e-98
    expect_true(y$ok)
    expect_lt(abs(y$value[["variance"]]/p - 1), 1e-10)
    expect_lt(abs(y$log_pmf[3L]/(-p) - 1), 1e-10)
  }
})

test_that("tiny rates retain the tilted weight moments", {
  # High precision Gamma Laplace integrals for E(W_SB), Var(W_SB), Var(rho).
  for (v in list(
    c(2, 1e-15, 9.99999999999966e-16, 6.41505327377788e-29, 3.23601385845362e-29),
    c(.5, 1e-60, 1.77245385090552e-30, 1.03827942718003e-30, 9.52868139921522e-31),
    c(1, 1e-100, 2.29681293634503e-98, 1.38629436111989e-100, 1.12467028923762e-100)
  )) {
    for (e in c("legendre", "chebyshev")) {
      x <- .dp_integrate_gamma(2L, v[1L], v[2L], "weights", e)
      expect_true(x$ok)
      expect_lt(max(abs(x$value/v[3:5] - 1)), 1e-9)
    }
  }
  b <- 1e-310
  # b*exp(b)*E1(b) is asymptotic to b*(-log(b)-Euler's constant).
  x <- .dp_integrate_gamma(2L, 1, b, "weights", "legendre")
  expect_true(x$ok)
  expect_lt(abs(x$value[["mean"]]/(b*(-log(b)-.577215664901533)) - 1), 1e-9)
})

test_that("leading-power correction and concentrated Gamma limits are resolved", {
  for (e in c("legendre", "chebyshev")) {
    low <- .dp_integrate_gamma(2L, 1e-12, 1, "pmf", e)
    expect_true(low$ok)
    expect_gt(low$tail_certificate$correction, 0)
    expect_lt(abs(low$pmf[3L]/5.963473623232e-13 - 1), 1e-9)
    high <- .dp_integrate_gamma(100L, 1e12, 1e12, "pmf", e)
    expect_true(high$ok)
    expect_lt(abs(high$normalization - 1), 1e-12)
    expect_lt(abs(high$log_p1 + log(100)), 1e-9)
    for (a in c(1e-13, 1e13)) {
      z <- .dp_integrate_gamma(100L, a, 1, "pmf", e)
      expect_false(z$ok)
      expect_match(z$reason, "outside supported precision")
    }
  }
  grid <- .dp_gamma_panels(5L, 1, 1, "pmf", "legendre")
  grid$mid <- numeric(1500L)
  expect_error(.dp_gamma_pass(5L, 1, "pmf", "legendre", grid, 44L), "budget")
})
