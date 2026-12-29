test_that("both count paths retain the squared failure kernel near shape two", {
  skip_on_cran()
  # q_i = i/(i+alpha), x = i*b. For a Gamma mixing law,
  # f_i = E[q_i] = x^a exp(x) Gamma(1-a,x), g_i = E[q_i^2] = x+(1-a-x)*f_i.
  # At J=2 the components are f_1-g_1 and g_1-f_1^2. For J=3 use
  # E[q_1*q_2] = 2*f_1-f_2. References computed at 220+ decimal digits.
  # Scale tiny mantissas separately to avoid decimal parser underflow.
  cases <- list(
    c(2, 2,      1e-150, 1e-150,                3.428105482842051 * 1e-298),
    c(2, 2.0001, 1e-150, 9.999000099989995e-151, 3.369337948048049 * 1e-298),
    c(2, 2.001,  1e-150, 9.990009990009988e-151, 2.896478733830495 * 1e-298),
    c(2, 2.01,   1e-50,  9.900990099009902e-51,  6.62211400385137e-99),
    c(2, 6,      1e-150, 2e-151,                1e-302),
    c(3, 2.0001, 1e-150, 2.999700029996999e-150, 3.028232601410719 * 1e-297),
    c(3, 6,      .1,     .05540258458248079,    .0007329320522355526)
  )
  keys <- c("within_alpha", "between_alpha")
  for (engine in c("legendre", "chebyshev")) {
    for (what in c("moments", "pmf")) {
      for (v in cases) {
        x <- .dp_integrate_gamma(as.integer(v[1]), v[2], v[3], what, engine)
        expect_true(x$ok, info = x$reason)
        observed <- unlist(x[keys])
        expect_lt(max(abs(observed / v[4:5] - 1)), 1e-10)
        expect_identical(names(x$component_error), keys)
        expect_identical(x$component_error, x$component_grid_error +
                           x$component_rounding_error + x$component_tail_error)
        expect_true(all(x$component_grid_error >= 0 & x$component_tail_error > 0 &
                        x$component_rounding_error > 0))
        expect_lt(max(x$component_error / observed), 1e-8)
      }
    }
  }
})

test_that("component grid error uses the last two passes for each component", {
  keys <- c("within_alpha", "between_alpha")
  for (engine in c("legendre", "chebyshev")) {
    v <- .dp_integrate_gamma(2L, 2.0001, 1e-150, "moments", engine)
    g <- .dp_gamma_panels(2L, 2.0001, 1e-150, "moments", engine)
    expect_lt(g$range[1L], 0)
    orders <- if (engine == "legendre") c(16L, 28L, 44L) else c(24L, 40L, 64L)
    prev <- .dp_gamma_pass(2L, 2.0001, "moments", engine, g, orders[length(v$nodes)-1L])
    expect_identical(v$component_grid_error, 4 * abs(unlist(v[keys]) - unlist(prev[keys])))
    # Shape a=b=1e12 has a narrow peak and a small, positive between
    # component. The shift term and raw moment tail must survive centering.
    high <- .dp_integrate_gamma(2L, 1e12, 1e12, "moments", engine)
    expect_true(high$ok)
    expect_gt(high$component_tail_error[2L], high$omitted_mass * high$deficit^2)
    expect_gt(high$component_rounding_error[2L], .Machine$double.eps *
                high$deficit * sqrt(high$between_alpha))
    expect_lt(abs(high$between_alpha / 6.25e-14 - 1), 1e-7)
    # The endpoint J=1 is a structural zero. Numerical underflow is not.
    one <- .dp_integrate_gamma(1L, 1, 1, "moments", engine)
    expect_true(one$ok)
    expect_identical(unname(one$component_error), c(0, 0))
    low <- .dp_integrate_gamma(2L, 1, 1e-310, "moments", engine)
    expect_true(low$ok)
    expect_lt(abs(low$between_alpha / 1e-310 - 1), 1e-7)
    expect_gt(low$component_rounding_error[2L], 0)
    expect_gt(low$component_tail_error[2L], 0)
  }
})
