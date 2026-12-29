test_that("a strictly feasible verified K target can retry above machine epsilon", {
  skip_on_cran()
  f <- DPprior_a2_newton(50L, 5, 10)
  mu <- f$achieved$K$mean - 5.82e-8
  v <- f$achieved$K$variance + 1.067e-7
  parent <- DPprior_a2_newton(50L, mu, v, a0 = f$a, b0 = f$b)
  exact <- DPprior_a2_newton(50L, mu, v, a0 = f$a, b0 = f$b,
                            tol_F = 1e-12, tol_rel = 1e-12)
  expect_true(parent$verified && parent$usable && exact$verified && exact$usable)
  tail <- function(fit) exp(-fit$a * log1p(log(2) / fit$b))
  for (sign in c(1, -1)) {
    cap <- tail(f) + sign * 5e-6
    y <- DPprior_dual_hard(parent, list(
      metric = "wsb_tail", threshold = .5, relation = "<=", bound = cap
    ))
    expect_true(y$verified && y$usable && y$constraint$satisfied)
    expect_gt(sign * (cap - tail(exact)), y$constraint$tolerance$effective)
    expect_identical(y$constraint$active, sign < 0)
    expect_identical(y$status, if (sign < 0) "boundary" else "converged")
    if (sign > 0) {
      expect_lt(y$constraint$optimality$selected_K_loss, 1e-14)
      expect_lt(y$constraint$residual, -y$constraint$tolerance$effective)
      attempts <- Filter(function(a) a$method == "K_only_L-BFGS-B", y$computation$attempts)
      expect_true(any(vapply(attempts, function(a) a$exit_code == 0, logical(1))))
    }
  }
})
