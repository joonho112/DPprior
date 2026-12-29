test_that("large-shape archives replay the original log-weight normalization", {
  # Recreate the historical arithmetic locally. A frozen finite-difference
  # gradient from a different BLAS build need not be bitwise portable.
  for (a in c(3, 171, 172, 439523.2257)) {
    J <- 50L
    b <- a / 1.25
    M <- 160L
    nodes <- gauss_laguerre_nodes(M, alpha_param = a - 1)
    w <- exp(nodes$weights_log - logsumexp_vec(nodes$weights_log))
    alpha <- nodes$nodes / b
    m <- mean_K_given_alpha(J, alpha)
    center <- .quadrature_weighted_sum(w, m)
    v <- .quadrature_weighted_sum(w, var_K_given_alpha(J, alpha)) +
      .quadrature_weighted_sum(w, (m - center)^2)
    current <- build_gamma_quadrature(a, b, M)
    expect_identical(.dp_v20_moments(J, a, b, M), list(mean = center, var = v))
    expect_identical(build_gamma_quadrature(a, b, M), current)
  }
})

test_that("2.0.0 Newton records without result/2 evidence remain read-only", {
  skip_on_cran()
  # Binary saveRDS(..., version = 3) from an isolated DPprior 2.0.0:
  # DPprior_a2_newton(50L, 5, 10, M = 40L)
  # DPprior_fit(50L, mu_K = 5, confidence = "low", check_diagnostics = FALSE)
  soft <- list(metric = "wsb_tail", threshold = .5, relation = "target", value = .25)
  hard <- list(metric = "wsb_tail", threshold = .5, relation = "<=", bound = .9)
  for (file in c("v20-newton-m40.rds", "v20-wrapper-low.rds")) {
    old <- readRDS(test_path("fixtures", file))
    original <- serialize(old, NULL)
    expect_true(old$verified && old$usable)
    expect_identical(upgrade_DPprior_object(old), old)
    row <- as.data.frame(old)
    expect_identical(row$scope, "history_only")
    expect_false(row$usable || row$verified || row$complete)
    expect_true(row$recorded_usable && row$recorded_verified)
    expect_identical(row$a, old$parameters$a)
    expect_identical(row$b, old$parameters$b)
    expect_false(.dp_parent_ready(old))
    diagnostic <- DPprior_diagnostics(old)
    expect_identical(as.data.frame(diagnostic)$scope, "conditional_only")
    expect_false(diagnostic$verified || diagnostic$usable)
    expect_error(DPprior_dual_soft(old, soft, .3), class = "dpprior_dual_soft_invalid_input")
    expect_error(DPprior_dual_hard(old, hard), class = "dpprior_dual_fit_error")
    expect_error(.dp_tag_request(old, FALSE, 80L, NULL), class = "dpprior_schema_error")
    bad <- old
    bad$provenance$backend$package_version <- "3.0.0"
    expect_error(as.data.frame(bad), class = "dpprior_schema_error")
    bad <- old
    bad$verification$verifier_snapshot$achieved$K$mean <- 6
    expect_error(upgrade_DPprior_object(bad), class = "dpprior_schema_error")
    expect_identical(serialize(old, NULL), original)
  }
})


test_that("historical replay binds both orders to the original parameters", {
  raw <- unclass(readRDS(test_path("fixtures", "v20-newton-m40.rds")))
  for (key in c("selected_snapshot", "verifier_snapshot")) {
    changed <- raw
    changed$verification[[key]]$achieved$K$variance <- 9.99
    expect_error(.dp_check_native_integrals(changed), class = "dpprior_schema_error")
  }
  raw$parameters$b <- 2 * raw$parameters$b
  expect_error(.dp_check_native_integrals(raw), class = "dpprior_schema_error")
})
