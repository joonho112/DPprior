test_that("KL exact ties prefer a successful optimizer without widening the minimum", {
  attempt <- function(kl, exit = 0L, stage = "optimizer", error = NULL) {
    list(stage = stage, exit_code = exit, error = error, candidate_objective = kl)
  }
  pick <- function(p, f, start = 2) {
    .a2_kl_select_candidate(list(
      primary = p, fallback = f,
      initialization = attempt(start, stage = "initialization")
    ))
  }
  expect_identical(pick(attempt(0, 52L), attempt(0), 0), "fallback")
  expect_identical(pick(attempt(1, NA_integer_), attempt(1)), "fallback")
  expect_identical(pick(attempt(1, error = "failure"), attempt(1)), "fallback")
  expect_identical(pick(attempt(1), attempt(1), 1), "primary")
  expect_identical(pick(attempt(1, 52L), attempt(1, 1L), 1), "primary")
  expect_identical(pick(attempt(1, 52L), attempt(1 + .Machine$double.eps)), "primary")
  expect_identical(pick(attempt(1), attempt(1), 0), "initialization")
  expect_identical(pick(attempt(NaN), attempt(1)), "fallback")
  expect_identical(pick(attempt(Inf), attempt(NA_real_), Inf), "initialization")
  expect_false(.a2_kl_optimizer_succeeded(attempt(0, stage = "initialization")))
  expect_false(.a2_kl_optimizer_succeeded(attempt(0, error = "failure")))
})

# Reproduce the exact same candidate from both optimizers independently of
# platform-specific line search termination. All PMFs and checks are real.
kl_tie_fit <- function(J, target, fallback_exit = 0L) {
  local_mocked_bindings(
    .a2_kl_run_lbfgsb = function(par, fn, ...) {
      list(par = par, value = fn(par), convergence = 52L,
           counts = c("function" = 1L), message = "line search failed")
    },
    .a2_kl_run_nlminb = function(par, fn, ...) {
      list(par = par, objective = fn(par), convergence = fallback_exit,
           evaluations = c("function" = 1L), iterations = 1L, message = "fallback")
    },
    .package = "DPprior"
  )
  DPprior_a2_kl(J, target, method = "pmf")
}

test_that("a tied nlminb success retains the verified large-J distribution", {
  skip_on_cran()
  J <- 500L
  logS <- compute_log_stirling(J)
  for (ab in list(c(200, .1), c(150, .05), c(300, 1))) {
    lp <- log_pmf_K_marginal(J, ab[1], ab[2], logS, M_verify = 160L, strict = TRUE)
    p <- exp(as.numeric(lp))
    x <- kl_tie_fit(J, p / sum(p))
    expect_identical(x$status, "converged")
    expect_true(x$verified && x$usable && x$verification$passed)
    expect_lt(x$residuals$distribution$kl, 1e-12)
    expect_lt(max(abs(log(c(x$a, x$b) / ab))), 1e-8)
    expect_identical(x$integration$selected, "log-gamma-legendre")
    expect_identical(x$integration$verifier, "log-gamma-chebyshev")
    cpt <- x$computation
    expect_identical(cpt$used$controls$selection_tolerance, 0)
    expect_identical(cpt$resources$selected_source_candidate, "fallback")
    expect_identical(cpt$termination$source, "fallback_optimizer")
    expect_true(cpt$fallback$used && x$provenance$is_fallback)
    expect_identical(cpt$fallback$selected_attempt_id, cpt$selected_attempt_id)
    opt <- Filter(function(a) a$stage != "initialization", cpt$attempts)
    expect_identical(vapply(opt, function(a) a$exit_code, integer(1)), c(52L, 0L))
    expect_identical(vapply(opt, function(a) a$selected, logical(1)), c(FALSE, TRUE))
    expect_identical(opt[[1]]$candidate_objective, opt[[2]]$candidate_objective)
    expect_identical(cpt$selected_attempt_id, opt[[2]]$id)
    expect_true(.dpprior_validate_object(x, collect = TRUE)$valid)
    bad <- x
    bad$computation$selected_attempt_id <- opt[[1]]$id
    expect_false(.dpprior_validate_object(bad, collect = TRUE)$valid)
    bad <- x
    bad$integration$verifier_log_pmf <- NULL
    expect_false(.dpprior_validate_object(bad, collect = TRUE)$valid)
  }
})

test_that("a KL tie cannot supply missing optimizer or adequacy evidence", {
  skip_on_cran()
  J <- 20L
  p <- pmf_K_marginal(J, 1, 1, compute_log_stirling(J),
                      M_verify = 160L, strict = TRUE)[-1L]
  failed <- kl_tie_fit(J, p, fallback_exit = 1L)
  expect_identical(failed$status, "approximate")
  expect_false(failed$verified)
  expect_false(failed$usable)
  expect_false(failed$diagnostics$optim$optimizer_converged)

  sparse <- numeric(J)
  sparse[c(3L, 16L)] <- .5
  poor <- kl_tie_fit(J, sparse)
  expect_true(poor$computation$fallback$used)
  expect_true(poor$diagnostics$optim$optimizer_converged)
  expect_false(poor$verification$components$pmf_adequacy$passed)
  expect_identical(poor$status, "approximate")
  expect_false(poor$verified)
  expect_false(poor$usable)
})

test_that("native KL optimizer labels must identify their owning attempt", {
  skip_on_cran()
  J <- 20L
  p <- pmf_K_marginal(J, 1, 1, compute_log_stirling(J),
                      M_verify = 160L, strict = TRUE)[-1L]
  fit <- kl_tie_fit(J, p)
  fields <- c("selected_source_candidate", "selected_source_method")
  for (drop in list(fields[1], fields[2], fields)) {
    bad <- fit
    bad$computation$resources[drop] <- NULL
    expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
  }
  for (field in fields) {
    bad <- fit
    bad$computation$resources[[field]] <- if (field == fields[1]) "primary" else "L-BFGS-B"
    expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
  }
  bad <- fit
  winner <- match(fit$computation$selected_attempt_id,
                  vapply(fit$attempts, function(a) a$id, character(1)))
  bad$computation$attempts[[winner]]$exit_code <- 52L
  bad$attempts <- bad$computation$attempts
  expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
})


test_that("selecting a recovered KL initializer retains its actual backend", {
  skip_on_cran()
  # Force a worse optimizer candidate without replacing the initializer,
  # objective, schema validator or decision rule.
  worse <- function(primary) function(par, fn, ...) {
    point <- par + c(.3, .3)
    if (primary) {
      list(par = point, value = fn(point), convergence = 0L,
           counts = c("function" = 1L), message = "worse")
    } else {
      list(par = point, objective = fn(point), convergence = 0L,
           evaluations = c("function" = 1L), iterations = 1L, message = "worse")
    }
  }
  local_mocked_bindings(
    .a2_kl_run_lbfgsb = worse(TRUE), .a2_kl_run_nlminb = worse(FALSE),
    .package = "DPprior"
  )
  fit <- DPprior_a2_kl(50L, rep(1 / 50, 50L), method = "pmf")
  res <- fit$computation$resources
  expect_identical(res$selected_source_candidate, "initialization")
  expect_identical(res$initialization_method, "A2-MN+profile")
  expect_identical(res$selected_source_method, "initialization:A2-MN+profile")
  expect_identical(fit$status, "approximate")
  expect_false(fit$verified)
  expect_false(fit$usable)
  expect_false(fit$diagnostics$optim$optimizer_converged)
  expect_true(.dpprior_validate_object(fit, collect = TRUE)$valid)
  for (label in c("initialization:A2-MN", "initialization:A2-MN+NM")) {
    bad <- fit
    bad$computation$resources$selected_source_method <- label
    expect_error(.dpprior_validate_object(bad), class = "dpprior_schema_error")
  }
})
