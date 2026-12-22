# Search may evaluate many quadrature approximations. Only the chosen solution
# can become a public decision. Certify both of its actual snapshots without
# replacing the objective or relabelling a rejected Laguerre calculation.
.dp_dual_count_check <- function(raw) {
  v <- raw$verification
  selected <- v$selected_snapshot
  verifier <- v$verifier_snapshot
  settings <- v$settings
  atol <- min(1e-10, settings$verification_abs_tol)
  rtol <- min(1e-8, settings$verification_rel_tol)
  fit <- tryCatch(
    exact_K_moments(raw$J, raw$parameters$a, raw$parameters$b,
                    M = selected$M, M_verify = verifier$M, strict = TRUE),
    dpprior_marginal_convergence_error = identity
  )
  if (inherits(fit, "condition")) {
    return(list(passed = FALSE, reason = "independent_count_unresolved",
                failure = conditionMessage(fit)))
  }
  q <- fit$quadrature
  ref <- q$audit$independent
  moments <- function(k) c(mean = k$mean, variance = k$variance)
  first <- moments(selected$achieved$K)
  second <- moments(verifier$achieved$K)
  agrees <- function(x) {
    .dp_verify_numeric(x, ref$value[1:2], ref$error[1:2], atol, rtol) &&
      .dp_small_variance_ok(x[[2L]], ref$value[[2L]])
  }
  tests <- c(achieved = agrees(moments(raw$achieved$K)),
             selected = agrees(first), verifier = agrees(second),
             stable = .dp_verify_numeric(first, second, c(0, 0), atol, rtol))
  list(passed = all(tests), tests = tests, abs_tol = atol, rel_tol = rtol,
       reason = if (all(tests)) "independent_count_agreement" else "independent_count_disagreement",
       engine = q$engine, audit = q$audit)
}

.dp_certify_dual <- function(raw) {
  if (!raw$mode %in% c("dual_hard", "dual_soft") ||
      !isTRUE(raw$verified) || !isTRUE(raw$usable)) return(raw)
  evidence <- .dp_dual_count_check(raw)
  raw$origin$independent_K <- evidence
  if (!evidence$passed) {
    raw$origin$original_verification <- raw$verification[c("passed", "reason")]
    raw$verification$passed <- FALSE
    raw$verification$reason <- evidence$reason
    raw$status <- "approximate"
    raw$verified <- raw$usable <- FALSE
    if ("converged" %in% names(raw)) raw$converged <- FALSE
    raw$message <- paste("Independent K moment verification failed.",
                         "Inspect origin$independent_K and retry at higher orders.")
  }
  raw
}
