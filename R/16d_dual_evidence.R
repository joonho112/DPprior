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

# A candidate with a smaller loss may satisfy the constraint and still fail a
# numerical check. The selected fit is then not known to be the best one.
# Results of 3.0.0 did not make this comparison and are read as they were.
.dp_unverified_better <- function(raw) {
  if (!identical(raw$mode, "dual_hard") ||
      .dp_v300_backend(raw)) return(NULL)
  best <- raw$constraint$optimality
  for (x in raw$computation$candidate_evaluations) {
    if (isTRUE(x$checks[["constraint_selected"]]$passed) && !isTRUE(x$selection_eligible) &&
        x$fresh_objective < best$selected_K_loss - best$tie_tolerance) {
      return(list(passed = FALSE, reason = "better_candidate_unverified",
                  candidate = x$id, K_loss = x$fresh_objective,
                  selected_K_loss = best$selected_K_loss))
    }
  }
  NULL
}

.dp_certify_dual <- function(raw) {
  if (!raw$mode %in% c("dual_hard", "dual_soft")) return(raw)
  .dp_dual_integration(raw)
  # A version cannot adjust a fit made by a later one.
  if (.dp_v300_backend(raw)) {
    producer <- raw$origin$parent$provenance$backend$package_version
    .dp_request_check(is.null(producer) || package_version(producer) <= "3.0.0",
                      "a count fit from the same or an earlier version")
  }
  if (!isTRUE(raw$verified) || !isTRUE(raw$usable)) return(raw)
  if (identical(raw$mode, "dual_hard")) .dp_check_dual_moments(raw)
  evidence <- .dp_unverified_better(raw) %||% .dp_dual_count_check(raw)
  raw$origin$independent_K <- evidence
  if (!evidence$passed) {
    raw$origin$original_verification <- raw$verification[c("passed", "reason")]
    raw$verification$passed <- FALSE
    raw$verification$reason <- evidence$reason
    raw$status <- "approximate"
    raw$verified <- raw$usable <- FALSE
    if ("converged" %in% names(raw)) raw$converged <- FALSE
    raw$message <- if (identical(evidence$reason, "better_candidate_unverified")) {
      paste("A candidate with a smaller count loss satisfied the constraint but",
            "failed numerical verification. Inspect origin$independent_K.")
    } else {
      paste("Independent K moment verification failed.",
            "Inspect origin$independent_K and retry at higher orders.")
    }
  }
  raw
}
