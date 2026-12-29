# Validation path for calibrations whose evidence cannot be represented
# in result/1. Do not remove verification data to feed a v1 consumer.
# No result/2 extension could have been produced by 2.0.0. Check the
# producer of the calculation itself, never the version of an input parent.
.dp_require_v2_producer <- function(raw) {
  v <- raw[["provenance"]][["backend"]][["package_version"]]
  .dpprior_schema_require(
    .dpprior_schema_is_scalar_character(v) &&
      isTRUE(package_version(v, strict = FALSE) > "2.0.0"),
    "request_authority", "result.provenance.backend.package_version",
    "a producer newer than DPprior 2.0.0 for a result/2 record")
}

.dp_validate_result_v2 <- function(x) {
  raw <- unclass(x)
  .dpprior_schema_require(!anyDuplicated(names(raw)), "duplicate_names",
                          "result", "unique top-level names")
  tryCatch({
    .dp_require_v2_producer(raw)
    if ("boundary_review" %in% names(raw)) .dp_validate_direct_boundary(x) else
    if ("origin" %in% names(raw)) .dp_validate_origin(x) else
    if ("request_state" %in% names(raw)) .dp_validate_request(x) else
    if (.dp_is_profile(raw)) .dp_validate_profile(x) else .dp_validate_integration(x)
  },
    error = function(e) {
      if (inherits(e, "dpprior_schema_error")) stop(e)
      .dpprior_schema_fail(
      "calibration_validation", "result.verification",
      "a replayable request and complete verification", conditionMessage(e))
    })
}

# A single-entry cache is keyed by the complete validated numerical
# request and the saved solution, whose accuracy is calculated again here.
.dp_replay_profile <- local({
  key <- value <- NULL
  function(request, recorded) {
    recorded <- recorded[c("a", "b", "trace", "cost")]
    if (!identical(list(request, recorded), key)) {
      fresh <- do.call(.dp_profile_solve, c(request, list(recorded = recorded)))
      if (!isTRUE(fresh$ok)) return(fresh)
      key <<- list(request, recorded)
      value <<- fresh
    }
    value
  }
})

.dp_validate_profile <- function(x) {
  raw <- unclass(x)
  check <- function(ok, field, detail) {
    .dpprior_schema_require(ok, "profile_authority", paste0("result.", field), detail)
  }
  check(identical(class(x), .dpprior_result_classes("a2_moment", "fit")),
        "class", "the canonical fit class vector")
  history <- raw[["inverse", exact = TRUE]]
  .dpprior_schema_exact_names(history,
    c("request", "original", "trigger", "previous", "controls", "backend"), "result.inverse")
  req <- history$request
  .dpprior_schema_exact_names(req, c("J", "mu_K", "var_K", "M", "M_verify",
      "tol_F", "tol_rel", "verification_abs_tol", "verification_rel_tol"),
      "result.inverse.request")
  check(all(vapply(req, .dpprior_schema_is_finite_scalar, logical(1))),
        "inverse.request", "finite scalar controls without attributes")
  check(is.integer(req$J) && is.integer(req$M) && is.integer(req$M_verify) &&
          req$J >= 3L && req$J <= 500L && req$M >= 10L && req$M <= 256L &&
          req$M_verify >= .a2_required_verification_order(req$M) && req$M_verify <= 512L &&
          req$tol_F > 0 && req$tol_F <= 1e-8 &&
          req$tol_rel >= 0 && req$tol_rel <= 1e-8 &&
          req$verification_abs_tol >= 0 && req$verification_abs_tol <= 1e-10 &&
          req$verification_rel_tol >= 0 && req$verification_rel_tol <= 1e-8,
        "inverse.request", "supported independent orders and capped tolerances")
  .dp_assert_inverse(req$J, req$mu_K, req$var_K)
  .dpprior_schema_validate_plain_record_value(history$controls, "result.inverse.controls")
  ctrl <- history$controls
  check(ctrl$max_iter >= 20L && is.logical(ctrl$damping) && length(ctrl$damping) == 1L &&
          .dpprior_schema_is_finite_scalar(ctrl$tol_step) && ctrl$tol_step > 0 &&
          identical(ctrl, .a2_schema_controls(ctrl$max_iter, ctrl$damping, TRUE, ctrl$tol_step)),
        "inverse.controls", "permitted Newton and fallback settings")
  .dpprior_schema_validate_scalar_character(history$trigger, "inverse.trigger")
  check(history$trigger %in% c("solver_did_not_converge",
    "selected_residual_tolerance_not_met", "verification_residual_tolerance_not_met",
    "quadrature_order_disagreement", "independent_evidence_missing",
    "independent_quadrature_disagreement", "independent_auxiliary_failed",
    "independent_target_residual", "variance_floor_unresolved"), "inverse.trigger",
    "a known fallback reason")
  check(is.list(history$previous) && !is.object(history$previous) &&
          length(history$previous) %in% 1:2, "inverse.previous", "earlier optimizer attempts")
  for (i in seq_along(history$previous)) {
    a <- history$previous[[i]]
    .dpprior_schema_exact_names(a, c("method","reason","iterations","exit","elapsed","candidate"),
                                "result.inverse.previous")
    .dpprior_schema_validate_scalar_character(a$reason, "result.inverse.previous.reason")
    check((is.null(a$elapsed) || (.dpprior_schema_is_finite_scalar(a$elapsed) && a$elapsed >= 0)) &&
            (is.null(a$iterations) || (.dpprior_schema_is_finite_scalar(a$iterations) &&
               a$iterations >= 0 && a$iterations == floor(a$iterations))) &&
            (is.null(a$exit) || .dpprior_schema_is_finite_scalar(a$exit)) &&
            (is.null(a$candidate) || (is.numeric(a$candidate) &&
                identical(names(a$candidate), c("log_shape", "log_rate", "shape", "rate")) &&
                all(is.finite(a$candidate)) && all(a$candidate[3:4] > 0))) &&
            identical(a$method, c("scaled_log_newton", "nelder_mead_log")[[i]]) &&
            all(vapply(a, function(z) is.null(z) || (!is.object(z) &&
              is.atomic(z) && is.null(dim(z))), logical(1))),
          "inverse.previous", "plain prior attempt summaries in solver order")
  }
  original <- history$original
  .dpprior_schema_exact_names(original, setdiff(names(formals(.dp_run_newton)), "verbose"),
    "result.inverse.original")
  check(all(vapply(original, function(z) is.null(z) || .dpprior_schema_is_finite_scalar(z) ||
                         identical(z, TRUE) || identical(z, FALSE), logical(1))),
        "inverse.original", "plain numerical inputs and flags")
  # The solver forms a two-component vector. R promotes mixed integer
  # and double inputs together, while preserving the original request.
  pair <- c(original$mu_K, original$var_K)
  effective <- list(J = original$J, mu_K = pair[[1L]], var_K = pair[[2L]],
    M = original$M, M_verify = if (is.null(original$M_verify))
      .a2_required_verification_order(original$M) else as.integer(original$M_verify),
    tol_F = min(original$tol_F, 1e-8), tol_rel = min(original$tol_rel, 1e-8),
    verification_abs_tol = min(original$verification_abs_tol, 1e-10),
    verification_rel_tol = min(original$verification_rel_tol, 1e-8))
  check(identical(req, effective), "inverse.request", "the effective controls derived from the original request")
  # The earlier attempts failed. Where they stopped, and sometimes why, can
  # differ between computers, so they are not repeated. They must be possible
  # for the recorded settings and explain why the profile search was needed.
  check(identical(ctrl, .a2_schema_controls(original$max_iter, original$damping,
          original$use_fallback, min(original$tol_step, 1e-10))),
        "inverse.controls", "the settings of the original request")
  check(.dp_attempts_ok(history), "inverse.previous",
        "earlier attempts consistent with their settings and the fallback reason")
  .dpprior_schema_validate_named_list(history$backend, "result.inverse.backend")
  check(identical(history$backend$package, "DPprior") &&
        identical(history$backend$implementation, "R/11a_profile_solver.R:.dp_profile_solve"),
        "inverse.backend", "profile solver implementation")
  .dpprior_schema_validate_plain_record_value(history$backend, "result.inverse.backend")
  .dpprior_schema_exact_names(raw$target, "K", "result.target")
  K <- raw$target$K
  .dpprior_validate_target_v1(K)
  target <- .dpprior_result_target_moments(K)
  check(isTRUE(unclass(K)$usable) && identical(unname(as.numeric(target)),
            as.numeric(c(req$mu_K, req$var_K))) && identical(unclass(K)$J, req$J),
        "target.K", "the same target as the verified profile")
  .dpprior_schema_validate_named_list(raw$computation, "result.computation")
  .dpprior_schema_validate_named_list(raw$computation$resources, "result.computation.resources")
  wrapper <- raw$computation$resources[["wrapper", exact = TRUE]]
  diag <- raw[["diagnostics", exact = TRUE]]
  if (!is.null(wrapper)) {
    .dpprior_schema_validate_plain_record_value(wrapper, "result.computation.resources.wrapper")
    expected <- .dpprior_fit_wrapper_resource(
      K, wrapper$target_argument, wrapper$method_was_missing,
      if (isTRUE(wrapper$method_was_missing)) NULL else wrapper$requested_method,
      "A2-MN", req$M, wrapper$check_diagnostics,
      .dpprior_fit_validate_warning_policy(wrapper$warning_policy), "error", FALSE
    )
    expected$contract <- "canonical_dpprior.result/2_profile"
    flag <- function(x) identical(x, TRUE) || identical(x, FALSE)
    check(identical(wrapper, expected) &&
            flag(wrapper$check_diagnostics) && flag(wrapper$method_was_missing) &&
            (wrapper$method_was_missing || identical(.dpprior_fit_match_arg(
              wrapper$requested_method, c("A2-MN", "A1", "A2-KL"), "method",
              "dpprior_method_error"), "A2-MN")) &&
            (identical(wrapper$target_argument, "scalar_arguments") ||
               identical(wrapper$target_argument, "target_K")),
          "computation.resources.wrapper", "a consistent wrapper request")
  }
  if (!is.null(diag)) {
    check(isTRUE(wrapper$check_diagnostics), "diagnostics", "an explicit diagnostics request")
    .dpprior_validate_diagnostics_extension(diag, "result.diagnostics", raw)
    check(identical(diag$authority$warning_policy, wrapper$warning_policy),
          "diagnostics", "the requested warning policy")
  }
  recorded <- raw$verification[["profile", exact = TRUE]]
  check(is.list(recorded) && all(c("a", "b", "trace", "cost") %in% names(recorded)) &&
          is.list(recorded$cost), "verification", "the saved profile solution")
  fresh <- .dp_replay_profile(req, recorded)
  check(isTRUE(fresh$ok), "verification", "a reproducible profile solution")
  check(identical(history$backend$package_version, "3.0.0") ||
          .dp_profile_floor_ok(req$J, fresh$target, fresh$residuals),
        "verification", "a variance that can be separated from its lower limit")
  eta <- log(c(fresh$a, fresh$b))
  check(all(eta > min(.LOG_BOUNDS_DEFAULT) + 1e-6 &
              eta < max(.LOG_BOUNDS_DEFAULT) - 1e-6),
        "parameters", "an interior solution")
  reconstructed <- .dp_profile_fit(history, fresh, K, wrapper, diag)
  check(.dp_same_record(x, reconstructed, req$var_K), "verification",
        "the original request, solution, numerical evidence, aliases and eligibility")
  invisible(x)
}

.dp_attempts_ok <- function(history) {
  reasons <- list(
    c("max_iterations", "moment_or_jacobian_evaluation_failed", "newton_linear_solve_failed",
      "stagnation_small_step", "line_search_failed", "undamped_step_rejected",
      "singular_scaled_jacobian", "ill_conditioned_scaled_jacobian",
      "residual_tolerance_met", "post_loop_residual_tolerance_met"),
    c("optimizer_error", "invalid_optimizer_result", "optimizer_exit_nonzero",
      "fallback_candidate_evaluation_failed", "fallback_candidate_outside_bounds",
      "fallback_residual_tolerance_not_met", "fallback_candidate_not_better",
      "fallback_residual_tolerance_met"))
  solved <- c("residual_tolerance_met", "post_loop_residual_tolerance_met",
              "fallback_residual_tolerance_met")
  attempts <- history$previous
  reason <- vapply(attempts, `[[`, character(1), "reason")
  steps <- vapply(attempts, function(x) if (is.null(x$iterations)) 0 else
    as.numeric(x$iterations), numeric(1))
  # Nelder-Mead evaluates the simplex before it counts its steps.
  limits <- c(history$controls$max_iter, history$controls$fallback$maxit + 10)
  last <- length(attempts)
  all(steps <= limits[seq_along(steps)]) &&
    all(vapply(seq_along(reason), function(i) reason[[i]] %in% reasons[[i]], logical(1))) &&
    # The second method runs only after the first one fails, and the profile
    # search follows either two failures or a solution that was not verified.
    identical(last == 2L, !reason[[1L]] %in% solved) &&
    identical(reason[[last]] %in% solved, history$trigger != "solver_did_not_converge")
}
