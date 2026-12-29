# A conventional Newton fit retains both originally requested GL snapshots.
# A replacement fit has a different numerical authority and is represented
# explicitly in dpprior.result/2, never as a v1 Newton or NM success.
.dp_newton_certificate <- function(J, a, b, target, M, M_verify, tol, evidence,
                                   resolve_floor = TRUE) {
  t <- tol$K_stability
  r <- tol$K_adequacy
  budget <- r$absolute + r$relative * pmax(1, abs(target))
  reference <- .dp_integrate_gamma(J, a, b)
  if (!.dp_count_reference_ok(reference, "legendre", J, a, b)) {
    return(list(ok = FALSE, reason = "independent_evidence_missing"))
  }
  replace_auxiliary <- FALSE
  integration <- NULL
  audits <- list()
  for (i in 1:2) {
    direct <- .dp_gl_check(J, a, b, c(M, M_verify)[i])
    audits[[i]] <- direct
    vals <- if (i == 1L) evidence$selected else evidence$verifier
    if (!isTRUE(direct$ok) || !.dp_small_variance_ok(vals[[2L]], reference$value[[2L]]) ||
        !.dp_endpoint_ok(J, target, vals) ||
        !.dp_verify_numeric(vals, reference$value[1:2], reference$error[1:2],
                            t$absolute, t$relative) ||
        !.dp_verify_numeric(direct$value[3L], reference$value[3L],
                            reference$error[3L], 1e-8, 0)) {
      return(list(ok = FALSE, reason = "independent_quadrature_disagreement"))
    }
    replace_auxiliary <- replace_auxiliary ||
      !.dp_log_agree(direct$log_p1, reference$log_p1, reference$log_p1_error,
                     t$absolute, t$relative) || !.dp_verify_numeric(
      direct$value[3L], reference$value[3L], reference$error[3L], t$absolute, t$relative)
  }
  # P1 is not one of the two fitted moments. When GL meets its absolute
  # safety cap but fails the tighter component test, discard that scalar.
  # Require an independently certified replacement at the same parameters,
  # and check BOTH retained moment pairs against BOTH external integrals.
  if (replace_auxiliary) {
    check <- .dp_profile_verify(J, a, b, target, budget, M, M_verify,
                                t$absolute, t$relative)
    if (!isTRUE(check$ok)) return(list(ok = FALSE, reason = "independent_auxiliary_failed"))
    for (ref in check$references) for (pair in list(evidence$selected, evidence$verifier)) {
      if (!.dp_verify_numeric(pair, ref$value[1:2], ref$error[1:2], t$absolute, t$relative))
        return(list(ok = FALSE, reason = "independent_quadrature_disagreement"))
    }
    reference <- check$references$legendre
    integration <- list(quantity = "first_mass", moments = "gauss-laguerre",
      selected = "log-gamma-legendre", verifier = "log-gamma-chebyshev",
      reason = "independent_first_mass_replacement",
      orders = c(selected = M, verification = M_verify),
      attempts = audits, references = check$references, residuals = check$residuals,
      value = reference$value[["P1"]], log_value = reference$log_p1)
  }
  d <- abs(reference$value[1:2] - target)
  u <- reference$error[1:2]
  if (!all(u <= budget / 10 & d <= budget & u <= budget - d)) {
    return(list(ok = FALSE, reason = "independent_target_residual"))
  }
  # Last, so that every earlier reason for a recovery is unchanged.
  if (resolve_floor &&
      !.dp_floor_ok(J, target, list(evidence$selected, evidence$verifier))) {
    return(list(ok = FALSE, reason = "variance_floor_unresolved"))
  }
  list(ok = TRUE, reason = "verified", reference = reference, integration = integration)
}

# Near the endpoints the absolute stopping budget can exceed the entire
# variance. Require meaningful agreement before accepting a candidate.
.dp_endpoint_ok <- function(J, target, value) {
  scale <- c(min(target[1L] - 1, J - target[1L]), target[2L])
  precision <- c(2 * .Machine$double.eps * target[1L], 0)
  all(abs(value[1:2] - target) <= 1e-5 * scale + precision)
}

# Every fixed alpha gives the variance at the floor. Close to it, the shape
# depends on the small excess over that floor, not on the variance itself.
# Require both moments to agree to within 1e-5 of the excess. With two units
# the mean determines the variance, so there is no excess to compare.
.dp_floor_ok <- function(J, target, values) {
  if (J == 2L) return(TRUE)
  domain <- .dp_inverse_domain(J, target[[1L]], target[[2L]])
  excess <- target[[2L]] - domain$lower
  if (!is.finite(excess) || excess <= 0) return(FALSE)
  precision <- c(2 * .Machine$double.eps * target[[1L]], 0)
  all(vapply(values, function(x) {
    all(abs(x[1:2] - target) <= 1e-5 * excess + precision)
  }, logical(1))) &&
    .dp_floor_resolved(target, excess, lapply(values, function(x) x[1:2] - target))
}

# Rounding alone can hide a tiny excess. Accept a shape, from any solver, only
# if the errors in the two moments and the spacing of the doubles that hold
# the targets together stay below 0.1% of the excess. The slope of the floor
# in the mean is at most one in absolute value.
.dp_floor_resolved <- function(target, excess, residuals) {
  spacing <- sum(2^(floor(log2(target)) - 52))
  all(vapply(residuals, function(d) {
    sum(abs(d[1:2])) + spacing <= 1e-3 * excess
  }, logical(1)))
}

# The profile solver works closer to the floor. Apply only the second rule,
# to all four of its calculations.
.dp_profile_floor_ok <- function(J, target, residuals) {
  domain <- .dp_inverse_domain(J, target[[1L]], target[[2L]])
  excess <- target[[2L]] - domain$lower
  if (!is.finite(excess) || excess <= 0) return(FALSE)
  .dp_floor_resolved(target, excess, residuals)
}

.dp_stop_numerical_limit <- function(domain, reason, attempts, profile) {
  stop(.dpprior_new_condition(
    sprintf("A2-MN could not certify a finite solution (%s). Numerical failure does not imply infeasibility.", reason),
    classes = c("dpprior_numerical_limit_error", "dpprior_a2_verification_error",
                "dpprior_calibration_error", "dpprior_error", "error"),
    code = "inverse_numerical_limit", status = "numerical_limit",
    reason = reason, requested = domain[c("J", "mu_K", "var_K")],
    domain = domain, attempts = attempts, profile = profile,
    verified = FALSE, usable = FALSE
  ))
}

.dp_is_profile <- function(raw) {
  identical(raw[["schema", exact = TRUE]], list(name = "dpprior.result", version = 2L)) &&
    identical(raw[["method", exact = TRUE]], "A2-MN+profile")
}

.dp_inverse_history <- function(original, controls, attempts, reason) {
  # Keep elapsed time and details from actual earlier attempts, without
  # assigning any authority to their rejected estimates.
  prior <- lapply(attempts, function(x) {
    list(method = x$method, reason = x$reason_code, iterations = x$iterations,
         exit = x$exit_code, elapsed = x$elapsed_seconds, candidate = x$candidate)
  })
  list(original = original, trigger = reason, previous = prior, controls = controls)
}

.dp_recover_inverse <- function(domain, target, M, M_verify, tol,
                                controls, attempts, reason, history) {
  launch <- list(
    J = domain$J, mu_K = unname(target[[1L]]), var_K = unname(target[[2L]]),
    M = M, M_verify = M_verify,
    tol_F = tol$K_adequacy$absolute, tol_rel = tol$K_adequacy$relative,
    verification_abs_tol = tol$K_stability$absolute,
    verification_rel_tol = tol$K_stability$relative
  )
  result <- tryCatch(do.call(.dp_profile_solve, launch), error = function(e) {
    list(ok = FALSE, reason = "profile_evaluation_error", detail = conditionMessage(e))
  })
  if (!isTRUE(result$ok)) {
    .dp_stop_numerical_limit(domain, result$reason, attempts, result)
  }
  if (!.dp_profile_floor_ok(launch$J, result$target, result$residuals)) {
    .dp_stop_numerical_limit(domain, "variance_floor_unresolved", attempts, result)
  }
  # A candidate outside the original search box is not silently labelled
  # an interior Newton result. Retain it for review in the typed condition.
  eta <- log(c(result$a, result$b))
  if (any(!is.finite(eta)) || any(eta <= min(.LOG_BOUNDS_DEFAULT) + tol$boundary) ||
      any(eta >= max(.LOG_BOUNDS_DEFAULT) - tol$boundary)) {
    .dp_stop_numerical_limit(domain, "profile_parameter_boundary", attempts, result)
  }
  K <- DPprior_target_K(J = launch$J, mu_K = launch$mu_K, var_K = launch$var_K)
  source <- .a2_schema_provenance("A2-MN+profile", TRUE, "converged", K)$backend
  source$implementation <- "R/11a_profile_solver.R:.dp_profile_solve"
  history <- c(list(request = launch), history, list(backend = source))
  fit <- .dp_profile_fit(history, result, K)
  .dpprior_validate_object(fit)
  fit
}

.dp_profile_fit <- function(history, result, K, wrapper = NULL, diagnostics = NULL) {
  req <- history$request
  J <- req$J
  target <- result$target
  params <- .a2_schema_parameters(result$a, result$b)
  values <- c(mean = result$moments$mean, variance = result$moments$var)
  # Cache hits depend on which other fits have been executed in this R
  # session. Exclude only these transient flags from serialized evidence.
  for (key in c("selected", "verification")) {
    if (!is.null(result$moments$quadrature[[key]]$node_rule)) {
      result$moments$quadrature[[key]]$node_rule$cache_hit <- NULL
    }
  }
  stable <- result$moments$quadrature
  method <- "A2-MN+profile"
  used <- .a2_schema_settings(method, history$controls)
  tol <- .a2_schema_tolerances(req$tol_F, req$tol_rel, history$controls$tol_step,
                               req$verification_abs_tol, req$verification_rel_tol)
  orders <- .dpprior_new_orders(
    M_requested = req$M, M_selected = req$M,
    M_verification_required = .a2_required_verification_order(req$M),
    M_verification_used = stable$orders$used,
    requested_reason = "public M argument", selected_reason = "requested GL order",
    verification_required_reason = "max(2*M_selected,M_selected+40)",
    verification_used_reason = "GL audit; independent engines recorded separately"
  )
  completed <- is.null(wrapper) || !isTRUE(wrapper$check_diagnostics) ||
    (!is.null(diagnostics) && all(vapply(
      c("alpha","K","weights","coclustering"),
      function(k) isTRUE(diagnostics[[k]]$verified), logical(1))))
  label <- if (completed) "converged" else "approximate"
  message <- if (completed) {
    paste("Profile recovery verified against independent Gamma integrals.",
          "Forward engine:", stable$engine)
  } else "Profile solution available; the requested diagnostics are incomplete."
  provenance <- .a2_schema_provenance(method, TRUE, label, K)
  provenance$backend <- history$backend
  computation <- list(
    request = .a2_schema_settings("A2-MN", history$controls),
    used = used, orders = orders, scaling = .a2_schema_scaling(target),
    attempts = history$previous, selected_attempt_id = "profile",
    fallback = list(attempted = TRUE, used = TRUE, reason_code = history$trigger),
    termination = list(code = label, message = message, source = "profile",
                       iterations = result$cost$outer_evaluations, boundary_reason = NULL),
    resources = list(wrapper = wrapper, profile = result$cost)
  )
  verification <- list(method = "profile_with_independent_integrals", performed = TRUE,
    passed = TRUE, reason = "profile_independently_verified",
    settings = list(M_selected = req$M, M_verification_required = orders$M_verification_required,
                    M_verification = orders$M_verification_used),
    profile = result)
  aliases <- c(a = "parameters.a", b = "parameters.b", converged = "usable")
  object <- list(
    schema = list(name = "dpprior.result", version = 2L),
    object_type = "fit", mode = "a2_moment", method = method, J = J,
    status = label, usable = completed, verified = completed,
    message = message, parameters = params, target = list(K = K),
    achieved = .a2_schema_achieved(values, req$M, stable$engine),
    residuals = .a2_schema_residuals(values, target), tolerances = tol,
    computation = computation, verification = verification, provenance = provenance,
    compatibility = .dpprior_new_compatibility(top_level_aliases = aliases),
    inverse = history
  )
  if (!is.null(diagnostics)) object$diagnostics <- diagnostics
  object$a <- params$a
  object$b <- params$b
  object$converged <- completed
  class(object) <- .dpprior_result_classes("a2_moment", "fit")
  object
}

.dp_profile_rebind <- function(raw, target, wrapper, diagnostics) {
  if (!is.null(wrapper)) wrapper$contract <- "canonical_dpprior.result/2_profile"
  prior <- raw$computation$resources$wrapper
  if (!is.null(prior) && !identical(prior, wrapper)) {
    .dpprior_schema_fail("wrapper_conflict", "result.computation.resources.wrapper",
                         "the original calibration request")
  }
  result <- .dp_profile_fit(raw$inverse, raw$verification$profile, target,
                            wrapper, diagnostics)
  .dpprior_validate_object(result)
  result
}
