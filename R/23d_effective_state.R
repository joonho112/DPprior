# Interpret only a schema-validated result. Preserve the original numerical
# decision even when evidence for the intended use is more limited.
.dp_effective_state <- function(x) {
  raw <- unclass(x)
  mode <- raw[["mode"]]
  status <- raw[["status"]]
  request <- raw[["request_state"]]
  parent <- raw[["origin"]]
  resources <- raw$computation$resources
  migration <- raw$provenance[["migration"]]
  state <- function(scope, complete = FALSE, approved = FALSE) {
    list(status = status, verified = approved && isTRUE(raw$verified),
         usable = approved && isTRUE(raw$usable), complete = complete, scope = scope)
  }
  if (!is.null(migration) && identical(migration$adapter, "upgrade_DPprior_object"))
    return(state("history_only"))
  if (.dp_v20_backend(raw)) {
    if (isTRUE(resources$wrapper$check_diagnostics) &&
        !all(.dp_diagnostic_components(raw[["diagnostics"]]))) return(state("incomplete"))
    return(state("history_only"))
  }
  if (identical(mode, "dual_legacy")) return(state("history_only", !is.null(parent)))
  if (mode %in% c("dual_hard", "dual_soft", "prior_diagnostics")) {
    if (is.null(parent)) return(state("history_only"))
    if (!isTRUE(parent$ready)) return(state("conditional_only"))
  }
  if (!is.null(request) && !isTRUE(request$complete)) return(state("incomplete"))
  if (identical(mode, "a1_proxy") && identical(status, "approximate"))
    return(state("initialization_only", TRUE))
  if (is.null(request) && !is.null(resources[["wrapper"]])) {
    w <- resources$wrapper
    if (isTRUE(w$check_diagnostics) && !all(.dp_diagnostic_components(raw[["diagnostics"]])))
      return(state("incomplete"))
    return(state("history_only"))
  }
  if (identical(status, "boundary") &&
      !(identical(mode, "dual_hard") &&
        identical(raw$computation$termination$boundary_reason, "active_hard_constraint")) &&
      !.dp_fixed_concentration_fit(raw))
    return(state("boundary_review", isTRUE(raw$verification$passed)))
  if (!status %in% c("converged", "boundary") ||
      !isTRUE(raw$usable) || !isTRUE(raw$verified) ||
      !isTRUE(raw$verification$performed) || !isTRUE(raw$verification$passed))
    return(state("blocked"))
  if (identical(mode, "dual_hard")) return(state("sensitivity_only", TRUE, TRUE))
  if (identical(request$diagnostics, "not_requested")) return(state("fit_only", TRUE, TRUE))
  state("verified", TRUE, TRUE)
}

# When the smallest soft loss belongs to a fixed concentration, the search ends
# at the upper limit of the shape or the rate. The fit is then a close
# approximation of that solution if fixing the concentration at a / b would
# hardly change the count moments and the weight statistic. The count errors
# are relative to the scales of the loss.
.DP_FIXED_CONCENTRATION_TOL <- 1e-4
.DP_FIXED_CONCENTRATION_MIN_SHAPE <- 1e4

.dp_near_fixed_concentration <- function(J, a, b, K, weight, target_K,
                                         target_weight) {
  if (a < .DP_FIXED_CONCENTRATION_MIN_SHAPE) return(FALSE)
  alpha <- a / b
  limit <- switch(target_weight$metric,
    wsb_tail = exp(alpha * log1p(-target_weight$threshold)),
    wsb_mean = 1 / (1 + alpha),
    wsb_quantile = -expm1(log1p(-target_weight$probability) / alpha),
    wmax_tail_upper = wmax_tail_bounds(target_weight$threshold, alpha = alpha)$upper_bound,
    NA_real_)
  change <- c(
    (mean_K_given_alpha(J, alpha) - K$mean) / max(abs(target_K$mean), 1),
    (var_K_given_alpha(J, alpha) - K$variance) / max(abs(target_K$variance), 1),
    limit - weight
  )
  all(is.finite(change)) && all(abs(change) <= .DP_FIXED_CONCENTRATION_TOL)
}

.dp_fixed_concentration_fit <- function(raw) {
  identical(raw$mode, "dual_soft") && identical(raw$status, "boundary") &&
    identical(raw$computation$termination$boundary_reason, "fixed_concentration")
}

# A boundary in the parameter search is different from a scientifically
# active inequality. Bind the explanation to the caller's actual bounds.
.dp_domain_scope <- function(raw) {
  if (!identical(raw$status, "boundary") ||
      !raw$mode %in% c("dual_soft", "dual_hard", "a2_moment", "a2_kl")) return(FALSE)
  controls <- raw$computation$request$controls
  bounds <- controls$log_bounds
  tol <- controls$boundary_tol
  used <- raw$computation$used$controls
  check <- function(ok) .dpprior_schema_require(isTRUE(ok), "boundary_evidence",
    "result.computation.termination.boundary_reason",
    "a boundary consistent with the requested box and the verified constraint")
  check(is.numeric(bounds) && length(bounds) == 2L && all(is.finite(bounds)) &&
        bounds[1L] < bounds[2L] && .dpprior_schema_is_finite_scalar(tol) && tol >= 0 &&
        identical(bounds, used$log_bounds) && identical(tol, used$boundary_tol))
  if (raw$mode %in% c("dual_hard", "dual_soft"))
    check(identical(bounds, raw$verification$settings$log_bounds))
  if (raw$mode == "dual_hard")
    check(identical(bounds, raw$computation$resources$log_bounds))
  eta <- log(c(raw$parameters$a, raw$parameters$b))
  d <- c(a_lower = eta[1L]-bounds[1L], a_upper = bounds[2L]-eta[1L],
         b_lower = eta[2L]-bounds[1L], b_upper = bounds[2L]-eta[2L])
  check(length(d) == 4L && all(is.finite(d)) &&
          min(d) >= -64 * .Machine$double.eps * max(1,abs(bounds)))
  reason <- raw$computation$termination$boundary_reason
  if (min(d) <= tol) {
    # DPprior 3.0.0 did not distinguish this case.
    if (raw$mode == "dual_soft" && !.dp_v300_backend(raw) && !.dp_v20_backend(raw) &&
        min(d[c("a_lower", "b_lower")]) > tol &&
        .dp_near_fixed_concentration(
          raw$J, raw$parameters$a, raw$parameters$b, raw$achieved$K,
          raw$achieved$weight$value, raw$target$K$implied, raw$target$weight)) {
      check(identical(reason, "fixed_concentration"))
      return(FALSE)
    }
    expected <- switch(raw$mode, a2_kl = paste(names(d)[d<=tol], collapse = ","),
      a2_moment = "selected log-parameter is within the fixed boundary tolerance",
      "declared_log_parameter_boundary")
    check(identical(expected, reason))
    return(TRUE)
  }
  check(raw$mode == "dual_hard" && identical(reason, "active_hard_constraint") &&
          isTRUE(raw$constraint$active) && isTRUE(raw$constraint$satisfied) &&
          abs(raw$constraint$residual) <= raw$constraint$tolerance$effective)
  FALSE
}

# A direct A2 producer has no request wrapper to carry a restricted decision.
.dp_direct_boundary <- function(x) {
  raw <- unclass(x)
  if (!.dp_domain_scope(raw)) return(x)
  raw$boundary_review <- list(schema = raw$schema, calculation = .dp_request_core(raw))
  raw$schema$version <- 2L
  raw$verified <- raw$usable <- FALSE
  if ("converged" %in% names(raw)) raw$converged <- FALSE
  class(raw) <- class(x)
  raw
}

.dp_direct_calculation <- function(x) {
  raw <- unclass(x)
  record <- raw[["boundary_review"]]
  if (is.null(record)) return(x)
  .dp_request_check(raw$mode %in% c("a2_kl", "a2_moment") &&
    identical(raw$status, "boundary") && identical(names(record), c("schema","calculation")) &&
    identical(names(record$calculation), names(.dp_request_core(raw))) &&
    identical(record$calculation$status, "boundary") &&
    is.null(raw$computation$resources[["wrapper"]]), "a direct parameter-boundary result")
  raw$boundary_review <- NULL
  raw$schema <- record$schema
  for (key in names(record$calculation)) raw[[key]] <- record$calculation[[key]]
  class(raw) <- class(x)
  .dpprior_validate_result_v1(raw)
  .dp_request_check(identical(x, .dp_direct_boundary(raw)), "a restricted boundary")
  raw
}

.dp_validate_direct_boundary <- function(x) {
  .dp_direct_calculation(x)
  invisible(x)
}

# A stored shape/rate on an exact box face can round outside on log(exp(x)).
# Restore only that face, never clamp a genuine out-of-domain parameter.
.dp_box_log <- function(x, bounds) {
  eta <- log(x)
  eta[eta < bounds[1L] & x == exp(bounds[1L])] <- bounds[1L]
  eta[eta > bounds[2L] & x == exp(bounds[2L])] <- bounds[2L]
  eta
}
