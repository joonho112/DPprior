# Frozen DPprior 1.1.0 inputs. A match is evidence for reading historical
# values, never a substitute for the missing solver and verification lineage.

.dpprior_v11_dual_stop <- function(x) {
  raw <- unclass(x)
  # Keep the pre-existing malformed-evidence error for the reconstructed
  # layout. Neither layout can be turned into a current soft or hard fit.
  if (!.dpprior_upgrade_exact_names(raw[["dual_anchor"]][["w1_achieved"]],
                                     c("mean", "prob_gt_50", "prob_gt_90"))) {
    .dpprior_abort_legacy_object(
      x, "fit", .DPPRIOR_LEGACY_FIT_V1_1,
      "Keep the original. The achieved weights have an unsupported shape.",
      "legacy_missing_weight_achieved"
    )
  }
  reason <- if (length(raw) == 9L) {
    "The 1.1.0 Dual-Anchor result lacks current decision evidence."
  } else {
    "The provenance of this 13-field Dual-Anchor layout is unconfirmed."
  }
  .dpprior_abort_legacy_object(
    x, "fit", .DPPRIOR_LEGACY_FIT_V1_1,
    paste(reason, "Keep the original for read-only inspection in an isolated",
          "DPprior 1.1.0 environment. No automatic conversion is supported."),
    "legacy_dual_read_only"
  )
}

.dpprior_v11_scalar <- function(x) {
  typeof(x) %in% c("integer", "double") && is.null(attributes(x)) &&
    length(x) == 1L && is.finite(x)
}

.dpprior_v11_K_supported <- function(mu, variance, J) {
  .dpprior_v11_scalar(mu) && .dpprior_v11_scalar(variance) &&
    mu >= 1 && mu <= J &&
    variance >= (mu - floor(mu)) * (ceiling(mu) - mu) - 1e-12 &&
    variance <= (mu - 1) * (J - mu) + 1e-12
}

.dpprior_v11_check_fit <- function(raw, mode) {
  target <- raw[["target"]]
  is_wrapper <- "solver_diagnostics" %in% names(raw)
  target_type <- if (mode == "a2_kl" && !is_wrapper) "chisq" else "moments"
  .dpprior_schema_require(
    identical(target[["type"]], target_type) &&
      (is.null(target[["confidence"]]) ||
        any(vapply(c("low", "medium", "high"), identical, logical(1),
                   y = target[["confidence"]]))),
    "legacy_target", "legacy.target", "a frozen v1.1 target type and confidence",
    target
  )
  fit <- raw[["fit"]]
  solver <- if (is_wrapper) raw[["solver_diagnostics"]] else raw[["diagnostics"]]
  solver_ok <- if (mode == "a1_proxy") {
    is.null(solver) && is.null(raw[["trace"]]) &&
      .dpprior_v11_scalar(raw[["iterations"]]) && raw[["iterations"]] == 0 &&
      (!is_wrapper || identical(raw[["termination"]], NA_character_))
  } else if (mode == "a2_moment") {
    .dpprior_upgrade_exact_names(
      solver, c("a0", "b0", "tol_F", "tol_step", "M", "fallback_used")
    )
  } else {
    .dpprior_upgrade_exact_names(
      solver, c("M", "max_iter", "tol", "eps", "log_bounds", "init",
                "optim", "fallback_used", "kl_init", "kl_final")
    ) || (!is_wrapper &&
      .dpprior_upgrade_exact_names(solver, c("M", "fallback_used")))
  }
  if (isTRUE(solver_ok) && mode != "a1_proxy") {
    solver_ok <- .dpprior_v11_scalar(solver$M) && solver$M >= 1 &&
      solver$M == floor(solver$M) &&
      .dpprior_upgrade_scalar_logical(solver$fallback_used) &&
      .dpprior_upgrade_scalar_character(raw[["termination"]])
  }
  fit_names <- c("mu_K", "var_K", if (mode == "a2_kl") "kl", "residual")
  present <- !is.null(fit)
  ok <- isTRUE(solver_ok) && .dpprior_upgrade_scalar_character(raw[["status"]]) &&
    .dpprior_upgrade_scalar_logical(raw[["converged"]]) &&
    .dpprior_v11_scalar(raw[["iterations"]]) && raw[["iterations"]] >= 0 &&
    raw[["iterations"]] == floor(raw[["iterations"]]) &&
    (if (present) {
      .dpprior_upgrade_exact_names(fit, fit_names) &&
        .dpprior_v11_scalar(fit[["residual"]]) && fit[["residual"]] >= 0
    } else mode == "a1_proxy" && !is_wrapper)
  if (!ok) {
    .dpprior_abort_serialization(
      "Legacy status, iteration count or stored fit has an unsupported layout",
      "dpprior_legacy_object_error", "legacy_invalid_fit",
      detected_schema = .DPPRIOR_LEGACY_FIT_V1_1,
      upgrade_action = "Keep the original and refit from the recorded target."
    )
  }
}

# Reproduce the old display thresholds and strings, not a new policy decision.
.dpprior_v11_warning_record <- function(a, b, J, k_mean, w_mean) {
  p <- exp(a * (log(b) - log(b - log1p(-c(0.5, 0.9)))))
  risk <- if (p[1] < 0.2) "low" else if (p[1] < 0.4) "moderate" else "high"
  warnings <- character()
  if (p[1] > 0.4) warnings <- c(warnings, sprintf(
    "HIGH DOMINANCE RISK: P(w1 > 0.5) = %.1f%% exceeds 40%%", 100 * p[1]
  ))
  if (p[2] > 0.15) warnings <- c(warnings, sprintf(
    "NEAR-DEGENERATE RISK: P(w1 > 0.9) = %.1f%% exceeds 15%%", 100 * p[2]
  ))
  if (J > 1 && k_mean > 1 && w_mean > 0 && w_mean < 1) {
    from_K <- (k_mean - 1) / log(J)
    from_w <- (1 - w_mean) / w_mean
    if (abs(log(from_w / from_K)) > 0.5) warnings <- c(warnings, sprintf(
      "NOTE: Implied alpha from K_J (%.2f) vs weights (%.2f) differs substantially",
      from_K, from_w
    ))
  }
  list(p = p, risk = risk, warnings = warnings)
}

.dpprior_v11_diagnostics_match <- function(d, params) {
  if (!.dpprior_is_v1_1_diagnostics_shape(d)) return(FALSE)
  d <- unclass(d)
  J <- params$J
  if (!all(vapply(c("a", "b", "J"), function(k) {
    .dpprior_v11_scalar(d[[k]]) && d[[k]] == params[[k]]
  }, logical(1)))) return(FALSE)
  k <- d$K
  w <- d$weights
  rho <- d$coclustering
  alpha <- d$alpha
  valid_quantiles <- function(q, min, max) {
    typeof(q) %in% c("integer", "double") &&
      identical(attributes(q), list(names = c("q5", "q25", "q50", "q75", "q95"))) &&
      all(is.finite(q)) && all(q >= min & q <= max) && !is.unsorted(q)
  }
  pmf <- k$pmf
  if (!all(vapply(c(alpha[1:4], k[1:5], w[1:2], rho[1:3]),
                  .dpprior_v11_scalar, logical(1))) ||
      !is.character(d$warnings) || !is.null(attributes(d$warnings)) ||
      anyNA(d$warnings) ||
      !valid_quantiles(k$quantiles, 1, J) ||
      !valid_quantiles(w$quantiles, 0, 1) ||
      !valid_quantiles(alpha$quantiles, 0, Inf) ||
      !.dpprior_upgrade_scalar_character(rho$interpretation) ||
      !.dpprior_v11_K_supported(k$mean, k$var, J) ||
      !is.double(pmf) || !is.null(attributes(pmf)) || length(pmf) != J ||
      any(!is.finite(pmf)) || any(pmf < 0) ||
      abs(sum(pmf) - 1) > .TOL_PMF_SUM) return(FALSE)
  near <- function(x, y) is.finite(y) && abs(x - y) <= 1e-9 * max(1, abs(y))
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  cdf <- cumsum(pmf)
  near(k$mean, sum(seq_len(J) * pmf)) &&
    near(k$var, sum((seq_len(J) - k$mean)^2 * pmf)) &&
    near(k$sd, sqrt(k$var)) && k$mode == which.max(pmf) &&
    all(k$quantiles == vapply(probs, function(p) which(cdf >= p)[1], integer(1))) &&
    k$median == k$quantiles[3] && w$median == w$quantiles[3] &&
    alpha$median == alpha$quantiles[3] &&
    near(alpha$mean, d$a / d$b) && near(alpha$sd, sqrt(d$a) / d$b) &&
    near(alpha$cv, 1 / sqrt(d$a)) && near(rho$mean, w$mean) &&
    rho$var >= 0 && rho$var <= rho$mean * (1 - rho$mean) + 1e-12 &&
    near(rho$sd, sqrt(rho$var))
}

.dpprior_v11_archive <- function(x, source) {
  fields <- source$source_fields
  standalone <- identical(source$source_class, "DPprior_diagnostics")
  if (!standalone && !all(c("solver_diagnostics", "diagnostics") %in% fields))
    return(NULL)
  raw <- unclass(x)
  d <- if (standalone) x else raw[["diagnostics"]]
  present <- "dominance_warning" %in% fields
  if (.dpprior_v11_diagnostics_match(d, source$source_parameters) &&
      (!present || identical(raw[["dominance_warning"]], TRUE))) {
    d <- unclass(d)
    # With warn_dominance disabled the same high-risk bundle lacks a flag.
    # Its absence conveys no information on the original option.
    source$diagnostic_archive <- list(
      flag = if (present) "present" else "unknown",
      risk = d$weights$dominance_risk,
      warning_count = length(d$warnings),
      warnings = if (length(d$warnings)) d$warnings,
      alpha = d$alpha, K = d$K, weights = d$weights[1:4],
      coclustering = d$coclustering, source_digest = source$source_digest,
      fit_eligible = FALSE
    )
    if (.dpprior_v11_archive_valid(source)) return(source$diagnostic_archive)
  }
  .dpprior_abort_serialization(
    "Legacy diagnostics, dominance flag or stored warnings are inconsistent",
    "dpprior_legacy_object_error", "legacy_inconsistent_diagnostics", x,
    source$source_schema, .DPPRIOR_RESULT_SCHEMA_V1,
    "Keep the original and inspect it in an isolated DPprior 1.1.0 environment."
  )
}

.dpprior_v11_archive_valid <- function(source, historical = FALSE) {
  if (!is.list(source) || is.object(source) || anyDuplicated(names(source)))
    return(FALSE)
  fields <- source[["source_fields"]]
  if (!is.character(fields) || !is.null(attributes(fields)) || anyNA(fields) ||
      anyDuplicated(fields)) return(FALSE)
  present <- "dominance_warning" %in% fields
  required <- identical(source[["source_class"]], "DPprior_diagnostics") ||
    all(c("solver_diagnostics", "diagnostics") %in% fields)
  if (!"diagnostic_archive" %in% names(source))
    return(!present && (!required || historical))
  standalone <- identical(source[["source_class"]], "DPprior_diagnostics")
  if (historical || !identical(fields, if (standalone) {
    c("J", "a", "b", "alpha", "K", "weights", "coclustering", "warnings")
  } else {
    c("a", "b", "J", "target", "method", "status", "converged",
      "iterations", "termination", "fit", "solver_diagnostics", "trace",
      "diagnostics", if (present) "dominance_warning")
  })) return(FALSE)
  if (!identical(source[["source_package_version"]], "1.1.0") ||
      !identical(source[["source_schema"]], if (standalone)
        .DPPRIOR_LEGACY_DIAGNOSTICS_V1_1 else .DPPRIOR_LEGACY_FIT_V1_1) ||
      (!standalone && !identical(source[["source_class"]], "DPprior_fit")))
    return(FALSE)
  x <- source[["diagnostic_archive"]]
  p <- source[["source_parameters"]]
  if (!required || !.dpprior_upgrade_exact_names(x, c(
    "flag", "risk", "warning_count", "warnings", "alpha", "K", "weights",
    "coclustering", "source_digest", "fit_eligible"
  )) || !.dpprior_upgrade_exact_names(p, c("a", "b", "J", "parameterization")) ||
      !all(vapply(p[1:3], .dpprior_v11_scalar, logical(1))) ||
      !identical(p$parameterization, "Gamma(shape=a, rate=b)") ||
      p$a <= 0 || p$b <= 0 || p$J < 1 || p$J != floor(p$J) ||
      !.dpprior_upgrade_exact_names(x$weights, c(
        "mean", "median", "quantiles", "prob_exceeds"
      )))
    return(FALSE)
  diagnostic <- structure(list(
    J = p$J, a = p$a, b = p$b, alpha = x$alpha, K = x$K,
    weights = c(x$weights, list(dominance_risk = x$risk)),
    coclustering = x$coclustering,
    warnings = if (is.null(x$warnings)) character() else x$warnings
  ), class = "DPprior_diagnostics")
  if (!.dpprior_v11_diagnostics_match(diagnostic, p) ||
      x$weights$mean < 0 || x$weights$mean > 1) return(FALSE)
  expected <- .dpprior_v11_warning_record(p$a, p$b, p$J, x$K$mean, x$weights$mean)
  prob <- x$weights$prob_exceeds
  identical(x$fit_eligible, FALSE) &&
    identical(x$source_digest, source[["source_digest"]]) &&
    identical(x$flag, if (present) "present" else "unknown") &&
    (!present || identical(expected$risk, "high")) &&
    identical(x$risk, expected$risk) &&
    identical(x$warning_count, length(expected$warnings)) &&
    identical(x$warnings, if (length(expected$warnings)) expected$warnings) &&
    is.double(prob) && identical(attributes(prob), list(
      names = c("prob_gt_0.5", "prob_gt_0.9")
    )) && all(is.finite(prob)) && all(prob >= 0 & prob <= 1) &&
    all(abs(unname(prob) - expected$p) <= 1e-12)
}

# Reproduce the comparison retained in a 2.0.0 migration, including its old
# operation order. It is evidence of the producer's calculation only.
.dpprior_v20_fixed_audit_moments <- function(J, a, b, M, M_verify) {
  first <- .dp_v20_moments(J, a, b, M)
  second <- .dp_v20_moments(J, a, b, M_verify)
  d_mean <- abs(first$mean - second$mean)
  d_var <- abs(first$var - second$var)
  t_mean <- 1e-10 + 1e-8 * max(abs(first$mean), abs(second$mean))
  t_var <- 1e-10 + 1e-8 * max(abs(first$var), abs(second$var))
  pass <- d_mean <= t_mean && d_var <= t_var
  first$status <- if (pass) "converged" else "approximate"
  first$quadrature <- list(
    reason = if (pass) "higher_order_agreement" else "higher_order_disagreement",
    mean_difference = d_mean, variance_difference = d_var,
    mean_tolerance = t_mean, variance_tolerance = t_var
  )
  first
}
