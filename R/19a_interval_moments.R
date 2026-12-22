# A conversion of interval information to a moment objective. The original
# interval is evidence for the conversion, not a constraint on the fitted PMF.
.dp_interval_moment_record <- function(J, K_interval, mu_K, tolerance, root_control,
                                       interval) {
  family <- interval$family
  proxy <- identical(family, "normal_proxy")
  if (!family %in% .DP_INTERVAL_MOMENT_ROUTES ||
      identical(interval$type, "hard_bounds") ||
      (proxy && (!identical(interval$type, "central_mass") ||
                 interval$lower == interval$upper))) {
    .dp_interval_abort(
      paste("normal_proxy requires a positive-width central_mass interval.",
            "maxent_moments accepts central_mass or equal_tail.",
            "Use maxent for a full distribution with hard bounds."),
      "dpprior_interval_semantic_conflict_error", value = K_interval,
      code = "interval_moment_semantics"
    )
  }
  mean_source <- if (!is.null(mu_K)) "mu_K" else if (!is.null(interval$mu_K)) {
    "K_interval$mu_K"
  } else if (proxy) "midpoint" else "maxent_pmf"

  if (proxy) {
    width <- as.numeric(interval$upper - interval$lower)
    z <- stats::qnorm((1 - interval$coverage) / 2, lower.tail = FALSE)
    if (!is.finite(z) || z <= 0) {
      .dp_interval_abort(
        "The requested coverage cannot be resolved to a positive normal quantile.",
        "dpprior_interval_probability_error", "K_interval$coverage",
        interval$coverage, "a resolvable central probability", "normal_quantile"
      )
    }
    if (is.null(interval$mu_K)) {
      interval$mu_K <- (interval$lower + interval$upper) / 2
    }
    mean_K <- as.numeric(interval$mu_K)
    var_K <- (width / (2 * z))^2
    proof <- list(
      formula = "variance = ((upper - lower) / (2 * z))^2",
      quantile = "z = qnorm((1 - coverage) / 2, lower.tail = FALSE)",
      z = z, width = width, continuity_correction = FALSE
    )
  } else {
    source_interval <- interval
    source_interval$family <- "maxent"
    source_request <- list(J = J, mu_K = mu_K, K_interval = K_interval)
    source_request$K_interval$family <- "maxent"
    source <- .dp_target_from_interval_maxent(
      J, source_interval, source_interval$mu_K, source_request,
      tolerance, root_control
    )
    # No fallback to a normal approximation when the discrete target fails.
    if (!isTRUE(source$usable)) {
      error <- .dp_target_K_unusable_condition(source)
      error$moment_request <- list(J = J, mu_K = mu_K, K_interval = K_interval)
      stop(error)
    }
    mean_K <- source$implied$mean
    var_K <- source$implied$variance
    proof <- list(
      formula = "mean and centered variance of the maximum-entropy PMF on 1:J",
      support = source$support, source_pmf = source$pmf,
      source_interval_mass = source$achieved_interval,
      construction = source$derivation$normalized_to_used$evidence
    )
  }
  list(
    request = list(J = J, mu_K = mu_K, K_interval = K_interval,
                   tolerance = tolerance, root_control = root_control),
    normalized = list(J = J, source_interval = interval, interval = NULL, pmf = NULL),
    used = list(J = J, mean = mean_K, variance = var_K, interval = NULL, pmf = NULL),
    origin = list(source = "K_interval", conversion = family, mean_source = mean_source),
    assumptions = list(
      estimand = "K_J", pmf_identified = FALSE, conversion = family,
      mean_unit = "clusters", variance_unit = "clusters^2",
      interval_mass_constrained = FALSE
    ),
    evidence = proof
  )
}

# Rebuild the evidence from the original arguments when reading a target,
# including one nested in an installed or deserialized fit.
.dp_validate_interval_moment_target <- function(raw) {
  path <- "target.derivation.normalized_to_used"
  request <- raw$request
  first <- raw$derivation$request_to_normalized
  second <- raw$derivation$normalized_to_used
  .dpprior_validate_target_derivation_entry(second, path)
  .dpprior_schema_exact_names(
    request, c("J", "mu_K", "K_interval", "tolerance", "root_control"),
    "target.request"
  )
  .dpprior_schema_exact_names(
    request$root_control, c("root_tol", "max_iterations"), "target.request.root_control"
  )
  expected <- tryCatch({
    tol <- .dpprior_validate_control(
      request$tolerance, "tolerance", lower = .DP_ELICITATION_TOL_MIN, upper = 1e-9
    )
    control <- request$root_control
    .dpprior_validate_control(
      control$root_tol, "root_tol", lower = .Machine$double.eps,
      upper = max(.Machine$double.eps, min(1e-12, tol / 10))
    )
    .dpprior_validate_control(
      control$max_iterations, "max_iterations", "count", lower = 1L, upper = 1000L
    )
    interval <- .dp_resolve_K_interval(raw$J, request$K_interval, request$mu_K, tol)
    .dp_interval_moment_record(
      raw$J, request$K_interval, request$mu_K, tol, control, interval
    )
  }, error = function(e) NULL)
  origin <- first$evidence
  # Explicit A2-KL adds its own objective proof, checked by the result validator.
  origin[["A2_KL_objective"]] <- NULL
  .dpprior_schema_require(
    !is.null(expected) &&
      identical(raw$kind, "moments") &&
      identical(raw$provenance$requested_method, "target_interval_moments") &&
      identical(raw$provenance$selected_method, "target_interval_moments") &&
      identical(first$rule, "canonicalize_interval_moments") &&
      identical(origin, expected$origin) &&
      identical(raw$request, expected$request) &&
      identical(raw$normalized, expected$normalized) &&
      identical(raw$used, expected$used) &&
      identical(raw$implied, expected$used[c("mean", "variance")]) &&
      identical(raw$assumptions, expected$assumptions) &&
      is.null(raw$achieved_interval) &&
      identical(second, .dp_target_derivation_entry(
        "derive_interval_moments", expected$normalized, expected$used,
        expected$evidence, outcome = "derived"
      )),
    "interval_moment_derivation", path,
    "a reproducible interval-to-moments conversion with no fitted mass claim",
    request
  )
  invisible(TRUE)
}
