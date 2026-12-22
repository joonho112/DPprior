# =============================================================================
# Module 16: canonical DPprior_fit() wrapper
# =============================================================================
#
# DPprior_fit() is intentionally a thin producer adapter.  R/10--R/12 own the
# numerical candidate, optimization, fallback, status, and verification
# evidence.  This module owns only public target normalization, dispatch,
# exact cross-binding, optional fit-attached diagnostics, and compatibility
# aliases.  Scientific consumers must read the canonical dpprior.result/1
# spine; compatibility views are never an input to a decision below.


#' Choose a variance multiplier from a confidence rating
#'
#' The rating describes how closely the investigator expects the count of
#' occupied clusters to concentrate around its target mean.
#'
#' @param confidence One of `"low"`, `"medium"`, or `"high"`.
#' @return The multiplier 5, 2.5, or 1.5, respectively.
#' @keywords internal
confidence_to_vif_fit <- function(confidence) {
  choices <- c("low", "medium", "high")
  confidence <- .dpprior_fit_match_arg(
    confidence, choices, "confidence", "dpprior_confidence_error"
  )
  switch(confidence, low = 5, medium = 2.5, high = 1.5)
}


#' Calculate the target variance of the cluster count
#'
#' The multiplier applies to the mean count in excess of one.
#' For example, a mean of 5 and a multiplier of 2.5 give a variance of 10.
#'
#' @param mu_K Target mean number of occupied clusters. One finite number.
#' @param vif One finite multiplier. If it is at most 1, the function warns
#'   and uses 1.01.
#' @return The target variance, `vif * (mu_K - 1)`, after any substitution.
#' @keywords internal
vif_to_variance_fit <- function(mu_K, vif) {
  if (!.dpprior_is_plain_numeric(mu_K) || length(mu_K) != 1L ||
      !is.finite(mu_K)) {
    .dpprior_abort_legacy_numeric(
      "mu_K must be a finite numeric scalar", mu_K, "mu_K",
      "finite numeric scalar", "dpprior_moment_target_error", scalar = TRUE
    )
  }
  if (!.dpprior_is_plain_numeric(vif) || length(vif) != 1L ||
      !is.finite(vif)) {
    .dpprior_abort_legacy_numeric(
      "vif must be a finite numeric scalar", vif, "vif",
      "finite numeric scalar", "dpprior_moment_target_error", scalar = TRUE
    )
  }
  if (vif <= 1) {
    warning(
      "VIF should be > 1 for overdispersion; using VIF = 1.01",
      call. = FALSE
    )
    vif <- 1.01
  }
  vif * (mu_K - 1)
}


.dpprior_fit_match_arg <- function(value, choices, name,
                                   subclass = "dpprior_choice_error") {
  ordinary <- is.character(value) && !is.object(value) &&
    is.null(dim(value)) && !anyNA(value)
  allowed_length <- length(value) == 1L || identical(value, choices)
  if (!ordinary || !allowed_length) {
    .dpprior_abort_invalid(
      sprintf("%s must be one ordinary character scalar", name),
      c(subclass, "dpprior_choice_error", "dpprior_type_error"),
      name, value, paste(choices, collapse = ", "), "choice"
    )
  }
  tryCatch(
    match.arg(value, choices),
    error = function(error) {
      .dpprior_abort_invalid(
        conditionMessage(error),
        c(subclass, "dpprior_choice_error"),
        name, value, paste(choices, collapse = ", "), "choice"
      )
    }
  )
}


.dpprior_fit_abort <- function(message, code, subclass,
                               result = NULL, action = NULL,
                               field = NULL, actual = NULL,
                               expected = NULL, cause = NULL) {
  stop(.dpprior_new_condition(
    message = message,
    classes = c(
      subclass, "dpprior_fit_error", "dpprior_calibration_error",
      "dpprior_error", "error"
    ),
    code = code,
    action = action,
    field = field,
    actual = actual,
    expected = expected,
    cause = cause,
    result = result
  ))
}


.dpprior_fit_exact_raw <- function(x) {
  if (is.object(x)) unclass(x) else x
}


.dpprior_fit_path_exists <- function(x, path) {
  if (!is.character(path) || is.object(path) || !is.null(dim(path)) ||
      length(path) != 1L || is.na(path) || !nzchar(path)) {
    return(FALSE)
  }
  value <- x
  for (part in strsplit(path, ".", fixed = TRUE)[[1L]]) {
    if (typeof(value) != "list" || !is.list(value)) return(FALSE)
    value <- .dpprior_fit_exact_raw(value)
    value_names <- names(value)
    if (is.null(value_names) || anyDuplicated(value_names) ||
        !(part %in% value_names)) {
      return(FALSE)
    }
    value <- value[[part, exact = TRUE]]
  }
  TRUE
}


.dpprior_fit_validate_warning_policy <- function(policy) {
  if (is.null(policy)) return(NULL)
  canonical <- c(
    "estimand", "direction", "weight_threshold", "action_threshold"
  )
  legacy <- c("estimand", "threshold", "direction", "action_threshold")
  ordinary <- typeof(policy) == "list" && is.list(policy) &&
    !is.object(policy) && !isS4(policy) && is.null(dim(policy)) &&
    identical(names(attributes(policy)), "names") &&
    !anyDuplicated(names(policy))
  canonical_record <- ordinary && identical(names(policy), canonical)
  legacy_record <- ordinary &&
    identical(sort(names(policy)), sort(legacy))
  if (!canonical_record && !legacy_record) {
    .dpprior_abort_invalid(
      paste(
        "warning_policy must be an ordinary canonical list with exact fields",
        "estimand, direction, weight_threshold, and action_threshold, or",
        "the legacy threshold-field record"
      ),
      c("dpprior_warning_policy_error", "dpprior_type_error"),
      "warning_policy", policy,
      paste(canonical, collapse = ", "),
      "invalid_policy_record"
    )
  }
  validate_choice <- function(field, choices) {
    value <- policy[[field, exact = TRUE]]
    valid <- is.character(value) && !is.object(value) && is.null(dim(value)) &&
      length(value) == 1L && !is.na(value) && value %in% choices
    if (!valid) {
      .dpprior_abort_invalid(
        sprintf(
          "warning_policy$%s must be exactly one of: %s",
          field, paste(choices, collapse = ", ")
        ),
        c(
          "dpprior_warning_policy_error", "dpprior_choice_error",
          "dpprior_type_error"
        ),
        paste0("warning_policy$", field), value,
        paste(choices, collapse = ", "), "choice"
      )
    }
    as.character(value)
  }
  estimand <- validate_choice("estimand", c("W_SB", "W_max"))
  direction <- validate_choice("direction", c("above", "below"))
  threshold_field <- if (canonical_record) "weight_threshold" else "threshold"
  weight_threshold <- .dpprior_validate_probability(
    policy[[threshold_field, exact = TRUE]],
    paste0("warning_policy$", threshold_field), scalar = TRUE, open = TRUE
  )
  action_threshold <- .dpprior_validate_probability(
    policy[["action_threshold", exact = TRUE]],
    "warning_policy$action_threshold", scalar = TRUE, open = FALSE
  )
  list(
    estimand = estimand,
    direction = direction,
    weight_threshold = weight_threshold,
    action_threshold = action_threshold
  )
}


.dpprior_fit_target_route <- function(target) {
  raw <- .dpprior_fit_exact_raw(target)
  kind <- raw[["kind", exact = TRUE]]
  request_names <- names(raw[["request", exact = TRUE]])
  if (identical(kind, "pmf")) return("strict_pmf")
  if (identical(kind, "interval")) return("interval")
  if (identical(kind, "moments") && "K_interval" %in% request_names) return("interval_moments")
  if (identical(kind, "cv")) return("coefficient_of_variation")
  if ("confidence" %in% request_names) return("qualitative_confidence")
  "direct_variance"
}


.dpprior_fit_target_implied <- function(target) {
  raw <- .dpprior_fit_exact_raw(target)
  raw[["implied", exact = TRUE]]
}


.dpprior_fit_require_target <- function(target, J) {
  validated <- .dpprior_require_schema(
    target, kind = "target", allow_legacy = FALSE
  )
  raw <- .dpprior_fit_exact_raw(validated)
  if (!identical(raw[["J", exact = TRUE]], as.integer(J))) {
    .dpprior_fit_abort(
      "target_K$J must be exactly identical to the DPprior_fit J argument.",
      "target_J_mismatch", "dpprior_target_integrity_error",
      result = validated, action = "supply_one_J_authority",
      field = "target_K$J", actual = raw[["J", exact = TRUE]],
      expected = as.integer(J)
    )
  }
  if (!isTRUE(raw[["usable", exact = TRUE]])) {
    stop(.dp_target_K_unusable_condition(validated))
  }
  validated
}


.dpprior_fit_target_projection <- function(target) {
  raw <- .dpprior_fit_exact_raw(target)
  raw[["provenance", exact = TRUE]][["projection", exact = TRUE]]
}


.dpprior_fit_target_equal_objective <- function(backend, requested) {
  backend_raw <- .dpprior_fit_exact_raw(backend)
  requested_raw <- .dpprior_fit_exact_raw(requested)
  identical(backend_raw[["J", exact = TRUE]],
            requested_raw[["J", exact = TRUE]]) &&
    .dp_equal_moment_fields(backend_raw[["implied", exact = TRUE]],
                            requested_raw[["implied", exact = TRUE]],
                            c("mean", "variance")) &&
    identical(backend_raw[["pmf", exact = TRUE]],
              requested_raw[["pmf", exact = TRUE]])
}


.dpprior_fit_bind_A2_KL_objective <- function(target, backend_target) {
  target_raw <- .dpprior_fit_exact_raw(target)
  if (!is.null(target_raw[["pmf", exact = TRUE]])) return(target)
  if (!identical(target_raw[["kind", exact = TRUE]], "moments")) {
    .dpprior_fit_abort(
      paste(
        "A2-KL without an authoritative PMF requires a canonical moments",
        "target; the cv target kind cannot carry the A2-KL objective PMF."
      ),
      "a2_kl_target_kind_unsupported", "dpprior_target_method_conflict",
      result = target, action = "use_A2_MN_or_supply_a_strict_PMF",
      field = "target_K$kind", actual = target_raw[["kind", exact = TRUE]],
      expected = "moments or a target with an authoritative PMF"
    )
  }
  backend_raw <- .dpprior_fit_exact_raw(backend_target)
  objective <- backend_raw[["derivation", exact = TRUE]][[
    "request_to_normalized", exact = TRUE
  ]][["evidence", exact = TRUE]][["A2_KL_objective", exact = TRUE]]
  if (is.null(objective)) {
    .dpprior_fit_abort(
      "A2-KL backend omitted its canonical objective-distribution evidence.",
      "backend_objective_evidence_missing", "dpprior_backend_contract_error",
      result = target, action = "refit_with_a_current_A2_KL_backend"
    )
  }
  derivation <- target_raw[["derivation", exact = TRUE]]
  request_step <- derivation[["request_to_normalized", exact = TRUE]]
  evidence <- request_step[["evidence", exact = TRUE]]
  evidence[["A2_KL_objective"]] <- objective
  request_step[["evidence"]] <- evidence
  derivation[["request_to_normalized"]] <- request_step
  target_raw[["derivation"]] <- derivation
  class(target_raw) <- class(target)
  .dpprior_validate_target_v1(target_raw)
  target_raw
}


.dpprior_fit_wrapper_resource <- function(
    target, target_argument, method_was_missing, requested_method,
    selected_dispatch, M, check_diagnostics, warning_policy,
    a1_projection, a1_projection_explicit) {
  target_raw <- .dpprior_fit_exact_raw(target)
  list(
    api = "DPprior_fit",
    contract = "canonical_dpprior.result/1_passthrough",
    target_argument = target_argument,
    target_route = .dpprior_fit_target_route(target),
    target_schema = "dpprior.target/1",
    target_kind = target_raw[["kind", exact = TRUE]],
    target_authority = "result.target.K",
    requested_method = requested_method,
    selected_dispatch = selected_dispatch,
    method_was_missing = method_was_missing,
    J = target_raw[["J", exact = TRUE]],
    M_requested = as.integer(M),
    check_diagnostics = check_diagnostics,
    warning_policy = warning_policy,
    a1_projection = list(
      explicit = a1_projection_explicit,
      policy = a1_projection
    )
  )
}


.dpprior_fit_rebuild <- function(fit, target_K, wrapper_resource,
                                 diagnostics = NULL) {
  fit <- .dpprior_require_schema(fit, kind = "fit", allow_legacy = FALSE)
  raw <- .dpprior_fit_exact_raw(fit)
  target_K <- .dpprior_fit_require_target(target_K, raw[["J", exact = TRUE]])

  if (.dp_is_profile(raw)) {
    return(.dp_profile_rebind(raw, target_K, wrapper_resource, diagnostics))
  }
  supplement <- raw[["integration", exact = TRUE]]
  if (!is.null(supplement)) {
    raw <- unclass(.dp_integration_view(fit))
    if (identical(wrapper_resource$contract, "canonical_dpprior.result/2_integration"))
      wrapper_resource$contract <- "canonical_dpprior.result/1_passthrough"
  }

  compatibility <- raw[["compatibility", exact = TRUE]]
  aliases <- compatibility[["top_level_aliases", exact = TRUE]]
  alias_names <- names(aliases)
  if (is.null(alias_names)) alias_names <- character()

  target <- raw[["target", exact = TRUE]]
  target[["K"]] <- target_K
  computation <- raw[["computation", exact = TRUE]]
  resources <- computation[["resources", exact = TRUE]]
  if ("wrapper" %in% names(resources) &&
      !identical(resources[["wrapper", exact = TRUE]], wrapper_resource)) {
    .dpprior_fit_abort(
      "Backend computation resources already contain a conflicting wrapper record.",
      "backend_wrapper_resource_conflict", "dpprior_backend_contract_error",
      result = fit, action = "use_an_unwrapped_native_producer_result"
    )
  }
  resources[["wrapper"]] <- wrapper_resource
  computation[["resources"]] <- resources
  provenance <- raw[["provenance", exact = TRUE]]
  provenance[["projection"]] <- .dpprior_fit_target_projection(target_K)

  existing_diagnostics <- "diagnostics" %in% names(raw) &&
    !("diagnostics" %in% alias_names)
  if (is.null(diagnostics) && existing_diagnostics) {
    diagnostics <- raw[["diagnostics", exact = TRUE]]
  }
  extension <- list()
  if ("proxy" %in% names(raw)) {
    extension[["proxy"]] <- raw[["proxy", exact = TRUE]]
  }
  if (!is.null(diagnostics)) extension[["diagnostics"]] <- diagnostics

  prospective <- raw
  if (length(alias_names)) prospective[alias_names] <- NULL
  prospective[["target"]] <- target
  prospective[["computation"]] <- computation
  prospective[["provenance"]] <- provenance
  if (!is.null(diagnostics)) prospective[["diagnostics"]] <- diagnostics
  if (!is.null(diagnostics) && "diagnostics" %in% names(aliases)) {
    aliases <- aliases[names(aliases) != "diagnostics"]
  }
  if (length(aliases)) {
    aliases <- aliases[vapply(
      aliases,
      function(path) .dpprior_fit_path_exists(prospective, path),
      logical(1)
    )]
  }

  rebuilt <- .dpprior_new_fit(
    mode = raw[["mode", exact = TRUE]],
    method = raw[["method", exact = TRUE]],
    J = raw[["J", exact = TRUE]],
    status = raw[["status", exact = TRUE]],
    usable = raw[["usable", exact = TRUE]],
    verified = raw[["verified", exact = TRUE]],
    message = raw[["message", exact = TRUE]],
    parameters = raw[["parameters", exact = TRUE]],
    target = target,
    achieved = raw[["achieved", exact = TRUE]],
    residuals = raw[["residuals", exact = TRUE]],
    tolerances = raw[["tolerances", exact = TRUE]],
    computation = computation,
    verification = raw[["verification", exact = TRUE]],
    provenance = provenance,
    compatibility = .dpprior_new_compatibility(),
    extension = extension
  )
  rebuilt <- .dpprior_append_compatibility_v2(
    rebuilt, integration_pending = !is.null(supplement),
    aliases = aliases,
    views = compatibility[["views", exact = TRUE]],
    deprecations = compatibility[["deprecations", exact = TRUE]]
  )
  .dp_with_integration(rebuilt, supplement)
}


.dpprior_fit_bind_backend <- function(fit, requested_target,
                                      requested_dispatch,
                                      wrapper_resource) {
  fit <- .dpprior_require_schema(fit, kind = "fit", allow_legacy = FALSE)
  fit <- .dp_direct_calculation(fit)
  raw <- .dpprior_fit_exact_raw(fit)
  expected_mode <- switch(
    requested_dispatch,
    A1 = "a1_proxy", `A2-MN` = "a2_moment", `A2-KL` = "a2_kl"
  )
  method_ok <- if (identical(requested_dispatch, "A2-MN")) {
    raw[["method", exact = TRUE]] %in% c("A2-MN", "A2-MN+NM", "A2-MN+profile")
  } else {
    identical(raw[["method", exact = TRUE]], requested_dispatch)
  }
  if (!identical(raw[["mode", exact = TRUE]], expected_mode) || !method_ok ||
      !identical(raw[["J", exact = TRUE]],
                 .dpprior_fit_exact_raw(requested_target)[["J", exact = TRUE]])) {
    .dpprior_fit_abort(
      "Calibration backend result does not match the requested mode, method, and J.",
      "backend_dispatch_mismatch", "dpprior_backend_contract_error",
      result = fit, action = "use_the_matching_current_native_producer",
      actual = list(
        mode = raw[["mode", exact = TRUE]],
        method = raw[["method", exact = TRUE]],
        J = raw[["J", exact = TRUE]]
      ),
      expected = list(
        mode = expected_mode, method = requested_dispatch,
        J = .dpprior_fit_exact_raw(requested_target)[["J", exact = TRUE]]
      )
    )
  }

  backend_target <- raw[["target", exact = TRUE]][["K", exact = TRUE]]
  backend_target <- .dpprior_fit_require_target(
    backend_target, raw[["J", exact = TRUE]]
  )
  backend_target_raw <- .dpprior_fit_exact_raw(backend_target)
  projection <- backend_target_raw[["provenance", exact = TRUE]][[
    "projection", exact = TRUE
  ]]

  retained_target <- requested_target
  if (identical(requested_dispatch, "A1") &&
      isTRUE(projection[["applied", exact = TRUE]])) {
    requested_raw <- .dpprior_fit_exact_raw(requested_target)
    projection_record <- projection[["record", exact = TRUE]]
    before <- if (is.null(projection_record)) NULL else {
      projection_record[["before", exact = TRUE]]
    }
    if (!identical(.dpprior_fit_target_route(requested_target),
                   "direct_variance") ||
        !.dp_equal_moment_fields(before, requested_raw[["used", exact = TRUE]],
                                 c("mu_K", "var_K")) ||
        !identical(projection[["policy", exact = TRUE]], "nearest") ||
        !isTRUE(projection[["opt_in", exact = TRUE]])) {
      .dpprior_fit_abort(
        paste(
          "A1 projection can be retained only when the canonical direct",
          "target is exactly the recorded pre-projection target."
        ),
        "a1_projection_target_mismatch", "dpprior_target_integrity_error",
        result = fit, action = "use_a_direct_variance_target_or_disable_projection"
      )
    }
    retained_target <- backend_target
  } else {
    if (!.dpprior_fit_target_equal_objective(
      backend_target, requested_target
    )) {
      .dpprior_fit_abort(
        "Backend and wrapper targets do not have exactly identical objectives.",
        "backend_target_objective_mismatch", "dpprior_target_integrity_error",
        result = fit, action = "refit_from_one_canonical_target_authority"
      )
    }
    if (identical(requested_dispatch, "A2-KL")) {
      retained_target <- .dpprior_fit_bind_A2_KL_objective(
        requested_target, backend_target
      )
    }
  }
  .dpprior_fit_rebuild(fit, retained_target, wrapper_resource)
}


.dpprior_fit_public_residual <- function(fit) {
  raw <- .dpprior_fit_exact_raw(fit)
  residuals <- raw[["residuals", exact = TRUE]]
  if (typeof(residuals) != "list" || !is.list(residuals)) return(NA_real_)
  residuals <- .dpprior_fit_exact_raw(residuals)

  distribution <- residuals[["distribution", exact = TRUE]]
  if (typeof(distribution) == "list" && is.list(distribution)) {
    distribution <- .dpprior_fit_exact_raw(distribution)
    kl <- distribution[["kl", exact = TRUE]]
    if (.dpprior_is_plain_numeric(kl) && length(kl) == 1L &&
        is.finite(kl)) {
      return(as.numeric(kl))
    }
  }

  K <- residuals[["K", exact = TRUE]]
  if (typeof(K) == "list" && is.list(K)) {
    K <- .dpprior_fit_exact_raw(K)
    components <- list(
      K[["mean", exact = TRUE]], K[["variance", exact = TRUE]]
    )
    finite <- vapply(
      components,
      function(value) {
        .dpprior_is_plain_numeric(value) && length(value) == 1L &&
          is.finite(value)
      },
      logical(1)
    )
    if (any(finite)) {
      values <- vapply(components[finite], as.numeric, numeric(1))
      return(sqrt(sum(values^2)))
    }
  }
  NA_real_
}


.dpprior_fit_stop_unusable_backend <- function(fit, requested_method) {
  fit <- .dpprior_require_schema(fit, kind = "fit", allow_legacy = FALSE)
  raw <- .dpprior_fit_exact_raw(fit)
  status <- raw[["status", exact = TRUE]]
  usable <- raw[["usable", exact = TRUE]]
  verified <- raw[["verified", exact = TRUE]]
  backend_usable <- if (status %in% c("converged", "boundary")) {
    isTRUE(usable) && isTRUE(verified)
  } else if (identical(status, "approximate")) {
    identical(requested_method, "A1") &&
      identical(raw[["mode", exact = TRUE]], "a1_proxy") &&
      identical(raw[["method", exact = TRUE]], "A1") &&
      isTRUE(usable) && !isTRUE(verified)
  } else {
    FALSE
  }
  if (backend_usable) return(fit)

  residual <- .dpprior_fit_public_residual(fit)
  stop(.dpprior_new_condition(
    message = sprintf(
      paste0(
        "Calibration did not produce a usable result for method %s ",
        "(status: %s, residual: %.4g). Inspect condition$result and ",
        "choose a supported target or solver policy."
      ),
      requested_method, status, residual
    ),
    classes = c(
      "dpprior_calibration_unusable", "dpprior_calibration_error",
      "dpprior_error", "error"
    ),
    code = "calibration_unusable",
    method = requested_method,
    status = status,
    residual = residual,
    result = fit,
    action = "inspect_condition_result_and_choose_supported_target_or_solver_policy"
  ))
}


.dpprior_fit_diagnostics_extension <- function(
    fit, M_selected = NULL, warning_policy = NULL,
    allow_approximate = FALSE) {
  raw <- .dpprior_fit_exact_raw(
    .dpprior_require_schema(fit, kind = "fit", allow_legacy = FALSE)
  )
  parameters <- raw[["parameters", exact = TRUE]]
  if (is.null(parameters)) {
    .dpprior_fit_abort(
      "Fit-attached diagnostics require a public canonical parameter candidate.",
      "diagnostic_candidate_unavailable", "dpprior_diagnostics_input_error",
      result = fit, action = "refit_to_obtain_a_public_candidate"
    )
  }
  orders <- raw[["computation", exact = TRUE]][["orders", exact = TRUE]]
  if (is.null(M_selected)) {
    M_selected <- if (identical(raw[["mode", exact = TRUE]], "a1_proxy")) {
      .QUAD_NODES_DEFAULT
    } else {
      orders[["M_selected", exact = TRUE]]
    }
  }
  M_selected <- as.integer(M_selected)
  M_required <- as.integer(max(2L * M_selected, M_selected + 40L))
  M_verification <- if (identical(raw[["mode", exact = TRUE]], "a1_proxy")) {
    M_required
  } else {
    orders[["M_verification_used", exact = TRUE]]
  }
  if (is.na(M_selected) || M_selected < 10L ||
      M_selected > .QUADRATURE_MAX_NODES ||
      is.null(M_verification) || M_required > .QUADRATURE_MAX_NODES ||
      M_verification > .QUADRATURE_MAX_NODES) {
    .dpprior_fit_abort(
      paste(
        "Fit-attached diagnostics require selected and independent",
        "verification orders within the supported quadrature ceiling."
      ),
      "diagnostic_order_unavailable", "dpprior_diagnostics_order_error",
      result = fit, action = "use_M_at_most_256_or_disable_diagnostics",
      actual = list(
        M_selected = M_selected, M_verification_required = M_required,
        M_verification_used = M_verification
      ), expected = sprintf("orders in [10,%d]", .QUADRATURE_MAX_NODES)
    )
  }
  M_verification <- as.integer(M_verification)
  authority <- list(
    method = "fresh_component_specific_diagnostics",
    M_selected = M_selected,
    M_verification_required = M_required,
    M_verification_used = M_verification,
    absolute_tolerance = 1e-10,
    relative_tolerance = 1e-8,
    pmf_mass_tolerance = .TOL_PMF_SUM,
    warning_policy = warning_policy,
    allow_approximate = allow_approximate
  )
  a <- parameters[["a", exact = TRUE]]
  b <- parameters[["b", exact = TRUE]]
  J <- raw[["J", exact = TRUE]]
  truth <- .diagnostic_canonical_truth(
    parameters, J, M_selected, M_verification,
    authority[["absolute_tolerance"]], authority[["relative_tolerance"]]
  )
  authority$evidence <- truth$evidence
  selected_K <- truth$selected$K
  selected_pmf <- selected_K$pmf
  selected_weight <- truth$selected$weights$mean
  selected_rho <- truth$selected$coclustering
  passed <- truth$component_pass
  status <- ifelse(passed, "converged", "approximate")
  usable <- passed | (!passed & allow_approximate)

  policy_results <- if (is.null(warning_policy)) {
    list()
  } else if (identical(
    warning_policy[["estimand", exact = TRUE]], "W_SB"
  )) {
    value <- as.numeric(.diagnostic_wsb_tail(
      warning_policy[["weight_threshold", exact = TRUE]], a, b
    ))
    outcome <- if (identical(
      warning_policy[["direction", exact = TRUE]], "above"
    )) {
      if (value > warning_policy[["action_threshold", exact = TRUE]]) {
        "triggered"
      } else "not_triggered"
    } else if (value <
               warning_policy[["action_threshold", exact = TRUE]]) {
      "triggered"
    } else "not_triggered"
    list(list(
      estimand = "W_SB",
      direction = warning_policy[["direction", exact = TRUE]],
      threshold = warning_policy[["action_threshold", exact = TRUE]],
      value = value,
      lower = NULL,
      upper = NULL,
      outcome = outcome,
      basis = "exact_tail_probability"
    ))
  } else {
    list(list(
      estimand = "W_max",
      direction = warning_policy[["direction", exact = TRUE]],
      threshold = warning_policy[["action_threshold", exact = TRUE]],
      value = NULL,
      lower = NULL,
      upper = NULL,
      outcome = "indeterminate",
      basis = "backend_unavailable"
    ))
  }
  triggered <- length(policy_results) == 1L && identical(
    policy_results[[1L]][["outcome", exact = TRUE]], "triggered"
  )
  warning_message <- if (triggered) {
    sprintf(
      "Explicit W_SB policy triggered: P(W_SB %s %.6g) is %.6g against action threshold %.6g.",
      if (identical(
        warning_policy[["direction", exact = TRUE]], "above"
      )) ">" else "<",
      warning_policy[["weight_threshold", exact = TRUE]],
      policy_results[[1L]][["value", exact = TRUE]],
      warning_policy[["action_threshold", exact = TRUE]]
    )
  } else character()

  list(
    authority = authority,
    policy_results = policy_results,
    warnings = warning_message,
    alpha = list(
      status = unname(status[["alpha"]]),
      usable = unname(usable[["alpha"]]),
      verified = unname(passed[["alpha"]]),
      mean = a / b,
      CV = 1 / sqrt(a)
    ),
    K = list(
      status = unname(status[["K"]]),
      usable = unname(usable[["K"]]),
      verified = unname(passed[["K"]]),
      mean = unname(selected_K[["mean"]]),
      variance = unname(selected_K[["variance"]]),
      pmf = selected_pmf,
      M = M_selected
    ),
    weights = list(
      status = unname(status[["weights"]]),
      usable = unname(usable[["weights"]]),
      verified = unname(passed[["weights"]]),
      mean = selected_weight
    ),
    coclustering = list(
      status = unname(status[["coclustering"]]),
      usable = unname(usable[["coclustering"]]),
      verified = unname(passed[["coclustering"]]),
      mean = unname(selected_rho[["mean"]]),
      variance = unname(selected_rho[["variance"]])
    )
  )
}


.dpprior_fit_attach_diagnostics <- function(fit, M, warning_policy) {
  raw <- .dpprior_fit_exact_raw(
    .dpprior_require_schema(fit, kind = "fit", allow_legacy = FALSE)
  )
  M_selected <- if (identical(raw[["mode", exact = TRUE]], "a1_proxy")) {
    as.integer(M)
  } else {
    raw[["computation", exact = TRUE]][["orders", exact = TRUE]][[
      "M_selected", exact = TRUE
    ]]
  }
  diagnostics <- tryCatch(
    .dpprior_fit_diagnostics_extension(
      fit, M_selected = M_selected, warning_policy = warning_policy,
      allow_approximate = FALSE
    ),
    error = function(error) error
  )
  if (inherits(diagnostics, "condition")) {
    if (inherits(diagnostics, "dpprior_diagnostics_error") &&
        identical(diagnostics[["result"]], fit)) stop(diagnostics)
    .dpprior_fit_abort(
      paste("Fit-attached diagnostics failed:", conditionMessage(diagnostics)),
      "fit_diagnostics_computation_failed",
      "dpprior_diagnostics_computation_error",
      result = fit, action = "inspect_parameters_and_quadrature_orders",
      cause = list(
        class = class(diagnostics)[[1L]], code = diagnostics[["code"]],
        message = conditionMessage(diagnostics)
      )
    )
  }
  wrapper_resource <- raw[["computation", exact = TRUE]][[
    "resources", exact = TRUE
  ]][["wrapper", exact = TRUE]]
  target_K <- raw[["target", exact = TRUE]][["K", exact = TRUE]]
  with_diagnostics <- .dpprior_fit_rebuild(
    fit, target_K, wrapper_resource, diagnostics = diagnostics
  )
  component_status <- vapply(
    c("alpha", "K", "weights", "coclustering"),
    function(name) diagnostics[[name, exact = TRUE]][["status", exact = TRUE]],
    character(1)
  )
  if (any(component_status == "approximate")) {
    .dpprior_fit_abort(
      paste(
        "Fit-attached diagnostics are approximate; the canonical fit is",
        "retained in condition$result for review."
      ),
      "fit_diagnostics_approximate",
      "dpprior_diagnostics_approximation_error",
      result = with_diagnostics,
      action = "increase_M_or_set_check_diagnostics_FALSE"
    )
  }
  with_diagnostics
}


.dpprior_fit_resignal_backend <- function(condition, requested_target,
                                          requested_dispatch,
                                          wrapper_resource) {
  condition_result <- tryCatch(
    condition[["result", exact = TRUE]], error = function(error) NULL
  )
  canonical_result <- if (is.null(condition_result)) NULL else tryCatch(
    .dpprior_require_schema(
      condition_result, kind = "fit", allow_legacy = FALSE
    ),
    error = function(error) NULL
  )
  if (!is.null(canonical_result)) {
    rebound <- tryCatch(
      .dpprior_fit_bind_backend(
        canonical_result, requested_target, requested_dispatch,
        wrapper_resource
      ),
      error = function(error) error
    )
    if (inherits(rebound, "condition")) {
      .dpprior_fit_abort(
        paste(
          "A backend condition carried a canonical result that failed",
          "wrapper cross-binding."
        ),
        "backend_condition_result_mismatch", "dpprior_backend_contract_error",
        result = requested_target,
        action = "refit_with_the_matching_current_backend",
        cause = list(
          class = class(rebound)[[1L]],
          code = rebound[["code", exact = TRUE]] %||% "unknown",
          message = conditionMessage(rebound)
        )
      )
    }
    condition_raw <- unclass(condition)
    condition_raw[["result"]] <- rebound
    class(condition_raw) <- class(condition)
    stop(condition_raw)
  }

  if (inherits(condition, "dpprior_condition")) {
    condition_raw <- unclass(condition)
    condition_raw[["result"]] <- requested_target
    if (is.null(condition_raw[["action", exact = TRUE]])) {
      condition_raw[["action"]] <- "revise_the_canonical_target_or_method"
    }
    class(condition_raw) <- class(condition)
    stop(condition_raw)
  }

  .dpprior_fit_abort(
    paste("Calibration backend failed:", conditionMessage(condition)),
    "backend_raw_error", "dpprior_backend_contract_error",
    result = requested_target,
    action = "inspect_the_typed_backend_contract",
    cause = list(
      class = class(condition)[[1L]], message = conditionMessage(condition)
    )
  )
}


#' Fit a Gamma prior for the concentration parameter
#'
#' Specify how many clusters the `J` units in a study might occupy.
#' With a target mean and variance, the default method (A2-MN) seeks
#' a Gamma prior that matches those moments at the specified `J`.
#' With a target distribution, the default method (A2-KL) minimizes
#' the Kullback-Leibler divergence from the target to the fitted
#' distribution numerically.
#'
#' @param J Number of units to be clustered, up to 500. Use the same
#'   `J` as in `target_K`. At least three units are needed to identify
#'   both Gamma parameters from the cluster count.
#' @param mu_K,var_K Target mean and variance of the number of occupied
#'   clusters. If only the mean is supplied, `confidence = "medium"`
#'   determines the variance.
#' @param confidence One of `"low"`, `"medium"`, or `"high"`. These multiply
#'   `mu_K - 1` by 5, 2.5, or 1.5, respectively, to obtain the target
#'   variance. Omit this argument when specifying uncertainty another way.
#' @param method Use `"A2-MN"` to match moments, `"A1"` for approximate
#'   starting values, or `"A2-KL"` to fit a distribution. If the target
#'   contains a probability mass function, only `"A2-KL"` applies.
#' @param target_pmf Probabilities for counts 1 through `J`.
#'   See [DPprior_target_K()] for allowed forms.
#' @param check_diagnostics If `TRUE`, also check the implied distributions
#'   of the concentration parameter, the count, and the weights.
#' @param warn_dominance Deprecated. Use `warning_policy` instead.
#' @param M Number of quadrature nodes, an integer of at least 10 (default
#'   80). For either A2 method or when requesting diagnostics, use at most
#'   256. Verification requires at least `max(2 * M, M + 40)` nodes and
#'   allows at most 512. Specifying `M` disables the automatic retry below.
#' @param verbose If `TRUE`, print progress during fitting.
#' @param warning_policy Optional list with exactly four entries in this
#'   order. Name them `estimand`, `direction`, `weight_threshold`, and
#'   `action_threshold`. See [DPprior_diagnostics()] for the allowed
#'   values. The rule requires `check_diagnostics = TRUE`. For older
#'   calls using `threshold` in place of `weight_threshold`, this function
#'   accepts the four entries in any order. For the direction printed
#'   in a warning, see Interpreting warnings below.
#' @param a1_projection For A1 only. The default `"error"` rejects an
#'   infeasible target. For a variance at or below `mu_K - 1`, use
#'   `"nearest"` with a directly specified `var_K` to allow an adjustment.
#'   The adjusted variance must still be feasible for `J`.
#' @param cv_K Target standard deviation divided by the expected count.
#' @param K_interval List specifying an interval for the count. See
#'   [DPprior_target_K()] for the interpretation of each family.
#' @param target_K A target made by [DPprior_target_K()]. When supplied,
#'   omit all the other arguments that specify the count target.
#' @param ... Must be empty.
#'
#' @details
#' At a fixed `J`, choose one way to express uncertainty. For example,
#' `mu_K = 5` with medium confidence gives a variance of 10. To ask
#' for a variance of 8 instead, supply `var_K = 8` and omit `confidence`.
#' If the number of units changes, reconsider the target and repeat the
#' calibration. With just two units, the count takes only two values
#' and its mean determines its variance.
#'
#' A1 gives an approximation. A2-MN refines the starting values at the
#' study's sample size. Output marked `"A2-MN+profile"` or `"A2-MN+NM"`
#' identifies the alternative numerical method used to match the same
#' moments. See [DPprior_a2_newton()].
#'
#' If an A2-MN fit with low confidence passes its
#' checks but a subsequent diagnostic fails the numerical approximation
#' check, the function can retry once with 160 nodes and verify with 320.
#' This retry requires that `M` was omitted. If the result is named
#' `fit`, inspect the first attempt in `fit$request_state$previous`.
#'
#' For A2-KL with a moment target, the function constructs a discrete
#' distribution from a scaled chi-squared variable. Convergence alone
#' does not establish a global minimum. Inspect the fitted probabilities
#' and the search limits, particularly when the objective is nearly flat.
#' See [DPprior_a2_kl()] for control of the search.
#'
#' @section Interpreting warnings:
#' For `estimand = "W_SB"` the probability is always that the weight
#' **exceeds** `weight_threshold`. The direction compares this probability
#' with `action_threshold`. With `direction = "below"`, the warning from
#' this function in version 3.0.0 prints the wrong sign inside the
#' probability. For example, at `J = 50`, `mu_K = 5` and `var_K = 8`,
#' the probability of exceeding 0.5 is about 0.4815. A warning at an
#' action threshold of 0.5 means that 0.4815 is below 0.5.
#' Check the probability with [prob_wsb_exceeds()]. For `"W_max"` the
#' policy here reports `"indeterminate"`. Use [prob_wmax_exceeds()]
#' to examine that probability separately.
#'
#' @return A `DPprior_fit` object. For a fit named `fit`, inspect
#'   `as.data.frame(fit)`. The `status` column describes how the computation
#'   ended. The `scope` column tells which part of the analysis the checks
#'   cover. The `complete` flag indicates whether the request was completed.
#'   The `verified` and `usable` flags refer to the result within that scope.
#'
#'   Before using a count fit in a model, look for `scope = "verified"`
#'   and three true flags. An incomplete request cannot supply a checked
#'   prior. A1 gives starting values (`"initialization_only"`).
#'   With `check_diagnostics = FALSE`, an A2-MN or A2-KL fit can
#'   have three true flags with scope `"fit_only"`. You can inspect the
#'   calibration or use it as the starting point for [DPprior_dual_hard()]
#'   or [DPprior_dual_soft()]. Repeat the count fit with diagnostics
#'   before using its parameters in a model.
#'
#'   `fit$parameters$a` is the shape and `fit$parameters$b` is the rate.
#'   Compare `fit$target$K$implied` with `fit$achieved$K` and inspect
#'   `fit$residuals`. The fields `computation`, `verification`, and
#'   `provenance` record attempts, checks, and how the target was obtained.
#'   Use these nested fields in new code. If calibration signals a condition
#'   caught as `e`, `e$result` may contain the target or a partial result.
#'
#' @examples
#' fit <- DPprior_fit(J = 50, mu_K = 5)
#' as.data.frame(fit)[c("status", "scope", "complete", "verified", "usable")]
#' fit$parameters
#' fit$achieved$K[c("mean", "variance")]
#'
#' target <- DPprior_target_K(J = 50, mu_K = 5, var_K = 8)
#' count <- DPprior_fit(50, target_K = target, check_diagnostics = FALSE)
#' as.data.frame(count)[c("scope", "complete", "verified", "usable")]
#'
#' # At two sites the count cannot identify both parameters.
#' tryCatch(DPprior_fit(2L, 1.4, 0.24),
#'          dpprior_inverse_domain_error = function(e) e$code)
#' @concept elicitation
#' @family elicitation functions
#' @export
DPprior_fit <- function(J, mu_K = NULL, var_K = NULL,
                        confidence = c("medium", "low", "high"),
                        method = c("A2-MN", "A1", "A2-KL"),
                        target_pmf = NULL,
                        check_diagnostics = TRUE,
                        warn_dominance = NULL,
                        M = .QUAD_NODES_DEFAULT,
                        verbose = FALSE,
                        warning_policy = NULL,
                        a1_projection = c("error", "nearest"),
                        cv_K = NULL, K_interval = NULL,
                        target_K = NULL, ...) {
  M_explicit <- !missing(M)
  method_was_missing <- missing(method)
  confidence_explicit <- !missing(confidence)
  projection_explicit <- !missing(a1_projection)
  requested_method <- if (method_was_missing) NULL else method

  dots <- match.call(expand.dots = FALSE)[["...", exact = TRUE]]
  if (!is.null(dots) && length(dots)) {
    dot_names <- names(dots)
    if (is.null(dot_names)) dot_names <- rep("<unnamed>", length(dots))
    dot_names[!nzchar(dot_names)] <- "<unnamed>"
    .dpprior_abort_invalid(
      sprintf(
        "Unknown DPprior_fit argument(s) in ...: %s.",
        paste(unique(dot_names), collapse = ", ")
      ),
      c("dpprior_unknown_control_error", "dpprior_fit_control_error"),
      "...", dot_names, "no additional arguments", "unknown_control"
    )
  }

  assert_valid_J(J)
  J <- as.integer(J)
  check_diagnostics <- .dpprior_validate_control(
    check_diagnostics, "check_diagnostics", type = "logical"
  )
  verbose <- .dpprior_validate_control(verbose, "verbose", type = "logical")
  M <- .as_integer_scalar(M, "M", min = 10L)
  method <- .dpprior_fit_match_arg(
    method, c("A2-MN", "A1", "A2-KL"), "method",
    "dpprior_method_error"
  )
  a1_projection <- .dpprior_fit_match_arg(
    a1_projection, c("error", "nearest"), "a1_projection",
    "dpprior_a1_projection_policy_error"
  )

  if (!is.null(warn_dominance)) {
    warn_dominance <- .dpprior_validate_control(
      warn_dominance, "warn_dominance", type = "logical"
    )
    if (isTRUE(warn_dominance)) {
      if (!is.null(warning_policy)) {
        .dpprior_abort_invalid(
          "warning_policy conflicts with deprecated warn_dominance=TRUE",
          c("dpprior_warning_policy_error", "dpprior_conflicting_input"),
          "warning_policy/warn_dominance",
          list(warning_policy = warning_policy,
               warn_dominance = warn_dominance),
          "one warning policy", "conflicting_warning_policy"
        )
      }
      .dpprior_warn(
        paste(
          "warn_dominance is deprecated; translating only to the explicit",
          "legacy W_SB policy P(W_SB > 0.5) > 0.4."
        ),
        "dpprior_deprecated_warning", "warn_dominance", TRUE,
        "warning_policy with estimand='W_SB'", "deprecated_warn_dominance"
      )
      warning_policy <- list(
        estimand = "W_SB", direction = "above",
        weight_threshold = 0.5, action_threshold = 0.4
      )
    }
  }
  warning_policy <- .dpprior_fit_validate_warning_policy(warning_policy)
  if (!is.null(warning_policy) && !check_diagnostics) {
    .dpprior_abort_invalid(
      "warning_policy requires check_diagnostics = TRUE",
      "dpprior_warning_policy_error", "warning_policy", warning_policy,
      "check_diagnostics = TRUE", "diagnostics_disabled"
    )
  }

  target_argument <- if (is.null(target_K)) "scalar_arguments" else "target_K"
  if (!is.null(target_K)) {
    scalar_conflicts <- c(
      if (!is.null(mu_K)) "mu_K",
      if (!is.null(var_K)) "var_K",
      if (confidence_explicit) "confidence",
      if (!is.null(cv_K)) "cv_K",
      if (!is.null(K_interval)) "K_interval",
      if (!is.null(target_pmf)) "target_pmf"
    )
    if (length(scalar_conflicts)) {
      .dpprior_fit_abort(
        sprintf(
          "target_K cannot be combined with scalar target argument(s): %s.",
          paste(scalar_conflicts, collapse = ", ")
        ),
        "target_K_scalar_conflict", "dpprior_target_method_conflict",
        result = tryCatch(
          .dpprior_require_schema(target_K, kind = "target"),
          error = function(error) NULL
        ),
        action = "supply_either_target_K_or_scalar_target_arguments",
        actual = scalar_conflicts, expected = "one target authority"
      )
    }
    target_K <- .dpprior_fit_require_target(target_K, J)
  } else {
    source_names <- c(
      if (!is.null(var_K) && is.null(target_pmf)) "var_K",
      if (confidence_explicit) "confidence",
      if (!is.null(cv_K)) "cv_K",
      if (!is.null(K_interval)) "K_interval",
      if (!is.null(target_pmf)) "target_pmf"
    )
    if (length(source_names) == 0L) {
      confidence <- "medium"
      source_names <- "confidence"
    }
    if (length(source_names) != 1L) {
      .dpprior_abort_invalid(
        sprintf(
          "Supply exactly one uncertainty source; received: %s.",
          paste(source_names, collapse = ", ")
        ),
        c("dpprior_uncertainty_source_conflict", "dpprior_conflicting_input"),
        "uncertainty", source_names, "exactly one source",
        "multiple_uncertainty_sources"
      )
    }
    confidence_used <- if (identical(source_names, "confidence")) {
      .dpprior_fit_match_arg(
        confidence, c("medium", "low", "high"), "confidence",
        "dpprior_confidence_error"
      )
    } else NULL
    target_K <- .dp_target_K(
      J = J, mu_K = mu_K, var_K = var_K,
      confidence = confidence_used, cv_K = cv_K,
      K_interval = K_interval, target_pmf = target_pmf,
      inverse = !identical(method, "A1")
    )
    target_K <- .dp_target_K_stop_unusable(target_K)
  }

  target_raw <- .dpprior_fit_exact_raw(target_K)
  target_kind <- target_raw[["kind", exact = TRUE]]
  has_target_pmf <- !is.null(target_raw[["pmf", exact = TRUE]])
  if (method_was_missing && has_target_pmf) method <- "A2-KL"
  if (has_target_pmf && !identical(method, "A2-KL")) {
    .dpprior_fit_abort(
      "A canonical PMF or interval target requires method = 'A2-KL'.",
      "target_pmf_wrong_method", "dpprior_target_method_conflict",
      result = target_K, action = "use_A2_KL",
      field = "method", actual = method, expected = "A2-KL"
    )
  }
  if (!has_target_pmf && identical(method, "A2-KL") &&
      !identical(target_kind, "moments")) {
    .dpprior_fit_abort(
      "A2-KL without a PMF requires a canonical moments target.",
      "a2_kl_target_kind_unsupported", "dpprior_target_method_conflict",
      result = target_K, action = "use_A2_MN_or_supply_a_strict_PMF",
      field = "target_K$kind", actual = target_kind, expected = "moments"
    )
  }
  if (projection_explicit && !identical(method, "A1")) {
    .dpprior_abort_invalid(
      "a1_projection can only be supplied with method = 'A1'",
      c("dpprior_a1_projection_policy_error", "dpprior_conflicting_input"),
      "a1_projection", a1_projection, "method = 'A1'",
      "a1_projection_wrong_method"
    )
  }
  implied <- target_raw[["implied", exact = TRUE]]
  implied_mean <- implied[["mean", exact = TRUE]]
  implied_variance <- implied[["variance", exact = TRUE]]
  if (J >= 2L && !identical(method, "A1")) {
    request <- target_raw[["request", exact = TRUE]]
    if (has_target_pmf) {
      if (identical(target_argument, "scalar_arguments")) {
        request <- list(J = J, mu_K = mu_K, var_K = var_K,
                        target_pmf = target_pmf, K_interval = K_interval)
      }
      .dp_assert_inverse_pmf(J, target_raw[["pmf", exact = TRUE]], request)
    } else if (identical(target_argument, "target_K")) {
      # Scalar inputs were checked when deriving the requested variance.
      .dp_assert_inverse(J, implied_mean, implied_variance, request)
    }
  }
  if (identical(method, "A1") && identical(a1_projection, "nearest") &&
      implied_variance <= implied_mean - 1 &&
      !identical(.dpprior_fit_target_route(target_K), "direct_variance")) {
    .dpprior_fit_abort(
      paste(
        "A1 projection of a derived confidence/CV route cannot preserve both",
        "derivation steps in the canonical target; use a direct variance target."
      ),
      "a1_projection_derived_route_unsupported",
      "dpprior_a1_projection_policy_error",
      result = target_K, action = "construct_a_direct_variance_target"
    )
  }
  if (J == 1L) {
    .dpprior_fit_abort(
      paste(
        "K_1 is identically one for every positive Gamma prior, so a and b",
        "are not identified."
      ),
      "calibration_nonidentifiable_j1",
      "dpprior_calibration_nonidentifiable",
      result = target_K, action = "increase_J_or_specify_alpha_directly"
    )
  }

  attempt <- function(M) {
    wrapper_resource <- .dpprior_fit_wrapper_resource(
      target_K, target_argument, method_was_missing, requested_method,
      method, M, check_diagnostics, warning_policy,
      a1_projection, projection_explicit
    )

    backend <- tryCatch(
      switch(
        method,
        A1 = {
          if (verbose) message("Using A1 closed-form approximation")
          DPprior_a1(
            J, implied_mean, implied_variance, projection = a1_projection
          )
        },
        `A2-MN` = {
          if (verbose) message("Using A2-MN Newton refinement")
          DPprior_a2_newton(
            J, implied_mean, implied_variance, M = M, verbose = verbose
          )
        },
        `A2-KL` = {
          if (verbose) message("Using A2-KL divergence minimization")
          if (has_target_pmf) {
            DPprior_a2_kl(
              J, target = target_raw[["pmf", exact = TRUE]],
              method = "pmf", M = M, verbose = verbose
            )
          } else {
            DPprior_a2_kl(
              J, target = list(
                mu_K = implied_mean, var_K = implied_variance
              ),
              method = "chisq", M = M, verbose = verbose
            )
          }
        }
      ),
      error = function(error) error
    )
    if (inherits(backend, "condition")) {
      .dpprior_fit_resignal_backend(
        backend, target_K, method, wrapper_resource
      )
    }

    fit <- tryCatch(
      .dpprior_fit_bind_backend(backend, target_K, method, wrapper_resource),
      error = function(error) error
    )
    if (inherits(fit, "condition")) {
      if (inherits(fit, "dpprior_fit_error")) stop(fit)
      .dpprior_fit_abort(
        paste("Backend canonical cross-binding failed:", conditionMessage(fit)),
        "backend_schema_binding_failed", "dpprior_backend_contract_error",
        result = target_K, action = "use_a_current_canonical_backend",
        cause = list(
          class = class(fit)[[1L]],
          code = fit[["code", exact = TRUE]] %||% "unknown",
          message = conditionMessage(fit)
        )
      )
    }

    # The profile fit has already been verified at the backend. Until the
    # requested components are attached its outward-facing flags stay false.
    pending_profile <- check_diagnostics && .dp_is_profile(unclass(fit)) &&
      isTRUE(unclass(fit)$verification$passed) && is.null(unclass(fit)[["diagnostics"]])
    if (!pending_profile) fit <- .dpprior_fit_stop_unusable_backend(fit, method)

    if (check_diagnostics) {
      fit <- .dpprior_fit_attach_diagnostics(fit, M, warning_policy)
    }
    .dpprior_validate_result_v1(fit)

    if (check_diagnostics) {
      diagnostics <- .dpprior_fit_exact_raw(fit)[["diagnostics", exact = TRUE]]
      warnings <- diagnostics[["warnings", exact = TRUE]]
      if (length(warnings)) {
        .dpprior_warn(
          warnings[[1L]],
          c("dpprior_diagnostic_policy_warning", "dpprior_estimand_warning"),
          "warning_policy", warning_policy,
          "explicit estimand-specific user policy", "policy_triggered"
        )
      }
    }
    fit
  }
  .dp_run_request(attempt, M, M_explicit)
}


#' Check the structure of an A1 fit
#'
#' Fit the starting approximation for 20 units, a mean count of 4 and
#' a variance of 8. The check skips diagnostics.
#'
#' @param verbose If `TRUE`, report success.
#' @return Invisible `TRUE` on success. A failed check raises an error.
#' @keywords internal
verify_DPprior_fit <- function(verbose = TRUE) {
  verbose <- .dpprior_validate_control(verbose, "verbose", type = "logical")
  fit <- DPprior_fit(
    J = 20L, mu_K = 4, var_K = 8, method = "A1",
    check_diagnostics = FALSE, verbose = FALSE
  )
  .dpprior_validate_result_v1(fit)
  if (verbose) message("DPprior_fit canonical wrapper verification passed")
  invisible(TRUE)
}
