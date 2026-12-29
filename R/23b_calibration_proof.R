# A result with a replaced integral has a different numerical authority.
# The order pair describes the original GL attempt only. The actual
# orders, tail bounds, and independent integrals travel with the result.
.dp_kl_proof <- function(fit, bundle) {
  meta <- bundle$metadata
  if (!identical(meta$engine, "log-gamma-legendre")) return(NULL)
  check <- meta$verification
  attempts <- check$attempts
  # Cache occupancy can change between calls or after saveRDS().
  for (section in c("selected", "verification")) {
    if (!is.null(attempts$gauss_laguerre[[section]]$node_rule$node_rule)) {
      attempts$gauss_laguerre[[section]]$node_rule$node_rule$cache_hit <- NULL
    }
  }
  stopifnot(isTRUE(check$passed), isTRUE(attempts$fallback$passed),
            identical(meta$reason, "alternative_independently_verified"))
  for (key in c("selected", "verification")) {
    snap <- if (key == "selected") fit$verification$selected_snapshot else
      fit$verification$verifier_snapshot
    p <- .a2_kl_validate_mathematical_pmf(exp(bundle[[key]]), "induced_pmf",
                                          expected_length = fit$J)
    stopifnot(.dp_same_record(as.numeric(p), snap$achieved$K$pmf))
  }
  list(quantity = "distribution", selected = meta$engine, verifier = "log-gamma-chebyshev",
       reason = attempts$original_reason, orders = meta$orders,
       selected_log_pmf = bundle$selected, verifier_log_pmf = bundle$verification,
       attempts = attempts)
}

# Keep the public snapshot labels and the copy in the optimizer's candidate
# ledger consistent. No calculation depends on a compatibility view.
.dp_kl_labels <- function(x, extended) {
  choose <- function(actual, legacy) if (extended) actual else legacy
  first <- choose("log-gamma-legendre", "selected_order")
  higher <- choose("log-gamma-chebyshev", "independent_verifier")
  label <- function(s, source) {
    s$source <- source
    s$achieved$K$source <- source
    s
  }
  x$achieved$K$source <- first
  x$verification$selected_snapshot <- label(x$verification$selected_snapshot, first)
  x$verification$verifier_snapshot <- label(x$verification$verifier_snapshot, higher)
  ledger <- x$computation$candidate_evaluations
  for (i in seq_along(ledger)) {
    if (isTRUE(ledger[[i]]$selected)) {
      ledger[[i]]$selected_snapshot <- label(ledger[[i]]$selected_snapshot, first)
    }
  }
  x$computation$candidate_evaluations <- ledger
  x$computation$orders$selected_reason <- choose(
    "requested GL order; selected PMF from log-gamma-legendre", "selected_order_public_output")
  x$computation$orders$verification_used_reason <- choose(
    "GL audit order; verification PMF from log-gamma-chebyshev",
    "independent_higher_order_recomputation")
  x$verification$method <- choose(
    "log-gamma-legendre PMF and log-gamma-chebyshev verification after GL audit",
    "fresh higher-order marginal PMF and direct-moment audit")
  x
}

.dp_attach_integration <- function(x, proof) {
  x$schema$version <- 2L
  if (!is.null(x$computation$resources$wrapper))
    x$computation$resources$wrapper$contract <- "canonical_dpprior.result/2_integration"
  if (identical(x$mode, "a2_kl")) x <- .dp_kl_labels(x, TRUE)
  x$integration <- proof
  x
}

.dp_with_integration <- function(x, proof) {
  if (!is.null(proof)) x <- .dp_attach_integration(x, proof)
  .dpprior_validate_object(x)
  x
}

# Private structural view for the shared field validator and constructor.
# Only the full result, after a new independent replay, may leave this API.
.dp_integration_view <- function(x) {
  x$schema$version <- 1L
  x$integration <- NULL
  if (!is.null(x$computation$resources$wrapper))
    x$computation$resources$wrapper$contract <- "canonical_dpprior.result/1_passthrough"
  if (identical(x$mode, "a2_kl")) x <- .dp_kl_labels(x, FALSE)
  x
}

.dp_validate_integration <- function(x) {
  require_proof <- function(ok) .dpprior_schema_require(
    isTRUE(ok), "calibration_integral", "result.integration",
    "the complete first-mass or distribution evidence reproduced from the original parameters")
  classes <- class(x)
  x <- unclass(x)
  require_proof(is.list(x[["integration", exact = TRUE]]) &&
                  (identical(x$mode, "a2_moment") || identical(x$mode, "a2_kl")))
  base <- .dp_integration_view(x)
  class(base) <- classes
  .dpprior_validate_result_v1_impl(base, integration_pending = TRUE)
  base <- unclass(base)
  J <- base$J
  a <- base$parameters$a
  b <- base$parameters$b
  M <- base$computation$orders$M_selected
  higher <- base$computation$orders$M_verification_used
  if (identical(base$mode, "a2_moment")) {
    target <- .dpprior_result_target_moments(unclass(base$target$K))
    values <- .a2_schema_fresh_evidence(J, a, b, M, higher, target, base$tolerances)
    require_proof(values$ok && values$passed && base$verified && base$usable)
    for (key in c("selected", "verifier")) {
      snapshot <- base$verification[[paste0(key, "_snapshot")]]$achieved$K
      require_proof(.dp_same_record(values[[key]], c(mean = snapshot$mean, variance = snapshot$variance)))
    }
    check <- .dp_newton_certificate(J, a, b, target, M, higher, base$tolerances, values,
                                    resolve_floor = !.dp_v300_backend(base))
    require_proof(check$ok)
    fresh <- check$integration
  } else {
    tol <- base$tolerances$distribution$order
    bundle <- .a2_kl_induced_log_pmf(J, a, b, compute_log_stirling(J), M, higher,
                                     tol$pmf_absolute, tol$pmf_relative)
    fresh <- .dp_kl_proof(base, bundle)
  }
  require_proof(!is.null(fresh) && 
                  .dp_same_record(x, .dp_attach_integration(base, fresh), base$achieved$K$variance))
  class(x) <- classes
  invisible(x)
}

# A v1 label cannot make a replaced component optional. Recompute the
# required authority from canonical parameters, never from a stored flag.
# Legacy migrations have their own (non-native) verification contract.
.dp_check_native_integrals <- function(raw) {
  mode <- raw$mode
  approved <- isTRUE(raw$verified) && isTRUE(raw$usable)
  if (!approved && !identical(mode, "a2_kl")) return(invisible(NULL))
  if (!mode %in% c("a2_moment", "a2_kl")) return(invisible(NULL))
  expected <- if (mode == "a2_moment") "R/11_a2_newton.R:DPprior_a2_newton" else
    "R/12_a2_kl.R:DPprior_a2_kl"
  if (!identical(raw$provenance$backend$implementation, expected)) return(invisible(NULL))
  J <- raw$J
  a <- raw$parameters$a
  b <- raw$parameters$b
  M <- raw$computation$orders$M_selected
  higher <- raw$computation$orders$M_verification_used
  # Historical Newton records predate the result/2 integration proof.
  # Replay both original orders for display only. The reader still rejects
  # current-looking requests, changed moments and old results used as parents.
  if (mode == "a2_moment" && .dp_v20_backend(raw) &&
      !any(c("calibration_request", "capped_requests", "request_contract") %in%
           names(raw$computation$resources)) &&
      is.null(raw[["diagnostics"]]$authority[["evidence"]]) &&
      identical(.dp_effective_state(raw)$usable, FALSE)) {
    replay <- function(snapshot, order) {
      recorded <- snapshot$achieved$K
      fresh <- .dp_v20_moments(J, a, b, order)
      identical(snapshot$M, order) && identical(recorded$M, order) &&
        .dpprior_legacy_numeric_close(recorded$mean, fresh$mean) &&
        .dpprior_legacy_numeric_close(recorded$variance, fresh$var)
    }
    valid <- tryCatch(
      replay(raw$verification$selected_snapshot, M) &&
        replay(raw$verification$verifier_snapshot, higher),
      error = function(e) FALSE
    )
    .dpprior_schema_require(valid, "historical_moments", "result.verification",
      "both original 2.0.0 quadrature snapshots at their recorded orders")
    return(invisible(NULL))
  }
  valid <- tryCatch({
    if (mode == "a2_moment") {
      target <- .dpprior_result_target_moments(unclass(raw$target$K))
      values <- .a2_schema_fresh_evidence(J, a, b, M, higher, target, raw$tolerances)
      cert <- .dp_newton_certificate(J, a, b, target, M, higher, raw$tolerances, values,
                                     resolve_floor = !.dp_v300_backend(raw))
      isTRUE(values$passed) && isTRUE(cert$ok) && is.null(cert$integration)
    } else {
      tol <- raw$tolerances$distribution$order
      actual <- .a2_kl_induced_log_pmf(J, a, b, compute_log_stirling(J), M, higher,
                                      tol$pmf_absolute, tol$pmf_relative)
      (!approved || isTRUE(actual$metadata$verification$passed)) &&
        !identical(actual$metadata$engine, "log-gamma-legendre")
    }
  }, error = function(e) FALSE)
  .dpprior_schema_require(valid, "integration_required", "result.integration",
    "independently validated GL evidence or the required result/2 integration record")
  invisible(NULL)
}
