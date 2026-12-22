# A requested tolerance above the policy cap cannot be recovered from the
# effective settings alone. Keep the exceptions with the solver record.
.dp_capped_requests <- function(request) {
  caps <- c(tol_F = 1e-8, tol_rel = 1e-8, tol_step = 1e-10,
            verification_abs_tol = 1e-10, verification_rel_tol = 1e-8)
  keys <- names(caps)[vapply(names(caps), function(k) request[[k]] > caps[[k]], logical(1))]
  if (length(keys)) request[keys] else NULL
}

# Validate the native solver's request against the target, first attempt
# and effective settings. No compatibility view is used as evidence.
.dp_validate_newton_request <- function(raw) {
  cpt <- raw$computation
  res <- cpt$resources
  backend <- raw$provenance$backend
  recorded <- any(c("calibration_request", "capped_requests") %in% names(res))
  native <- identical(backend$implementation, "R/11_a2_newton.R:DPprior_a2_newton") ||
    identical(res[["implementation"]], "scaled log-Newton with optional log-NM fallback")
  historical <- identical(backend$package_version, "2.0.0") ||
    identical(raw$provenance$migration$adapter, "upgrade_DPprior_object")
  if (!recorded && (!native || historical || is.null(raw$parameters))) return(invisible(TRUE))
  path <- "result.computation.resources.calibration_request"
  check <- function(ok, expected) {
    .dpprior_schema_require(isTRUE(ok), "newton_request", path, expected)
  }
  check(native && !historical && !is.null(raw$parameters), "a current native Newton fit")
  q <- res[["calibration_request", exact = TRUE]]
  .dpprior_schema_exact_names(q, setdiff(names(formals(.dp_run_newton)),
    c("verbose", "history_only")), path)
  number <- .dpprior_schema_is_finite_scalar
  positive <- function(z) number(z) && z > 0
  flag <- function(z) identical(z, TRUE) || identical(z, FALSE)
  order <- cpt$orders
  target <- .dpprior_result_target_moments(unclass(raw$target$K))
  check(identical(q$J, raw$J) && number(q$mu_K) && number(q$var_K) &&
          identical(as.numeric(c(q$mu_K, q$var_K)), as.numeric(target)),
        "the original requested moments and sample size")
  # A matching record can still describe a nonidentifiable request.
  # Keep the historical reader above independent of current admission rules.
  domain <- tryCatch(.dp_assert_inverse(q$J, q$mu_K, q$var_K),
                     dpprior_inverse_domain_error = function(e) NULL)
  check(!is.null(domain), "an identifiable moment request in the open variance interval")
  check(identical(q$M, order$M_requested) && identical(q$M, order$M_selected) &&
          if (is.null(q$M_verify)) {
            identical(order$M_verification_used, .a2_required_verification_order(q$M))
          } else {
            .dpprior_schema_is_count(q$M_verify, 1L) &&
              q$M_verify == order$M_verification_used
          }, "the requested and executed quadrature orders")
  check(positive(q$tol_F) && number(q$tol_rel) && q$tol_rel >= 0 &&
          positive(q$tol_step) && number(q$verification_abs_tol) &&
          number(q$verification_rel_tol) && q$verification_abs_tol >= 0 &&
          q$verification_rel_tol >= 0 &&
          (q$verification_abs_tol > 0 || q$verification_rel_tol > 0) &&
          identical(.dp_capped_requests(q), res[["capped_requests"]]) &&
          identical(.a2_schema_tolerances(q$tol_F, q$tol_rel, q$tol_step,
            q$verification_abs_tol, q$verification_rel_tol), raw$tolerances),
        "the requested tolerances, policy caps and resulting thresholds")
  check(.dpprior_schema_is_count(q$max_iter, 1L) && flag(q$damping) &&
          flag(q$use_fallback) &&
          identical(.a2_schema_controls(q$max_iter, q$damping, q$use_fallback,
            min(q$tol_step, 1e-10)), cpt$request$controls),
        "the original solver settings")
  if (identical(res[["initialization_method"]], "user")) {
    check(positive(q$a0) && positive(q$b0) &&
            identical(c(log_shape = log(q$a0), log_rate = log(q$b0)),
                      cpt$attempts[[1L]]$start), "the recorded user starting point")
  } else {
    check(is.null(q$a0) && is.null(q$b0), "automatic initialization without user parameters")
  }
  invisible(TRUE)
}
