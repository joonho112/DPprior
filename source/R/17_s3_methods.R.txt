# =============================================================================
# Module 17: S3 Methods for DPprior_fit Class
# =============================================================================
#
# This module implements enhanced S3 methods (print, summary, plot) for the
# DPprior_fit class, providing user-friendly output and visualization.
#
# Key Features:
# - print.DPprior_fit(): Concise output with estimand-labelled weight metrics
# - summary.DPprior_fit(): Detailed comparison of target vs achieved fit
# - plot.DPprior_fit(): Flexible visualization with multiple plot types
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Dependencies: Modules 00 (constants), 08 (weights_w1), 14 (diagnostics),
#               15 (visualization)
# =============================================================================


# =============================================================================
# S3 Method: print.DPprior_fit()
# =============================================================================

.dpprior_wsb_tail_from_diagnostics <- function(weights, threshold) {
  size_biased <- weights$size_biased
  if (!is.null(size_biased$thresholds) &&
      !is.null(size_biased$tail_probability)) {
    index <- which(abs(size_biased$thresholds - threshold) <=
                     16 * .Machine$double.eps * max(1, abs(threshold)))
    if (length(index) > 0L) {
      return(as.numeric(size_biased$tail_probability[index[[1L]]]))
    }
  }
  legacy_name <- paste0("prob_gt_", threshold)
  if (!is.null(weights$prob_exceeds) &&
      legacy_name %in% names(weights$prob_exceeds)) {
    return(as.numeric(weights$prob_exceeds[[legacy_name]]))
  }
  NA_real_
}


# Gate every fit-like S3 consumer before it reads fit fields. Only validated
# canonical fits proceed through an unclassed exact-name view.
.dpprior_s3_fit_gate <- function(x) {
  validated <- .dpprior_require_schema(
    x, kind = "fit", allow_legacy = FALSE
  )
  list(
    fit = validated,
    raw = unclass(validated)
  )
}


.dpprior_s3_fit_canonical_view <- function(raw) {
  target <- raw[["target", exact = TRUE]]
  target_K <- unclass(target[["K", exact = TRUE]])
  target_weight <- if ("weight" %in% names(target)) {
    unclass(target[["weight", exact = TRUE]])
  } else {
    NULL
  }
  implied <- target_K[["implied", exact = TRUE]]
  request <- target_K[["request", exact = TRUE]]
  parameters <- raw[["parameters", exact = TRUE]]
  achieved <- raw[["achieved", exact = TRUE]]
  achieved_K <- achieved[["K", exact = TRUE]]
  achieved_weight <- achieved[["weight", exact = TRUE]]
  residuals <- raw[["residuals", exact = TRUE]]
  residual_K <- residuals[["K", exact = TRUE]]
  computation <- raw[["computation", exact = TRUE]]
  termination <- computation[["termination", exact = TRUE]]
  diagnostics <- if ("diagnostics" %in% names(raw)) {
    raw[["diagnostics", exact = TRUE]]
  } else {
    NULL
  }
  provenance <- raw[["provenance", exact = TRUE]]
  migration <- provenance[["migration", exact = TRUE]]
  migrated <- !is.null(migration) && identical(
    migration[["adapter", exact = TRUE]], "upgrade_DPprior_object"
  )

  candidate_available <- !is.null(parameters) && !is.null(achieved_K)
  state <- .dp_effective_state(raw)
  recorded <- raw[["request_state"]][["calibration"]]
  if (is.null(recorded)) recorded <- raw[["origin"]][["calculation"]]
  if (is.null(recorded)) recorded <- raw[["boundary_review"]][["calculation"]]
  if (is.null(recorded)) recorded <- raw
  mode <- raw[["mode"]]
  status <- state$status
  usable <- state$usable
  verified <- state$verified
  active <- identical(mode, "dual_hard") && identical(status, "boundary") &&
    isTRUE(raw[["constraint"]][["active"]]) && identical(state$scope, "sensitivity_only")
  converged <- (identical(status, "converged") || active ||
                  .dp_fixed_concentration_fit(raw)) &&
    isTRUE(state$complete) && isTRUE(usable) && isTRUE(verified)
  scaling <- if (identical(mode, "a1_proxy")) {
    computation[["scaling"]][["used"]][["method"]]
  }
  if (is.null(scaling)) scaling <- NA_character_
  # A dual solver may have accepted a candidate before the independent
  # count check rejected its moments. Preserve both decisions on display.
  verification_note <- NULL
  if (identical(state$scope, "blocked") &&
      identical(raw[["origin"]][["independent_K"]][["passed"]], FALSE)) {
    boundary <- termination[["boundary_reason"]]
    verification_note <- paste0(
      "The recorded flags precede the independent K check.\n",
      "K moment verification failed (", raw[["verification"]][["reason"]], "). ",
      "Do not use the reported moments.",
      if (identical(boundary, "declared_log_parameter_boundary"))
        paste0("\nSearch boundary: ", boundary, ".")
    )
  }
  message <- raw[["message", exact = TRUE]]
  guidance <- if (!candidate_available && migrated) {
    "The legacy candidate is quarantined. Refit with the current API."
  } else if (!candidate_available) {
    paste("No public candidate is available. Review the recorded condition",
          "before rerunning calibration.", message)
  } else if (migrated) {
    "Retained for review. Refit with the current API before reuse."
  } else if (active && converged) {
    "Verified active hard constraint. Use for sensitivity analysis only."
  } else if (identical(state$scope, "sensitivity_only") && converged) {
    "Verified hard constraint. Use for sensitivity analysis only."
  } else if (identical(state$scope, "history_only")) {
    if (mode %in% c("dual_soft", "dual_hard") && is.null(raw[["origin"]])) {
      "Historical result. Parent request history is unknown. Refit before reuse."
    } else {
      "Historical result. Refit with the current API before reuse."
    }
  } else if (identical(state$scope, "initialization_only")) {
    "A1 approximation. Use for initialization only."
  } else if (identical(state$scope, "boundary_review")) {
    "The solution reached a search boundary. Review the parameter limits before use."
  } else if (identical(state$scope, "incomplete")) {
    "The request is incomplete. Review the failed checks before refitting."
  } else if (identical(state$scope, "fit_only")) {
    "Only the calibration was requested. Assess diagnostics separately."
  } else if (!converged) {
    "This candidate is not approved for use. Inspect the verification record."
  } else {
    message
  }

  requested_mean <- request[["mu_K", exact = TRUE]]
  requested_variance <- request[["var_K", exact = TRUE]]
  target_mean <- implied[["mean", exact = TRUE]]
  target_variance <- implied[["variance", exact = TRUE]]
  residual_values <- if (is.null(residual_K)) numeric() else {
    unlist(residual_K[c("mean", "variance")], use.names = FALSE)
  }

  list(
    schema = .dpprior_upgrade_schema_label(raw[["schema", exact = TRUE]]),
    mode = raw[["mode", exact = TRUE]],
    method = raw[["method", exact = TRUE]],
    J = raw[["J", exact = TRUE]],
    status = status,
    usable = usable,
    verified = verified,
    complete = state$complete,
    scope = state$scope,
    converged = converged,
    scaling = scaling,
    recorded_status = recorded[["status"]],
    recorded_usable = recorded[["usable"]],
    recorded_verified = recorded[["verified"]],
    verification_note = verification_note,
    message = message,
    guidance = guidance,
    migrated = migrated,
    candidate_available = candidate_available,
    a = if (is.null(parameters)) NA_real_ else {
      parameters[["a", exact = TRUE]]
    },
    b = if (is.null(parameters)) NA_real_ else {
      parameters[["b", exact = TRUE]]
    },
    target_mean = target_mean,
    target_variance = target_variance,
    requested_mean = if (is.null(requested_mean)) target_mean else {
      requested_mean
    },
    requested_variance = if (is.null(requested_variance)) {
      target_variance
    } else {
      requested_variance
    },
    weight_metric = if (is.null(target_weight)) NA_character_ else {
      target_weight[["metric", exact = TRUE]]
    },
    weight_estimand = if (is.null(target_weight)) NA_character_ else {
      target_weight[["estimand", exact = TRUE]]
    },
    weight_target_value = if (is.null(target_weight)) NA_real_ else {
      target_weight[["value", exact = TRUE]]
    },
    weight_achieved_value = if (is.null(achieved_weight)) NA_real_ else {
      achieved_weight[["value", exact = TRUE]]
    },
    achieved_mean = if (is.null(achieved_K)) NA_real_ else {
      achieved_K[["mean", exact = TRUE]]
    },
    achieved_variance = if (is.null(achieved_K)) NA_real_ else {
      achieved_K[["variance", exact = TRUE]]
    },
    residual = if (length(residual_values) && all(is.finite(residual_values))) {
      max(abs(residual_values))
    } else {
      NA_real_
    },
    M = if (is.null(achieved_K)) NULL else achieved_K[["M", exact = TRUE]],
    iterations = termination[["iterations", exact = TRUE]],
    diagnostics = diagnostics,
    legacy = if ("legacy" %in% names(raw)) {
      raw[["legacy", exact = TRUE]]
    } else {
      NULL
    }
  )
}


.dpprior_s3_abort_fit_unavailable <- function(view, operation, code) {
  message <- switch(
    code,
    migrated_comparison_lineage_unavailable = paste(
      "A migrated dual fit does not retain the K-only baseline lineage",
      "required for", operation, "; no comparison was fabricated. Refit",
      "with the current API."
    ),
    visualization_backend_unavailable = paste(
      "The visualization backend required for", operation,
      "is unavailable. Reinstall DPprior and its plotting dependencies."
    ),
    canonical_comparison_lineage_unavailable = paste(
      "The canonical fit does not expose the baseline lineage required for",
      operation, "; no comparison was fabricated."
    ),
    canonical_fit_candidate_unavailable = paste(
      "The canonical fit has no public candidate values for", operation,
      "; inspect its status/message and rerun calibration before plotting."
    ),
    paste(
      "The migrated fit has no public candidate values for", operation,
      "because legacy optimizer/selection lineage was not retained; refit",
      "with the current API."
    )
  )
  stop(.dpprior_new_condition(
    message = message,
    classes = c(
      "dpprior_s3_unavailable_error", "dpprior_visualization_data_error",
      "dpprior_error", "error"
    ),
    code = code,
    operation = operation,
    schema = view[["schema", exact = TRUE]],
    mode = view[["mode", exact = TRUE]],
    status = view[["status", exact = TRUE]],
    usable = view[["usable", exact = TRUE]],
    verified = view[["verified", exact = TRUE]],
    complete = view[["complete"]],
    scope = view[["scope"]],
    action = "refit_with_current_API",
    upgrade_action = if (isTRUE(view[["migrated", exact = TRUE]])) {
      paste(
        "Refit with the current API; do not recover candidate values from",
        "compatibility-only migration evidence."
      )
    } else {
      "Inspect canonical status/message and rerun calibration if appropriate."
    }
  ))
}


.dpprior_print_fit_state <- function(view) {
  yes_no <- function(x) if (isTRUE(x)) "yes" else "no"
  cat(sprintf("Status: %s; usable: %s; verified: %s\n",
              view[["status"]], yes_no(view[["usable"]]), yes_no(view[["verified"]])))
  if (is.null(view[["scope"]])) {
    cat("Archived summary. Reopen the original fit to assess its scope.\n\n")
    return(invisible(NULL))
  }
  cat(sprintf("Scope: %s; complete: %s\n",
              view[["scope"]], yes_no(view[["complete"]])))
  if (!identical(view[["status"]], view[["recorded_status"]]) ||
      !identical(view[["verified"]], view[["recorded_verified"]]) ||
      !identical(view[["usable"]], view[["recorded_usable"]]) ||
      identical(view[["scope"]], "history_only")) {
    cat(sprintf("Recorded calculation: %s; usable: %s; verified: %s\n",
                view[["recorded_status"]], yes_no(view[["recorded_usable"]]),
                yes_no(view[["recorded_verified"]])))
  }
  if (!is.null(view[["verification_note"]])) cat(view[["verification_note"]], "\n", sep = "")
  cat("\n")
}


#' Print the target and fitted prior
#'
#' Compare the target mean and variance of the cluster count with the
#' values reported by the fit. For a fit with a weight target, the
#' output also compares the target and fitted weight summaries.
#'
#' @param x A `DPprior_fit` object.
#' @param digits Decimal places for the Gamma shape and rate, by default
#'   four. The fitted count moments use two more decimal places. The
#'   target moments always use four.
#' @param ... Unused.
#'
#' @details
#' Read the scope and status before using a parameter pair. A fit can
#' retain values for inspection even when the numerical checks fail.
#' The method checks the fit before printing it and gives guidance when
#' the parameters are unavailable. For an old fit that needs conversion,
#' keep the original file and see [upgrade_DPprior_object()].
#'
#' For calculations, use the stored `x$parameters$a` (shape) and
#' `x$parameters$b` (rate). Changing `digits` affects only the display.
#'
#' @return `x`, invisibly.
#'
#' @examples
#' fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
#' print(fit, digits = 2)
#' fit$parameters$a / fit$parameters$b  # Prior mean of alpha
#'
#' @seealso [as.data.frame.DPprior_fit()] for the scope of a fit,
#'   [summary.DPprior_fit()], [plot.DPprior_fit()], [DPprior_fit()].
#'
#' @method print DPprior_fit
#' @export
print.DPprior_fit <- function(x, digits = 4, ...) {

  original <- x
  gate <- tryCatch(.dpprior_s3_fit_gate(x), dpprior_legacy_object_error = function(e) {
    if (identical(e[["code"]], "legacy_dual_read_only")) {
      cat("DPprior legacy dual fit. Automatic conversion is unavailable.\n",
          "Keep the original file and inspect it in an isolated DPprior 1.1.0 environment.\n",
          sep = "")
    } else if (identical(e[["code"]], "legacy_upgrade_required")) {
      cat("DPprior legacy fit. No values have been validated.\n",
          "Inspect upgrade_DPprior_object(x, verify = TRUE) and keep the original file.\n",
          sep = "")
    } else stop(e)
    NULL
  })
  if (is.null(gate)) return(invisible(original))
  view <- .dpprior_s3_fit_canonical_view(gate[["raw", exact = TRUE]])
    cat("DPprior Prior Elicitation Result\n")
    cat(strrep("=", 45), "\n\n")
    cat(sprintf("Schema: %s\n", view[["schema", exact = TRUE]]))
    cat(sprintf("Method: %s (mode: %s)\n",
                view[["method", exact = TRUE]],
                view[["mode", exact = TRUE]]))
    .dpprior_print_fit_state(view)
    cat(sprintf("Target (J = %d):\n", view[["J", exact = TRUE]]))
    cat(sprintf("  E[K_J]   = %.4f\n",
                view[["target_mean", exact = TRUE]]))
    cat(sprintf("  Var(K_J) = %.4f\n",
                view[["target_variance", exact = TRUE]]))

    if (isTRUE(view[["candidate_available", exact = TRUE]])) {
      if (isTRUE(view[["migrated", exact = TRUE]])) {
        cat("\nRetained candidate (approximate migration evidence):\n")
      } else {
        cat("\nCanonical candidate:\n")
      }
      cat(sprintf("  alpha ~ Gamma(a = %.*f, b = %.*f)\n",
                  digits, view[["a", exact = TRUE]],
                  digits, view[["b", exact = TRUE]]))
      cat(sprintf("  Achieved E[K_J] = %.*f; Var(K_J) = %.*f\n",
                  digits + 2L, view[["achieved_mean", exact = TRUE]],
                  digits + 2L, view[["achieved_variance", exact = TRUE]]))
      if (is.finite(view[["residual", exact = TRUE]])) {
        cat(sprintf("  Maximum absolute moment residual = %.2e\n",
                    view[["residual", exact = TRUE]]))
      }
      if (is.finite(view[["weight_target_value", exact = TRUE]])) {
        cat(sprintf("  Weight target (%s) = %.6g; achieved = %.6g\n",
                    view[["weight_metric", exact = TRUE]],
                    view[["weight_target_value", exact = TRUE]],
                    view[["weight_achieved_value", exact = TRUE]]))
      }
    } else {
      if (isTRUE(view[["migrated", exact = TRUE]])) {
        cat(paste0(
          "\nPublic candidate: unavailable (legacy A2 candidate is ",
          "quarantined).\n"
        ))
      } else {
        cat("\nPublic candidate: unavailable under the canonical status.\n")
      }
    }
    cat(sprintf("\n%s guidance: %s\n",
                if (isTRUE(view[["migrated", exact = TRUE]])) {
                  "Migration"
                } else {
                  "Canonical"
                },
                view[["guidance", exact = TRUE]]))
  invisible(original)
}


# =============================================================================
# S3 Method: summary.DPprior_fit()
# =============================================================================

#' Compare the requested and fitted cluster counts
#'
#' Summarize the Gamma prior for the concentration parameter and the
#' discrepancies between target and fitted moments of the number of
#' occupied clusters.
#'
#' @param object A `DPprior_fit` object.
#' @param print_output Print the summary? Set to `FALSE` to collect the
#'   results silently.
#' @param ... Unused.
#'
#' @details
#' The method checks the fit before extracting values. Check `scope`
#' before interpreting the comparison. In particular, A1 reports
#' moments under the approximation used to obtain starting values.
#' A close match there need not hold for the specified number of units.
#'
#' @return A list of class `summary.DPprior_fit`, returned invisibly.
#'   Its main components are
#'
#'   * `target` gives the requested `mu_K` and `var_K` when supplied and
#'     otherwise the moments implied by the target. `var_K_used` is the
#'     variance used for fitting.
#'   * `achieved` gives the fitted moments and, when available, the
#'     largest absolute moment residual. `errors` gives absolute errors
#'     relative to the moments used for fitting, in the original units
#'     and as percentages of positive target values.
#'   * `gamma_prior` contains shape `a` and rate `b`. `alpha_summary`
#'     contains the mean, variance, standard deviation, and coefficient
#'     of variation of the concentration parameter. If `candidate_available`
#'     is false, these values are `NA`, even for a converted fit.
#'   * `weight` identifies the quantity compared and gives its target
#'     and fitted values, when applicable. `diagnostics` contains any
#'     checks stored with the fit.
#'   * `schema`, `mode`, `method`, and `iterations` describe the calculation.
#'     Read `status`, `complete`, `verified`, and `usable` in light of
#'     `scope`, `message`, and `guidance`.
#'
#' @examples
#' fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
#' s <- summary(fit, print_output = FALSE)
#' s$scope
#' c(target = s$target$var_K_used, fitted = s$achieved$var_K)
#' s$errors$var_K_abs
#'
#' @seealso For printed summaries, see [print.DPprior_fit()] and
#'   [print.summary.DPprior_fit()]. Use [as.data.frame.DPprior_fit()] for a
#'   single row and [DPprior_diagnostics()] for prior implications.
#'
#' @method summary DPprior_fit
#' @export
summary.DPprior_fit <- function(object, print_output = TRUE, ...) {

  gate <- .dpprior_s3_fit_gate(object)
  view <- .dpprior_s3_fit_canonical_view(gate[["raw", exact = TRUE]])
    candidate_available <- view[["candidate_available", exact = TRUE]]
    a <- view[["a", exact = TRUE]]
    b <- view[["b", exact = TRUE]]
    target_mean <- view[["target_mean", exact = TRUE]]
    target_variance <- view[["target_variance", exact = TRUE]]
    achieved_mean <- view[["achieved_mean", exact = TRUE]]
    achieved_variance <- view[["achieved_variance", exact = TRUE]]
    mean_error <- if (candidate_available) {
      abs(target_mean - achieved_mean)
    } else {
      NA_real_
    }
    variance_error <- if (candidate_available) {
      abs(target_variance - achieved_variance)
    } else {
      NA_real_
    }
    result <- list(
      schema = view[["schema", exact = TRUE]],
      canonical = TRUE,
      migrated = view[["migrated", exact = TRUE]],
      mode = view[["mode", exact = TRUE]],
      method = view[["method", exact = TRUE]],
      status = view[["status", exact = TRUE]],
      usable = view[["usable", exact = TRUE]],
      verified = view[["verified", exact = TRUE]],
      message = view[["message", exact = TRUE]],
      guidance = view[["guidance", exact = TRUE]],
      candidate_available = candidate_available,
      gamma_prior = list(a = a, b = b),
      alpha_summary = list(
        E_alpha = if (candidate_available) a / b else NA_real_,
        Var_alpha = if (candidate_available) a / b^2 else NA_real_,
        SD_alpha = if (candidate_available) sqrt(a) / b else NA_real_,
        CV_alpha = if (candidate_available) 1 / sqrt(a) else NA_real_
      ),
      target = list(
        mu_K = view[["requested_mean", exact = TRUE]],
        var_K = view[["requested_variance", exact = TRUE]],
        var_K_used = target_variance,
        confidence = NA_character_
      ),
      achieved = list(
        mu_K = achieved_mean,
        var_K = achieved_variance,
        residual = view[["residual", exact = TRUE]]
      ),
      weight = list(
        metric = view[["weight_metric", exact = TRUE]],
        estimand = view[["weight_estimand", exact = TRUE]],
        target = view[["weight_target_value", exact = TRUE]],
        achieved = view[["weight_achieved_value", exact = TRUE]]
      ),
      errors = list(
        mu_K_abs = mean_error,
        var_K_abs = variance_error,
        mu_K_rel_pct = if (is.finite(mean_error) && target_mean > 0) {
          100 * mean_error / target_mean
        } else {
          NA_real_
        },
        var_K_rel_pct = if (is.finite(variance_error) &&
                            target_variance > 0) {
          100 * variance_error / target_variance
        } else {
          NA_real_
        }
      ),
      scaling = list(J = view[["J"]], method = view[["scaling"]]),
      converged = view[["converged"]],
      iterations = view[["iterations", exact = TRUE]],
      diagnostics = view[["diagnostics", exact = TRUE]],
      trace = NULL,
      dual_anchor = view[["legacy", exact = TRUE]],
      complete = view[["complete"]],
      scope = view[["scope"]],
      recorded_status = view[["recorded_status"]],
      recorded_usable = view[["recorded_usable"]],
      recorded_verified = view[["recorded_verified"]]
    )
    result[["verification_note"]] <- view[["verification_note"]]
    class(result) <- "summary.DPprior_fit"
    if (isTRUE(print_output)) {
      print(result)
    }
  invisible(result)
}


#' Print a fit summary with optional diagnostics
#'
#' A fit with prior diagnostics includes checks on the cluster count
#' and the weights. When those checks were omitted, the summary can
#' still contain details of the numerical method.
#'
#' @param x A summary returned by [summary.DPprior_fit()].
#' @param diagnostics If `TRUE`, also print any diagnostics in `x`.
#'   The default is `FALSE`. This option does not run new checks.
#' @param max_trace Retained for compatibility. No trace is printed.
#' @param ... Unused.
#'
#' @return `x`, invisibly.
#'
#' @examples
#' fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
#' s <- summary(fit, print_output = FALSE)
#' print(s)
#' names(s$diagnostics)  # Inspect what diagnostics = TRUE would print
#'
#' @method print summary.DPprior_fit
#' @export
print.summary.DPprior_fit <- function(x, diagnostics = FALSE, max_trace = 10L, ...) {

  if (isTRUE(x[["canonical", exact = TRUE]])) {
    cat("DPprior Prior Elicitation Summary\n")
    cat(strrep("=", 60), "\n\n")
    cat(sprintf("Schema: %s\n", x[["schema", exact = TRUE]]))
    cat(sprintf("Sample size: J = %d\n",
                x[["scaling", exact = TRUE]][["J", exact = TRUE]]))
    cat(sprintf("Method: %s (mode: %s)\n",
                x[["method", exact = TRUE]], x[["mode", exact = TRUE]]))
    .dpprior_print_fit_state(x)

    target <- x[["target", exact = TRUE]]
    cat("Canonical K_J target:\n")
    cat(strrep("-", 40), "\n")
    cat(sprintf("  Requested E[K_J] = %.4f\n",
                target[["mu_K", exact = TRUE]]))
    if (is.finite(target[["var_K", exact = TRUE]]) &&
        abs(target[["var_K", exact = TRUE]] -
            target[["var_K_used", exact = TRUE]]) > 1e-10) {
      cat(sprintf("  Requested Var(K_J) = %.4f; canonical used = %.4f\n",
                  target[["var_K", exact = TRUE]],
                  target[["var_K_used", exact = TRUE]]))
    } else {
      cat(sprintf("  Var(K_J) = %.4f\n",
                  target[["var_K_used", exact = TRUE]]))
    }

    if (isTRUE(x[["candidate_available", exact = TRUE]])) {
      gamma <- x[["gamma_prior", exact = TRUE]]
      alpha <- x[["alpha_summary", exact = TRUE]]
      achieved <- x[["achieved", exact = TRUE]]
      errors <- x[["errors", exact = TRUE]]
      if (isTRUE(x[["migrated", exact = TRUE]])) {
        cat("\nRetained candidate (approximate migration evidence):\n")
      } else {
        cat("\nCanonical candidate:\n")
      }
      cat(strrep("-", 40), "\n")
      cat(sprintf("  Gamma(a = %.6f, b = %.6f)\n",
                  gamma[["a", exact = TRUE]], gamma[["b", exact = TRUE]]))
      cat(sprintf("  E[alpha] = %.4f; SD[alpha] = %.4f; CV[alpha] = %.4f\n",
                  alpha[["E_alpha", exact = TRUE]],
                  alpha[["SD_alpha", exact = TRUE]],
                  alpha[["CV_alpha", exact = TRUE]]))
      cat(sprintf("  Achieved E[K_J] = %.4f; Var(K_J) = %.4f\n",
                  achieved[["mu_K", exact = TRUE]],
                  achieved[["var_K", exact = TRUE]]))
      cat(sprintf("  Absolute errors: mean %.3e; variance %.3e\n",
                  errors[["mu_K_abs", exact = TRUE]],
                  errors[["var_K_abs", exact = TRUE]]))
      weight <- x[["weight", exact = TRUE]]
      if (is.finite(weight[["target", exact = TRUE]])) {
        cat(sprintf("  Weight target (%s) = %.6g; achieved = %.6g\n",
                    weight[["metric", exact = TRUE]],
                    weight[["target", exact = TRUE]],
                    weight[["achieved", exact = TRUE]]))
      }
    } else {
      if (isTRUE(x[["migrated", exact = TRUE]])) {
        cat(paste0(
          "\nPublic candidate: unavailable. The legacy A2 parameter pair is ",
          "quarantined and was not exposed as a successful fit.\n"
        ))
      } else {
        cat("\nPublic candidate: unavailable under the canonical status.\n")
      }
    }
    cat(sprintf("\n%s guidance: %s\n",
                if (isTRUE(x[["migrated", exact = TRUE]])) {
                  "Migration"
                } else {
                  "Canonical"
                },
                x[["guidance", exact = TRUE]]))
    nested_diagnostics <- x[["diagnostics", exact = TRUE]]
    if (isTRUE(diagnostics) && !is.null(nested_diagnostics)) {
      cat("\nCanonical nested diagnostics:\n")
      print(nested_diagnostics)
    }
    invisible(x)
  }
}


#' Tabulate one fit and its scope
#'
#' Put the target, fitted moments, and checks in one row. The method
#' validates the fit before extracting values and leaves the fit unchanged.
#'
#' @param x A `DPprior_fit` object.
#' @param row.names Optional name for the single row.
#' @param optional Ignored. Column names are fixed.
#' @param ... Unused.
#'
#' @details
#' For a new count fit with diagnostics, look for `scope = "verified"`
#' and `TRUE` in `complete`, `verified`, and `usable`. These indicate
#' whether the request was completed, the numerical checks passed, and
#' the result can be used within its scope. Also judge whether the
#' implied prior makes sense for the study.
#'
#' All three can be true under `"fit_only"`. In that case diagnostics
#' were omitted. Repeat [DPprior_fit()] with `check_diagnostics = TRUE`
#' to include them. An A1 approximation supplies starting values only.
#' A verified hard constraint allows sensitivity analysis only. An
#' active constraint can count as convergence. A numerical search
#' boundary calls for review of the parameter limits. Refit a
#' `"history_only"` result before reuse.
#'
#' @return A one-row data frame.
#'
#'   * `scope`, `complete`, `verified`, `usable`, `status`, `message`,
#'     and `guidance` describe the current result. `recorded_status`,
#'     `recorded_verified`, and `recorded_usable` refer to the original
#'     calculation, which can precede further checks.
#'   * `J` is the number of units. Compare `mu_K` and `var_K`, the
#'     target moments used, with `achieved_mu_K` and `achieved_var_K`.
#'     For A1 these last two describe the approximation.
#'   * `candidate_available` indicates whether a parameter pair is
#'     available. With no pair, Gamma shape `a`, rate `b`, the mean
#'     `mean_alpha`, and coefficient of variation `cv_alpha` are `NA`.
#'   * `weight_metric` identifies the quantity measured by
#'     `weight_target_value` and `weight_achieved_value`, if applicable.
#'   * `schema` and `migrated` identify the format and whether the fit
#'     was converted. `mode`, `method`, `converged`, and `iterations`
#'     describe the calculation. `scaling` gives the A1 scaling method.
#'
#' @examples
#' fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8, check_diagnostics = FALSE)
#' as.data.frame(fit)[c("scope", "complete", "verified", "usable")]
#'
#' @seealso [DPprior_fit()], [summary.DPprior_fit()].
#'
#' @method as.data.frame DPprior_fit
#' @export
as.data.frame.DPprior_fit <- function(x, row.names = NULL,
                                      optional = FALSE, ...) {
  gate <- .dpprior_s3_fit_gate(x)
  view <- .dpprior_s3_fit_canonical_view(gate[["raw", exact = TRUE]])
  candidate_available <- view[["candidate_available", exact = TRUE]]
  data.frame(
    schema = view[["schema", exact = TRUE]],
    migrated = view[["migrated", exact = TRUE]],
    mode = view[["mode", exact = TRUE]],
    method = view[["method", exact = TRUE]],
    status = view[["status", exact = TRUE]],
    usable = view[["usable", exact = TRUE]],
    verified = view[["verified", exact = TRUE]],
    candidate_available = candidate_available,
    a = view[["a", exact = TRUE]],
    b = view[["b", exact = TRUE]],
    J = view[["J", exact = TRUE]],
    mu_K = view[["target_mean", exact = TRUE]],
    var_K = view[["target_variance", exact = TRUE]],
    achieved_mu_K = view[["achieved_mean", exact = TRUE]],
    achieved_var_K = view[["achieved_variance", exact = TRUE]],
    weight_metric = view[["weight_metric", exact = TRUE]],
    weight_target_value = view[["weight_target_value", exact = TRUE]],
    weight_achieved_value = view[["weight_achieved_value", exact = TRUE]],
    mean_alpha = if (candidate_available) {
      view[["a", exact = TRUE]] / view[["b", exact = TRUE]]
    } else {
      NA_real_
    },
    cv_alpha = if (candidate_available) {
      1 / sqrt(view[["a", exact = TRUE]])
    } else {
      NA_real_
    },
    scaling = view[["scaling"]],
    converged = view[["converged"]],
    iterations = if (is.null(view[["iterations", exact = TRUE]])) {
      NA_integer_
    } else {
      view[["iterations", exact = TRUE]]
    },
    message = view[["message", exact = TRUE]],
    guidance = view[["guidance", exact = TRUE]],
    complete = view[["complete"]],
    scope = view[["scope"]],
    recorded_status = view[["recorded_status"]],
    recorded_usable = view[["recorded_usable"]],
    recorded_verified = view[["recorded_verified"]],
    stringsAsFactors = FALSE,
    row.names = row.names,
    check.names = FALSE
  )
}


# =============================================================================
# S3 Method: plot.DPprior_fit()
# =============================================================================

#' Plot a fitted prior or compare it with the original count fit
#'
#' Examine the prior for the concentration parameter, the implied
#' number of occupied clusters, and the population weight of the
#' component containing a randomly drawn unit.
#'
#' @param x A `DPprior_fit` object with an available parameter pair.
#' @param type Which distributions to show.
#'
#'   * `"auto"` (default) compares a current hard or soft fit with its
#'     original count fit. For A1, A2, and retained legacy fits it
#'     shows the single-fit dashboard.
#'   * `"dashboard"` shows all three distributions and a summary table.
#'   * `"alpha"` shows the Gamma density, mean, and central prior interval.
#'   * `"K"` shows probabilities for the cluster count. With ggplot2
#'     the plot marks the target and fitted means. Use `show_cdf = TRUE`
#'     to add the cumulative probabilities, scaled to the tallest bar.
#'     The base plot always draws this curve and omits the mean lines.
#'   * `"w1"` shows the first size-biased weight and the probabilities
#'     that it exceeds the two specified thresholds. Shading begins at
#'     the lower threshold. The largest weight has a different distribution.
#'   * `"dual"` and `"comparison"` compare a current hard or soft fit
#'     with its original count fit. The ggplot2 display has three
#'     distributions and a table. Base graphics draws the concentration
#'     and weight densities and gives the count comparison in text.
#'
#' @param engine Use `"ggplot2"` (default) or `"base"`. If ggplot2 is
#'   unavailable the method uses base graphics.
#' @param ... Arguments to the selected plotting function. Use `show = FALSE`
#'   to skip drawing. For `"alpha"` and `"dashboard"`, `ci_level` sets
#'   the prior probability in the central interval (default 0.95). The
#'   label `CI` refers to this prior interval. The dashboard and
#'   comparison accept `title`. The ggplot2 font size
#'   `base_size` defaults to 10 for comparisons and 11 otherwise.
#'
#' @details
#' Check the scope of the fit before interpreting a plot. A retained
#' legacy fit can be inspected on its own. Requesting a comparison
#' without the original count fit raises an error. The starting values
#' for an older calculation cannot establish that comparison.
#'
#' @return With ggplot2, a `ggplot` for one distribution or a `gtable`
#'   for multiple panels. If the panels cannot be combined, the method
#'   returns their plots as an invisible list. Base graphics returns
#'   `NULL` invisibly.
#'
#' @examples
#' fit <- DPprior_fit(J = 50, mu_K = 5, var_K = 8)
#' plot(fit, type = "K", engine = "base")
#' plot(fit, type = "w1", thresholds = c(0.5, 0.8), engine = "base")
#'
#' @seealso [plot_prior_dashboard()] combines the panels from
#'   [plot_alpha_prior()], [plot_K_prior()] and [plot_w1_prior()] with a
#'   summary table. For two fits, see [plot_dual_comparison()].
#'
#' @method plot DPprior_fit
#' @export
plot.DPprior_fit <- function(x, type = c("auto", "dashboard", "alpha", "K", "w1",
                                         "dual", "comparison"),
                             engine = c("ggplot2", "base"),
                             ...) {
  gate <- .dpprior_s3_fit_gate(x)
  type <- match.arg(type)
  engine <- match.arg(engine)
  view <- .dpprior_s3_fit_canonical_view(gate[["raw", exact = TRUE]])
  if (!isTRUE(view[["candidate_available", exact = TRUE]])) {
    .dpprior_s3_abort_fit_unavailable(
      view, paste0("plot(type='", type, "')"),
      if (isTRUE(view[["migrated", exact = TRUE]])) {
        "migrated_fit_candidate_unavailable"
      } else {
        "canonical_fit_candidate_unavailable"
      }
    )
  }
  mode <- view[["mode", exact = TRUE]]
  if (identical(type, "auto")) {
    type <- if (mode %in% c("dual_hard", "dual_soft")) {
      "dual"
    } else {
      # A1, A2, and retained legacy fits are descriptive single-fit views.
      # Legacy comparison is unavailable because it has no authoritative
      # provenance.input_fit lineage.
      "dashboard"
    }
  }
  fit <- gate[["fit", exact = TRUE]]
  backend <- switch(
    type,
    dashboard = "plot_prior_dashboard",
    alpha = "plot_alpha_prior",
    K = "plot_K_prior",
    w1 = "plot_w1_prior",
    dual = "plot_dual_comparison",
    comparison = "plot_dual_comparison"
  )
  if (!exists(backend, mode = "function")) {
    .dpprior_s3_abort_fit_unavailable(
      view, paste0("plot(type='", type, "')"),
      "visualization_backend_unavailable"
    )
  }
  switch(
    type,
    dashboard = plot_prior_dashboard(fit, engine = engine, ...),
    alpha = plot_alpha_prior(fit = fit, engine = engine, ...),
    K = plot_K_prior(fit = fit, engine = engine, ...),
    w1 = plot_w1_prior(fit = fit, engine = engine, ...),
    dual = plot_dual_comparison(fit_dual = fit, engine = engine, ...),
    comparison = plot_dual_comparison(
      fit_dual = fit, engine = engine, ...
    )
  )
}


# =============================================================================
# Helper Functions for S3 Methods
# =============================================================================

#' Identify a fit that uses both count and weight information
#'
#' The check covers hard and soft constraints and the older dual method.
#' An object of class `DPprior_fit` must pass the checks for the S3 methods
#' before the function reads its mode.
#'
#' @param fit Object to inspect.
#' @return `TRUE` for a fit in one of the three modes and `FALSE` for other
#'   fits or objects outside the class. A malformed fit can raise an error.
#' @keywords internal
.dpprior_is_dual <- function(fit) {
  if (!inherits(fit, "DPprior_fit")) return(FALSE)
  gate <- .dpprior_s3_fit_gate(fit)
  gate[["raw", exact = TRUE]][["mode", exact = TRUE]] %in% c(
    "dual_hard", "dual_soft", "dual_legacy"
  )
}


# =============================================================================
# Verification Function
# =============================================================================

#' Check the methods for a count fit
#'
#' Fit a mean of 4 and variance of 8 for 20 units. Check the result format,
#' printed output, summary, conversion to a data frame, fit type and
#' preparation of a base R plot of the prior for the concentration parameter.
#'
#' @param verbose If `TRUE`, print the outcome of each check.
#' @return An invisible logical value, `TRUE` if all six checks pass.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_s3_methods()
#' }
#' @keywords internal
verify_s3_methods <- function(verbose = TRUE) {
  fit <- DPprior_fit(
    20L, mu_K = 4, var_K = 8, method = "A2-MN", M = 80L,
    check_diagnostics = FALSE
  )

  checks <- list(
    schema = tryCatch({
      .dpprior_require_schema(fit, kind = "fit", allow_legacy = FALSE)
      TRUE
    }, error = function(error) FALSE),
    print = tryCatch({
      output <- capture.output(print(fit))
      any(grepl("Schema: dpprior.result/2", output, fixed = TRUE))
    }, error = function(error) FALSE),
    summary = tryCatch({
      result <- summary(fit, print_output = FALSE)
      output <- capture.output(print(result))
      inherits(result, "summary.DPprior_fit") &&
        identical(result[["schema", exact = TRUE]], .DPPRIOR_RESULT_SCHEMA_V2) &&
        any(grepl("Canonical K_J target", output, fixed = TRUE))
    }, error = function(error) FALSE),
    data_frame = tryCatch({
      result <- as.data.frame(fit)
      identical(nrow(result), 1L) &&
        identical(result[["schema", exact = TRUE]], .DPPRIOR_RESULT_SCHEMA_V2)
    }, error = function(error) FALSE),
    mode = tryCatch(!.dpprior_is_dual(fit), error = function(error) FALSE),
    plot = tryCatch({
      plot(fit, type = "alpha", engine = "base", show = FALSE)
      TRUE
    }, error = function(error) FALSE)
  )

  passed <- vapply(checks, isTRUE, logical(1L))
  if (isTRUE(verbose)) {
    cat(strrep("=", 60), "\n")
    cat("Module 17: canonical S3 methods verification\n")
    cat(strrep("=", 60), "\n")
    for (name in names(passed)) {
      cat(sprintf("  %-12s %s\n", name, if (passed[[name]]) "PASS" else "FAIL"))
    }
  }
  invisible(all(passed))
}
