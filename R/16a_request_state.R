# Preserve the numerical producer's result and the public request as
# distinct contracts. The numerical view is only used inside validation.
.dp_request_check <- function(ok, expected) {
  .dpprior_schema_require(isTRUE(ok), "request_authority",
                          "result.request_state", expected)
}

.dp_diagnostic_components <- function(x) {
  vapply(c("alpha", "K", "weights", "coclustering"), function(key) {
    part <- x[[key]]
    is.list(part) && !anyDuplicated(names(part)) &&
      identical(part[["status"]], "converged") &&
      isTRUE(part[["verified"]]) && isTRUE(part[["usable"]])
  }, logical(1))
}

.dp_request_error <- function(e) {
  if (is.null(e)) return(NULL)
  stage <- if (inherits(e, c("dpprior_diagnostics_order_error",
    "dpprior_diagnostics_approximation_error", "dpprior_diagnostics_computation_error")))
    "diagnostics" else "calibration"
  list(stage = stage, class = class(e), code = e[["code"]],
       message = conditionMessage(e))
}

.dp_request_core <- function(raw) {
  raw[intersect(c("status", "message", "verified", "usable", "converged"), names(raw))]
}

.dp_incomplete <- function(raw, message) {
  raw$verified <- raw$usable <- FALSE
  if ("converged" %in% names(raw)) raw$converged <- FALSE
  if (identical(raw$status, "converged")) raw$status <- "incomplete"
  if (identical(raw$status, "incomplete")) raw$message <- message
  raw
}

.dp_tag_request <- function(fit, explicit, requested, error, previous = NULL) {
  raw <- unclass(fit)
  .dp_require_v2_producer(raw)
  wrapper <- raw$computation$resources[["wrapper"]]
  check <- .dp_request_check
  check(is.list(wrapper) && !anyDuplicated(names(wrapper)) &&
    identical(wrapper$api, "DPprior_fit") &&
    is.logical(wrapper$check_diagnostics) && length(wrapper$check_diagnostics) == 1L &&
    !is.na(wrapper$check_diagnostics), "one explicit wrapper request")
  check(identical(explicit, TRUE) || identical(explicit, FALSE), "an order origin")
  check(is.integer(requested) && length(requested) == 1L &&
    (explicit || identical(requested, as.integer(.QUAD_NODES_DEFAULT))),
    "the initial quadrature order")
  check(identical(wrapper$M_requested, if (is.null(previous)) requested else 160L) &&
    (raw$mode == "a1_proxy" || identical(wrapper$M_requested, raw$computation$orders$M_requested)),
    "the executed order and the original order")
  # A solver diagnostics alias on a K-only fit is not the requested
  # four-component extension. The base schema checks the alias identity.
  aliases <- raw$compatibility$top_level_aliases
  diag <- if ("diagnostics" %in% names(aliases)) NULL else raw[["diagnostics"]]
  components <- .dp_diagnostic_components(diag)
  diagnostics <- if (!wrapper$check_diagnostics) "not_requested" else
    if (all(components)) "completed" else "failed"
  check(wrapper$check_diagnostics || is.null(diag), "no unrequested diagnostic components")
  if (!is.null(error)) {
    check(identical(names(error), c("stage", "class", "code", "message")) &&
      is.character(error$class) && "error" %in% error$class &&
      error$stage %in% c("calibration", "diagnostics") &&
      is.character(error$message) && length(error$message) == 1L &&
      nzchar(error$message), "the recorded error and failed stage")
    if (identical(error$stage, "diagnostics"))
      check(identical(diagnostics, "failed"), "a failed diagnostic request")
  }
  complete <- is.null(error) && diagnostics != "failed"
  check(!is.null(error) || (complete &&
    (identical(raw$mode,"a1_proxy") || (isTRUE(raw$verified) && isTRUE(raw$usable)))),
    "a completed call or an explicit failure")
  if (!is.null(previous)) {
    first <- unclass(previous)[["request_state"]]
    check(is.null(first[["previous"]]) && !explicit && .dp_retryable(previous) &&
      identical(raw$target$K, unclass(previous)$target$K) &&
      identical(wrapper$warning_policy, first$wrapper$warning_policy) &&
      identical(wrapper$target_argument, first$wrapper$target_argument) &&
      identical(wrapper$selected_dispatch, first$wrapper$selected_dispatch) &&
      identical(wrapper$check_diagnostics, TRUE), "one retry of the same low-confidence request")
    .dpprior_validate_object(previous)
  }
  core <- .dp_request_core(raw)
  if (!complete) {
    if (identical(error$stage, "diagnostics") && isTRUE(raw$verification$passed))
      raw$status <- "incomplete"
    raw <- .dp_incomplete(raw, paste("Request incomplete.", error$message))
  }
  if (identical(raw$mode,"a1_proxy") || .dp_domain_scope(raw)) {
    raw$verified <- raw$usable <- FALSE
    if ("converged" %in% names(raw)) raw$converged <- FALSE
  }
  raw$request_state <- list(
    api = "DPprior_fit", M_explicit = explicit, M_requested = requested,
    wrapper = wrapper, target_request = unclass(raw$target$K)[["request"]],
    diagnostics = diagnostics, components = components, complete = complete,
    calibration_verified = isTRUE(raw$verification$performed) && isTRUE(raw$verification$passed),
    effective_verified = raw$verified, effective_usable = raw$usable, error = error,
    original_schema = raw$schema, calibration = core, previous = previous)
  raw$computation$resources$request_contract <- list(
    M_explicit = explicit, initial_order = requested, complete = complete,
    error = error, retry = !is.null(previous))
  raw$schema$version <- 2L
  class(raw) <- class(fit)
  raw
}

.dp_validate_request <- function(x) {
  raw <- unclass(x)
  rec <- raw[["request_state"]]
  .dp_request_check(is.list(rec) && !anyDuplicated(names(rec)) &&
    is.list(rec$calibration) && identical(names(rec$calibration),
      names(.dp_request_core(raw))), "the full producer status and request")
  raw$request_state <- NULL
  raw$computation$resources$request_contract <- NULL
  raw$schema <- rec$original_schema
  for (key in names(rec$calibration)) raw[[key]] <- rec$calibration[[key]]
  class(raw) <- class(x)
  .dpprior_validate_result_v1(raw)
  expected <- .dp_tag_request(raw, rec$M_explicit, rec$M_requested, rec$error, rec$previous)
  .dp_request_check(.dp_same_record(x, expected, raw$achieved$K$variance),
                    "reproducible component decisions and public flags")
  invisible(x)
}

.dp_retryable <- function(fit) {
  fit <- unclass(fit)
  s <- fit[["request_state"]]
  is.list(s) && identical(s$M_explicit, FALSE) && identical(s$M_requested, 80L) &&
    identical(s$wrapper$M_requested, 80L) && identical(s$wrapper$selected_dispatch,"A2-MN") &&
    identical(s$target_request[["confidence"]], "low") && is.null(s$previous) &&
    identical(s$diagnostics, "failed") && isTRUE(fit$verification$passed) &&
    identical(s$error$stage, "diagnostics") &&
    identical(s$error$code, "fit_diagnostics_approximate") &&
    "dpprior_diagnostics_approximation_error" %in% s$error$class &&
    is.list(fit[["diagnostics"]]) && !all(s$components)
}

.dp_run_request <- function(attempt, M, explicit) {
  requested <- as.integer(M)
  run <- function(order, previous = NULL) {
    value <- tryCatch(attempt(order), error = identity)
    err <- if (inherits(value, "error")) value else NULL
    fit <- if (is.null(err)) value else err[["result"]]
    if (!inherits(fit, "DPprior_fit") ||
        is.null(unclass(fit)$computation$resources[["wrapper"]])) {
      if (!is.null(err)) stop(err)
      stop("A completed call must retain its wrapper request.")
    }
    result <- .dp_tag_request(fit, explicit, requested, .dp_request_error(err), previous)
    if (is.null(err)) return(result)
    if (.dp_retryable(result)) return(run(160L, result))
    err$result <- result
    stop(err)
  }
  run(requested)
}
