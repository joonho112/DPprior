# Carry the actual parent through serialization. A short compatibility
# snapshot is sufficient for the old numerical checks, but cannot tell
# a requested diagnostic failure from a deliberately K-only fit.
.dp_parent_ready <- function(fit) {
  raw <- unclass(fit)
  if (!.dp_effective_state(raw)$usable) return(FALSE)
  request <- raw[["request_state"]]
  if (!is.null(request) && !isTRUE(request$complete)) return(FALSE)
  wrapper <- raw$computation$resources[["wrapper"]]
  if (!is.null(wrapper) && isTRUE(wrapper$check_diagnostics) &&
      !all(.dp_diagnostic_components(raw[["diagnostics"]]))) return(FALSE)
  isTRUE(raw$verified) && isTRUE(raw$usable) &&
    isTRUE(raw$verification$performed) && isTRUE(raw$verification$passed) &&
    !identical(raw$mode, "dual_legacy") && !identical(raw$mode, "a1_proxy")
}

.dp_attach_origin <- function(result, fit) {
  raw <- unclass(result)
  .dp_require_v2_producer(raw)
  input <- unclass(fit)
  core <- .dp_request_core(raw)
  mode <- raw$mode
  diagnostic <- identical(mode, "prior_diagnostics")
  legacy <- identical(mode, "dual_legacy")
  check <- .dp_request_check
  check(identical(input$J, raw$J), "the originating sample size")
  if (diagnostic) {
    check(identical(input$parameters$a, raw$parameters$a) &&
            identical(input$parameters$b, raw$parameters$b), "the original Gamma parameters")
  } else if (legacy) {
    check(identical(raw$computation$resources$K_only_baseline, .dpprior_legacy_dual_input(fit)$baseline),
          "the original legacy reference")
  } else {
    check(mode %in% c("dual_soft", "dual_hard"), "a supported derived object")
    check(input$mode %in% c("a2_moment", "a2_kl"),
          "a direct K-only parent, never another dual fit")
    expected <- .dpprior_v2_canonical_input_fit_reference(unclass(fit), input$target$K)
    check(!is.null(expected) && identical(raw$provenance$input_fit, expected),
          "the original input and both numerical snapshots")
  }
  ready <- .dp_parent_ready(fit)
  if (!diagnostic) check(ready, "a verified input with a complete request")
  # Check the original boundary evidence even if independent integration
  # later downgrades the numerical result. Apply use restrictions only
  # after the numerical decision so a box face cannot skip verification.
  restricted <- legacy || .dp_domain_scope(raw)
  raw$origin <- list(parent = fit, input_schema = input$schema, ready = ready,
                     original_schema = raw$schema, calculation = core)
  raw$computation$resources$parent_contract <- list(mode = input$mode, input_schema = input$schema,
    status = input$status, ready = ready, request = input[["request_state"]][["wrapper"]])
  raw$schema$version <- 2L
  raw <- .dp_certify_dual(raw)
  if (!ready) {
    raw <- .dp_incomplete(raw, paste(
      "Conditional diagnostics only. The input request was not verified.", raw$message))
  } else if (restricted) {
    raw$verified <- raw$usable <- FALSE
    if ("converged" %in% names(raw)) raw$converged <- FALSE
  }
  class(raw) <- class(result)
  raw
}

.dp_validate_origin <- function(x) {
  raw <- unclass(x)
  origin <- raw[["origin"]]
  check <- .dp_request_check
  check(is.list(origin) && !anyDuplicated(names(origin)) &&
    identical(names(origin$calculation), names(.dp_request_core(raw))) &&
    identical(origin$original_schema, list(name = "dpprior.result", version = 1L)),
    "a parent and the original numerical record")
  parent <- .dpprior_require_schema(origin$parent, kind = "fit", allow_legacy = FALSE)
  original <- origin[["original_verification"]]
  if (!is.null(original)) {
    check(identical(names(original), c("passed", "reason")), "the original verification decision")
    raw$verification[names(original)] <- original
  }
  raw$origin <- NULL
  raw$computation$resources$parent_contract <- NULL
  raw$schema <- origin$original_schema
  for (key in names(origin$calculation)) raw[[key]] <- origin$calculation[[key]]
  class(raw) <- class(x)
  .dpprior_validate_result_v1(raw)
  check(.dp_same_record(x, .dp_attach_origin(raw, parent), raw$achieved$K$variance),
        "consistent parent and effective state")
  invisible(x)
}
