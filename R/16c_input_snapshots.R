# The dual reference is compact. The parent preserves the independent
# integration rules, error bounds and the original order audit in full.
.dp_input_reference_method <- function(ref) {
  identical(ref$schema, "dpprior.result/2") &&
    identical(ref$mode, "a2_moment") && identical(ref$method, "A2-MN+profile") ||
    ref$method %in% .DPPRIOR_MODE_METHODS[[ref$mode]]
}

.dp_input_schema <- function(x) {
  identical(x, "dpprior.result/1") || identical(x, "dpprior.result/2")
}

.dp_input_snapshots <- function(raw) {
  v <- raw$verification
  if (.dp_is_profile(raw)) {
    q <- v$profile$moments$quadrature
    make <- function(data, M, role) {
      list(parameters = raw$parameters, M = M, finite = TRUE, source = role,
           achieved = .a2_schema_achieved(data$value, M, role))
    }
    v$selected_snapshot <- make(q$audit$reported, q$M_selected, "selected_order")
    other <- if (identical(q$engine, "log-gamma-legendre"))
      q$audit$alternative_verifier else q$audit$verification
    v$verifier_snapshot <- make(other, q$M_verification, "independent_verifier")
  } else if (identical(raw$mode, "a2_kl") && !is.null(raw[["integration"]])) {
    # Restore the two role labels, retaining the actual engine in origin.
    v <- .dp_kl_labels(raw, FALSE)$verification
  }
  v
}

# Replay the two independent calculations for profile and PMF parents. Never check
# the accepted answer against a rejected single-order Laguerre estimate.
.dp_input_moments <- function(J, a, b, M, method, verifier = FALSE) {
  if (!method %in% c("A2-MN+profile", "A2-KL")) return(exact_K_moments(J, a, b, M = M))
  engine <- if (verifier) "chebyshev" else "legendre"
  ref <- .dp_integrate_gamma(J, a, b, engine = engine)
  .dp_request_check(.dp_count_reference_ok(ref, engine, J, a, b),
                    "an independently integrated profile reference")
  list(mean = ref$value[["mean"]], var = ref$value[["variance"]])
}
