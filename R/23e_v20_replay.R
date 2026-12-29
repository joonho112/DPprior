# Only for the historical result/1 reader. An old order comparison is
# evidence of the original computation. It never certifies a new request.
.dp_v20_backend <- function(x) {
  identical(x$schema$version, 1L) &&
    identical(x$provenance$backend$package_version, "2.0.0")
}

# DPprior 3.0.0 accepted some results that a later version recalculates. Read
# its records under the rules in force when they were written. A new fit never
# carries this version number.
.dp_v300_backend <- function(x) {
  identical(x$provenance$backend$package_version, "3.0.0")
}

# Reproduce the old order of operations for archived calculations only.
# Removing the common lgamma offset earlier improves current quadrature,
# but changes the finite differences stored by 2.0.0 for large shapes.
.dp_v20_quadrature <- function(a, b, M) {
  q <- build_gamma_quadrature(a, b, M)
  if (a > 171) {
    old <- gauss_laguerre_nodes(M, alpha_param = a - 1)$weights_log
    q$weights_normalized <- exp(old - logsumexp_vec(old))
  }
  q
}

.dp_v20_moments <- function(J, a, b, M) {
  q <- .dp_v20_quadrature(a, b, M)
  mu <- mean_K_given_alpha(J, q$alpha_nodes)
  w <- q$weights_normalized
  center <- .quadrature_weighted_sum(w, mu)
  list(mean = center, var =
         .quadrature_weighted_sum(w, var_K_given_alpha(J, q$alpha_nodes)) +
         .quadrature_weighted_sum(w, (mu - center)^2))
}

.dp_v20_diagnostic_order <- function(J, a, b, M, logS) {
  q <- .dp_v20_quadrature(a, b, M)
  probability <- exp(.marginal_log_pmf_fixed(J, a, b, logS, M, quad = q)$logp)
  probability <- probability / sum(probability)
  .dpprior_validate_pmf(probability, expected_length = J + 1L)
  w <- q$weights_normalized
  conditional <- mean_rho_given_alpha(q$alpha_nodes)
  center <- .quadrature_weighted_sum(w, conditional)
  variance <- .quadrature_weighted_sum(w, var_rho_given_alpha(q$alpha_nodes)) +
    .quadrature_weighted_sum(w, (conditional - center)^2)
  list(pmf = probability[-1L], rho = c(mean = center, variance = variance))
}

# Legacy attached diagnostics are recomputed on the reader's platform.
# Only numerical quadrature outputs can round differently. Neither the
# reported outcome nor the authority to use a fit is reconstructed here.
.dp_v20_diagnostics_match <- function(raw, recorded, expected) {
  if (!.dp_v20_backend(raw) ||
      "evidence" %in% names(raw$diagnostics$authority) ||
      any(c("request_state", "integration", "origin") %in% names(raw)) ||
      any(c("request_contract", "calibration_request", "kl_request",
            "capped_requests") %in% names(raw$computation$resources)) ||
      !identical(.dp_effective_state(raw)$usable, FALSE) ||
      !identical(recorded$weights$mean, recorded$coclustering$mean))
    return(FALSE)
  numeric_fields <- list(K = c("mean", "variance", "pmf"), weights = "mean",
                         coclustering = c("mean", "variance"))
  for (part in names(numeric_fields)) {
    for (field in numeric_fields[[part]]) {
      x <- recorded[[part]][[field]]
      y <- expected[[part]][[field]]
      if (identical(x, y)) next
      if (!is.double(x) || !is.double(y) || is.object(x) || is.object(y) ||
          !identical(attributes(x), attributes(y)) || length(x) != length(y) ||
          any(!is.finite(x)) || any(!is.finite(y)) ||
          any(abs(x - y) > (128 * .Machine$double.eps) * pmax(abs(x), abs(y))))
        return(FALSE)
      recorded[[part]][[field]] <- y
    }
  }
  identical(recorded, expected)
}
