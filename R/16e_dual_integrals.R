# Count moments for a dual search in which Gauss-Laguerre is not accurate
# enough. This happens mainly for a small Gamma rate, where two orders of the
# rule disagree. The search uses the Laplace grid of the profile solver. As in
# that solver, the grid only finds a candidate. The candidate is then evaluated
# and verified with the two integrals over log(alpha).
.DP_DUAL_INTEGRATION <- list(
  search = "laplace-grid", selected = "log-gamma-legendre",
  verifier = "log-gamma-chebyshev"
)

# The grid depends on J alone. Keep the last one.
.dp_laplace_grids <- local({
  last <- NULL
  function(J) {
    if (!identical(last$J, J)) {
      last <<- list(J = J, excess = .dp_profile_grid(J, 1),
                    deficit = .dp_profile_grid(J, J))
    }
    last
  }
})

# Work with K-1 or J-K, whichever has the smaller mean, to limit cancellation.
.dp_laplace_moments <- function(J, a, b) {
  grids <- .dp_laplace_grids(as.integer(J))
  for (grid in grids[c("excess", "deficit")]) {
    log_laplace <- .dp_weight_log_laplace(grid$s, a, log(b))
    f <- if (grid$deficit) exp(log_laplace) else -expm1(log_laplace)
    first <- sum(grid$first * f)
    if (first <= (J - 1) / 2) break
  }
  variance <- sum(grid$second * f) + first * (1 - first)
  list(mean = if (grid$deficit) J - first else 1 + first, var = max(variance, 0))
}

.dp_dual_moments <- function(J, a, b, role) {
  if (identical(role, "search")) return(.dp_laplace_moments(J, a, b))
  engine <- if (identical(role, "verifier")) "chebyshev" else "legendre"
  x <- .dp_integrate_gamma(J, a, b, engine = engine)
  if (!.dp_count_reference_ok(x, engine, J, a, b)) {
    stop("independent count moments are unavailable", call. = FALSE)
  }
  list(mean = x$value[["mean"]], var = x$value[["variance"]],
       within_alpha = x$within_alpha, between_alpha = x$between_alpha)
}

# The record in computation$resources. `laguerre` keeps the outcome of the
# first search, which is never used as a result.
.dp_dual_integration_record <- function(raw, reason) {
  p <- raw$parameters
  c(.DP_DUAL_INTEGRATION, list(
    reason = reason,
    laguerre = list(status = raw$status, a = p[["a"]], b = p[["b"]])
  ))
}

.dp_dual_integration <- function(raw) {
  x <- raw$computation$resources[["K_integration", exact = TRUE]]
  if (is.null(x)) return(NULL)
  previous <- x[["laguerre"]]
  positive <- function(z) {
    is.numeric(z) && is.null(attributes(z)) && length(z) == 1L && is.finite(z) && z > 0
  }
  soft <- c("laguerre_order_disagreement", "independent_count_disagreement",
            "independent_count_unresolved", "worse_than_count_fit", "optimality_unverified",
            "laguerre_unavailable")
  hard <- c(soft[1:3], "better_candidate_unverified")
  valid <- identical(names(x), c(names(.DP_DUAL_INTEGRATION), "reason", "laguerre")) &&
    identical(x[names(.DP_DUAL_INTEGRATION)], .DP_DUAL_INTEGRATION) &&
    is.character(x$reason) && length(x$reason) == 1L && is.null(attributes(x$reason)) &&
    x$reason %in% (if (identical(raw$mode, "dual_soft")) soft else hard) &&
    is.list(previous) && identical(names(previous), c("status", "a", "b"))
  # Both searches use the same limits.
  bounds <- raw$computation$used$controls$log_bounds
  inside <- function(z) {
    z <- log(z)
    z >= bounds[1L] - 1e-9 && z <= bounds[2L] + 1e-9
  }
  # A first search ends without parameters or with an unapproved candidate.
  # Only the former can explain a start that could not be evaluated.
  valid <- valid && if (identical(previous$status, "failed")) {
    is.null(previous$a) && is.null(previous$b) &&
      x$reason %in% c("laguerre_order_disagreement", "laguerre_unavailable")
  } else {
    identical(previous$status, "approximate") && positive(previous$a) &&
      positive(previous$b) && inside(previous$a) && inside(previous$b) &&
      !identical(x$reason, "laguerre_unavailable")
  }
  # With lambda = 1 there is no search.
  valid <- valid && !identical(raw$tradeoff$lambda, 1)
  .dp_request_check(valid && !.dp_v20_backend(raw) && !.dp_v300_backend(raw),
                    "the integration methods recorded by a dual search")
  x
}

# The stored moments must come from the integration methods in the record,
# or from the two Gauss-Laguerre orders if there is no record.
.dp_check_dual_moments <- function(raw) {
  if (.dp_v20_backend(raw) || .dp_v300_backend(raw)) return(invisible(NULL))
  integration <- .dp_dual_integration(raw)
  a <- raw$parameters$a
  b <- raw$parameters$b
  for (role in c("selected", "verifier")) {
    snapshot <- raw$verification[[paste0(role, "_snapshot")]]
    fresh <- if (is.null(integration)) {
      .marginal_moments_fixed(raw$J, a, b, snapshot$M)
    } else .dp_dual_moments(raw$J, a, b, role)
    k <- snapshot$achieved$K
    .dp_request_check(
      all(abs(c(k$mean - fresh$mean, k$variance - fresh$var)) <=
            1e-11 * pmax(1, c(fresh$mean, fresh$var))),
      "count moments from the recorded integration methods")
  }
  invisible(NULL)
}

# Decide from the first result alone whether to search again. A result that
# passed its checks is returned as it is.
.dp_dual_retry_reason <- function(result) {
  raw <- unclass(result)
  if (isTRUE(raw$verification$passed)) return(NULL)
  independent <- raw$origin[["independent_K"]]
  if (!is.null(independent) && !isTRUE(independent$passed)) return(independent$reason)
  unstable <- function(check) {
    if (is.null(check)) return(FALSE)
    key <- c("K.mean", "K.variance")
    !all((check$value[key] <= check$tolerance[key]) %in% TRUE)
  }
  soft <- identical(raw$mode, "dual_soft")
  checks <- if (soft) {
    list(raw$verification$components[["order_stability"]])
  } else {
    lapply(raw$computation$candidate_evaluations, function(x) x$checks[["order_stability"]])
  }
  if (any(vapply(checks, unstable, logical(1)))) return("laguerre_order_disagreement")
  if (is.null(raw$parameters) || is.null(raw$verification$verifier_snapshot)) return(NULL)
  # Another failed check stops the result before the independent integrals
  # are compared. Compare them now, because that failure may follow from them.
  count <- .dp_dual_count_check(raw)
  if (!count$passed) return(count$reason)
  if (!soft) return(NULL)
  optimality <- raw$tradeoff$optimality
  if (identical(optimality$no_worse_start, FALSE)) return("worse_than_count_fit")
  # Small errors in the moments can still disturb the slope of the loss.
  if (identical(optimality$performed, TRUE) && !isTRUE(optimality$passed)) "optimality_unverified"
}
