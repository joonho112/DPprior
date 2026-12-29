# =============================================================================
# Module 06: Marginal PMF of K_J under alpha ~ Gamma(a, b)
# =============================================================================
#
# This module computes the marginal distribution of the number of occupied
# clusters K_J induced by a Dirichlet process (DP) when the concentration
# parameter alpha has a Gamma(a, b) hyperprior (shape-rate).
#
# The key identity is a mixture:
#   P(K_J = k | a, b) = integral P(K_J = k | alpha) g_{a,b}(alpha) d alpha
#                     approx sum_{m=1}^M w_m P(K_J = k | alpha_m),
#
# where (alpha_m, w_m) are Gauss-Laguerre quadrature nodes/weights adapted to
# the Gamma(a, b) distribution (Module 02).
#
# Key Implementation Notes:
# -------------------------
# 1. All mixing is performed in LOG-SPACE for numerical stability. This is
#    critical for large J or extreme alpha values where probabilities can
#    underflow in linear space.
#
# 2. The conditional PMF at each quadrature node is normalized before mixing
#    to ensure proper probability distributions.
#
# 3. A defensive final normalization is applied after mixing.
#
# Important Warning:
# ------------------
# Some older drafts report E[K_J] ~ 10.23 for J=50 and
# alpha ~ Gamma(1.5, 0.5) under the shape-rate parameterization.
# Direct numerical integration of the conditional mean returns
# E[K_50] ~ 8.3555. If you see a mismatch with any hard-coded
# numbers, treat those as potentially stale and rely on the internal
# consistency checks (PMF <-> moments) implemented in Modules 05-06.
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Reference: Lee (2026), Sections 2--3
# Dependencies: Module 00 (constants, logsumexp),
#               Module 02 (quadrature),
#               Module 04 (conditional PMF)
# =============================================================================


# =============================================================================
# Internal: Log-Space Marginal PMF (Core Algorithm)
# =============================================================================

.marginal_pmf_abort <- function(message, argument, value, expected, code) {
  .dpprior_abort_invalid(
    message,
    c("dpprior_marginal_pmf_error", "dpprior_numerical_error"),
    argument, value, expected, code
  )
}


# Compute one fixed-order log mixture. This helper never substitutes another
# distribution: malformed conditional rows, quadrature weights, or mixed mass
# fail with a typed condition.
.marginal_log_pmf_fixed <- function(J, a, b, logS, M,
                                    quad = build_gamma_quadrature(a, b, M)) {
  alpha_nodes <- quad$alpha_nodes
  weights <- quad$weights_normalized
  if (length(alpha_nodes) != M || length(weights) != M ||
      any(!is.finite(alpha_nodes)) || any(alpha_nodes <= 0) ||
      any(!is.finite(weights)) || any(weights < 0) || abs(sum(weights) - 1) > .TOL_PMF_SUM) {
    .marginal_pmf_abort(
      "marginal PMF quadrature returned invalid nodes or weights",
      "quadrature", list(alpha_nodes = alpha_nodes, weights = weights),
      "positive finite nodes and non-negative finite weights",
      "invalid_quadrature"
    )
  }
  log_weights <- suppressWarnings(log(weights))

  conditional_max_error <- 0
  logpmf_matrix <- matrix(-Inf, nrow = M, ncol = J + 1L)
  for (m in seq_len(M)) {
    raw <- log_pmf_K_given_alpha(J, alpha_nodes[[m]], logS)
    if (!is.numeric(raw) || length(raw) != J + 1L || anyNA(raw) ||
        !is.infinite(raw[[1L]]) || raw[[1L]] > 0 ||
        any(!is.finite(raw[-1L]))) {
      .marginal_pmf_abort(
        sprintf("conditional log-PMF is invalid at quadrature node %d", m),
        "conditional_log_pmf", raw,
        sprintf("length %d with structural -Inf at k=0 and finite k=1,...,%d",
                J + 1L, J),
        "invalid_conditional_pmf"
      )
    }
    conditional_log_mass <- logsumexp_vec(raw[-1L])
    conditional_max_error <- max(conditional_max_error, abs(expm1(conditional_log_mass)))
    if (!is.finite(conditional_log_mass) || conditional_max_error > .TOL_PMF_SUM) {
      .marginal_pmf_abort(
        sprintf("conditional PMF has invalid total mass at quadrature node %d", m),
        "conditional_log_mass", conditional_log_mass,
        "probability sum within tolerance of one", "invalid_conditional_mass"
      )
    }
    logpmf_matrix[m, -1L] <- raw[-1L] - conditional_log_mass
  }

  logp <- rep(-Inf, J + 1L)
  for (k in seq_len(J)) {
    mixed <- logsumexp_vec(log_weights + logpmf_matrix[, k + 1L])
    if (!is.finite(mixed)) {
      .marginal_pmf_abort(
        sprintf("marginal log-PMF is non-finite at k=%d", k),
        "log_pmf", mixed, "finite mixed log probability",
        "nonfinite_mixture"
      )
    }
    logp[[k + 1L]] <- mixed
  }

  mixed_log_mass <- logsumexp_vec(logp[-1L])
  if (!is.finite(mixed_log_mass) || abs(expm1(mixed_log_mass)) > .TOL_PMF_SUM) {
    .marginal_pmf_abort(
      "marginal PMF has invalid total mass",
      "log_mass", mixed_log_mass, "probability sum within tolerance of one",
      "invalid_marginal_mass"
    )
  }
  # The dominant probability may round to one even when its logarithm
  # is representable. Normalize K=1 from the odds of its complement.
  if (J > 1L && logp[2L] > -0.5) {
    first <- -log1p(sum(exp(logp[-c(1L, 2L)] - logp[2L])))
    logp[-1L] <- logp[-1L] - mixed_log_mass
    logp[2L] <- first
  } else {
    logp[-1L] <- logp[-1L] - mixed_log_mass
  }
  logp[[1L]] <- -Inf
  probability_sum <- sum(exp(logp[-1L]))
  if (!is.finite(probability_sum) || probability_sum <= 0) {
    .marginal_pmf_abort(
      "marginal PMF cannot be represented with finite positive mass",
      "probability_sum", probability_sum, "finite positive probability mass",
      "invalid_probability_mass"
    )
  }

  list(
    logp = logp,
    log_normalization = mixed_log_mass,
    conditional_max_error = conditional_max_error,
    probability_sum = probability_sum,
    underflow_zero_count = sum(exp(logp[-1L]) == 0),
    node_rule = .quadrature_metadata(quad)
  )
}


.marginal_quantile_from_cdf <- function(p, cdf, J) {
  vapply(p, function(probability) {
    if (probability == 0) {
      return(1L)
    }
    if (probability == 1) {
      return(as.integer(J))
    }
    index <- which(cdf >= probability)
    if (!length(index)) {
      .dpprior_abort_invalid(
        "marginal CDF does not attain the requested probability",
        "dpprior_marginal_quantile_error", "p", probability,
        "probability attained on support 1:J", "cdf_inversion"
      )
    }
    quantile <- as.integer(index[[1L]] - 1L)
    if (quantile < 1L || quantile > J) {
      .dpprior_abort_invalid(
        "marginal quantile fell outside support 1:J",
        "dpprior_marginal_quantile_error", "quantile", quantile,
        sprintf("integer in [1,%d]", J), "support"
      )
    }
    quantile
  }, integer(1))
}


# Build an exact-endpoint CDF without creating a final-step decrease when the
# floating-point PMF sum is slightly larger than one. Rescaling the cumulative
# support mass by its positive total preserves monotonicity; overwriting only
# the last entry does not.
.marginal_cdf_from_pmf <- function(pmf) {
  support_cdf <- cumsum(pmf[-1L])
  total <- support_cdf[[length(support_cdf)]]
  if (!is.finite(total) || total <= 0) {
    .dpprior_abort_invalid(
      "marginal CDF requires finite positive support mass",
      c("dpprior_marginal_cdf_error", "dpprior_numerical_error"),
      "pmf", pmf, "finite positive support mass", "cdf_mass"
    )
  }
  support_cdf <- support_cdf / total
  support_cdf[[length(support_cdf)]] <- 1
  cdf <- c(0, support_cdf)
  if (any(!is.finite(cdf)) || any(diff(cdf) < 0) ||
      cdf[[1L]] != 0 || cdf[[length(cdf)]] != 1) {
    .dpprior_abort_invalid(
      "marginal CDF violated finite, monotone, or endpoint requirements",
      c("dpprior_marginal_cdf_error", "dpprior_numerical_error"),
      "cdf", cdf, "finite non-decreasing CDF with endpoints 0 and 1",
      "cdf_contract"
    )
  }
  cdf
}


# Compute the first two moments represented by a probability vector. This is
# deliberately separate from .marginal_moments_fixed(): agreement between the
# Stirling-number PMF path and the conditional-moment quadrature path is part
# of the convergence contract, rather than an assumption.
.marginal_probability_moments <- function(probability, J) {
  k <- 0:J
  excess <- sum(probability * (k - 1))
  deficit <- sum(probability * (J - k))
  left <- excess <= deficit
  mean <- if (left) 1 + excess else J - deficit
  variance <- sum(probability * if (left) ((k - 1) - excess)^2 else ((J - k) - deficit)^2)
  list(mean = as.numeric(mean), var = as.numeric(variance))
}


.marginal_scalar_agreement <- function(
    observed, reference, abs_tol, rel_tol) {
  difference <- abs(observed - reference)
  tolerance <- abs_tol + rel_tol * max(abs(observed), abs(reference))
  list(
    pmf = observed,
    direct = reference,
    difference = difference,
    tolerance = tolerance,
    passed = is.finite(difference) && is.finite(tolerance) &&
      difference <= tolerance
  )
}


.marginal_pmf_moment_audit <- function(
    represented, direct, abs_tol, rel_tol) {
  mean <- .marginal_scalar_agreement(
    represented$mean, direct$mean, abs_tol, rel_tol
  )
  variance <- .marginal_scalar_agreement(
    represented$var, direct$var, abs_tol, rel_tol
  )
  list(
    passed = isTRUE(mean$passed) && isTRUE(variance$passed),
    mean = mean,
    variance = variance
  )
}


# Use the distribution actually returned on the linear scale. Computing
# E[J-K] directly avoids subtracting two nearly equal numbers near J.
.marginal_pmf_profile <- function(x, J, lower, controls) {
  p <- exp(x$logp)
  p <- p / sum(p)
  m <- .marginal_probability_moments(p, J)
  deficit <- sum((J - 0:J) * p)
  x$limits <- .dp_check_count_limits(J, lower, x$logp[[2L]], m$mean, m$var, deficit)
  x$log_bound <- lower
  x$represented <- c(mean = m$mean, variance = m$var, P1 = p[[2L]])
  x$pmf <- p
  x$deficit_pmf <- deficit
  if (is.null(x$value)) return(x) # Fixed order without a verification request.
  direct <- list(mean = x$value[[1L]], var = x$value[[2L]])
  x$audit <- .marginal_pmf_moment_audit(
    m, direct, controls$abs_tol, controls$rel_tol
  )
  x$audit$P1 <- .marginal_scalar_agreement(
    p[[2L]], x$value[[3L]], controls$abs_tol, controls$rel_tol
  )
  # When a valid positive mass is below the linear range, two printed
  # zeros cannot establish agreement. Keep and check both log masses.
  log_ok <- .dp_log_agree(x$logp[[2L]], x$log_p1,
                          x$log_p1_error, controls$abs_tol, controls$rel_tol)
  x$audit$passed <- x$audit$passed && x$audit$P1$passed && log_ok
  x
}


.marginal_gl_pmf <- function(J, a, b, logS, M, controls, lower) {
  # A failed GL construction can be retried by a different integrator.
  # Malformed probabilities or weights are integrity errors and propagate.
  quad <- tryCatch(build_gamma_quadrature(a, b, M),
                   dpprior_numerical_domain_error = identity)
  if (inherits(quad, "error")) {
    return(list(ok = FALSE, reason = "quadrature_unavailable",
                detail = conditionMessage(quad), M = M))
  }
  x <- .marginal_log_pmf_fixed(J, a, b, logS, M, quad)
  x$ok <- TRUE
  x$engine <- "gauss-laguerre-log-mixture"
  x$reason <- "ok"
  x$M <- M
  if (!is.null(controls$M_verify)) {
    direct <- .dp_gl_check(J, a, b, M, quad)
    x$value <- direct$value
    x$reason <- direct$reason
    x$log_p1 <- direct$log_p1
    x$log_p1_error <- 0
    x$log_error <- numeric(J)
    x$stress <- direct$stress
    x$deficit <- direct$deficit
    x$error <- numeric(3L)
    x$tv_error <- 0
  }
  .marginal_pmf_profile(x, J, lower, controls)
}


.marginal_reference_pmf <- function(J, a, b, engine, controls, lower) {
  x <- .dp_integrate_gamma(J, a, b, what = "pmf", engine = engine)
  if (is.list(x) && identical(x[["ok"]], FALSE)) {
    return(list(ok = FALSE, engine = engine, reason = "independent_reference_unavailable",
                detail = x$reason))
  }
  # Use the same decomposition and resource checks as the direct moments.
  # Require exact field names. A partially matched error is not evidence.
  fields <- c("pmf", "log_pmf", "tv_error", "tv_grid_error",
              "tv_normalization_error", "tv_rounding_error")
  finite <- function(z, n = 1L) is.numeric(z) && length(z) == n && all(is.finite(z))
  if (!.dp_count_reference_ok(x, engine, J, a, b) || !all(fields %in% names(x)) ||
      !finite(x$pmf, J + 1L) || x$pmf[[1L]] != 0 || any(x$pmf < 0) ||
      abs(sum(x$pmf) - 1) > .TOL_PMF_SUM ||
      !is.numeric(x$log_pmf) || length(x$log_pmf) != J + 1L ||
      !identical(x$log_pmf[[1L]], -Inf) ||
      !finite(x$log_pmf[-1L], J) || !all(exp(x$log_pmf) == x$pmf) ||
      !finite(x$tv_grid_error) || x$tv_grid_error < 0 ||
      !finite(x$tv_normalization_error) ||
      x$tv_normalization_error != abs(x$normalization - 1) ||
      !finite(x$tv_rounding_error) || x$tv_rounding_error < 64 * .Machine$double.eps * J ||
      !finite(x$tv_error) ||
      x$tv_error < x$tv_grid_error + (x$omitted_mass + x$tail_correction_error) +
        x$tv_normalization_error + x$tv_rounding_error) {
    return(list(ok = FALSE, engine = engine, reason = "invalid_integration_evidence"))
  }
  x$node_rule <- x[c("engine", "nodes", "panels", "range")]
  x$raw_moment_tail_bounds <- c(first = J, second = J^2) * x$omitted_mass
  x$logp <- x$log_pmf
  x$log_pmf <- NULL
  x$log_normalization <- log(x$normalization)
  x$probability_sum <- sum(x$pmf)
  x$underflow_zero_count <- sum(x$pmf[-1L] == 0)
  x$reason <- .dp_check_count_limits(J, lower, x$log_p1, x$value[[1L]],
                                      x$value[[2L]], x$deficit)
  .marginal_pmf_profile(x, J, lower, controls)
}


# Every comparison checks order stability of BOTH representations. For
# comparisons to a separately integrated PMF, add error estimates and
# enforce the absolute first-mass and total-variation limits as well.
.marginal_compare_pmf <- function(x, y, controls, independent = FALSE) {
  if (!x$ok || !y$ok) {
    return(list(passed = FALSE, reason = if (!x$ok) x$reason else y$reason))
  }
  at <- controls$abs_tol
  rt <- controls$rel_tol
  delta <- x$pmf - y$pmf
  l1 <- sum(abs(delta))
  tv_error <- x$tv_error + y$tv_error
  l1_ok <- .dp_verify_numeric(l1, 0, 2 * tv_error, at + rt, 0)
  u <- x$error + y$error
  direct_ok <- .dp_verify_numeric(x$value, y$value, u, at, rt)
  represented_ok <- .dp_verify_numeric(x$represented, y$represented, u, at, rt)
  first_ok <- .dp_verify_numeric(x$pmf[[2L]], y$pmf[[2L]], u[[3L]], 1e-8, 0)
  if (x$pmf[[2L]] == 0 || y$pmf[[2L]] == 0) {
    first_ok <- first_ok && x$pmf[[2L]] == 0 && y$pmf[[2L]] == 0 &&
      .dp_verify_numeric(x$logp[[2L]], y$logp[[2L]], 0, at, rt)
  }
  log_u <- x$log_error + y$log_error
  logs_ok <- .dp_log_agree(x$logp[-1L], y$logp[-1L], log_u, at, rt) &&
    .dp_first_log_close(x$logp[[2L]], y$logp[[2L]])
  variance_ok <- .dp_small_variance_ok(x$value[[2L]], y$value[[2L]]) &&
    .dp_small_variance_ok(x$represented[[2L]], y$represented[[2L]])
  tv_ok <- .dp_verify_numeric(l1 / 2, 0, tv_error, 1e-6, 0)
  cdf_error <- max(abs(cumsum(delta)))
  same_order_ok <- isTRUE(x$audit$passed) && isTRUE(y$audit$passed)
  limits <- c(x$limits, y$limits, x$reason, y$reason)
  reason <- if (!same_order_ok) {
    if (l1_ok) "pmf_moment_disagreement" else "higher_order_and_pmf_moment_disagreement"
  } else if (any(limits != "ok")) {
    limits[limits != "ok"][[1L]]
  } else if (!l1_ok || !direct_ok || !represented_ok) {
    "higher_order_disagreement"
  } else if (!logs_ok || !variance_ok) {
    "log_mass_or_variance_disagreement"
  } else if (independent && (!first_ok || !tv_ok ||
                             !.dp_verify_numeric(cdf_error, 0, tv_error, 1e-6, 0))) {
    "independent_pmf_disagreement"
  } else "ok"
  list(passed = reason == "ok", reason = reason,
       direct_passed = direct_ok, represented_passed = represented_ok,
       log_mass_passed = logs_ok, small_variance_passed = variance_ok,
       max_log_difference = max(abs(x$logp[-1L] - y$logp[-1L])),
       max_log_uncertainty = max(log_u),
       l1_difference = l1, max_difference = max(abs(delta)), tolerance = at + rt,
       l1_passed = l1_ok, tv = l1 / 2, tv_error = tv_error, tv_passed = tv_ok,
       max_cdf_difference = cdf_error, P1_difference = abs(delta[[2L]]),
       P1_passed = first_ok, uncertainty = u,
       moment_consistency = list(passed = same_order_ok, selected = x$audit,
                                 verification = y$audit))
}


# Do not duplicate entire distributions for each attempt in public metadata.
.marginal_pmf_evidence <- function(x) {
  if (!is.null(x$logp)) x$log_p1_pmf <- x$logp[[2L]]
  x$logp <- x$pmf <- NULL
  x
}


# Counts whose probabilities cannot be told apart from the largest one. `p`
# starts at count zero and `error` bounds the error of each probability. The
# rule applies only while that bound is small, so a poor calculation cannot
# turn different probabilities into a tie.
.MODE_TIE_MAX_ERROR <- 1e-10

.marginal_tied_modes <- function(p, error) {
  tied <- which(max(p) - p <= 2 * error) - 1L
  if (error <= .MODE_TIE_MAX_ERROR) tied else tied[0L]
}


# Add a selected-versus-verification audit for an integer-valued functional.
# The selected value remains the return value. A disagreement can only
# downgrade provenance; it never causes verification-order substitution.
# If several counts share the largest probability, record all of them in
# `tied` and report the smallest. `ties = FALSE` keeps the rule of 3.0.0,
# which left such a mode undecided.
.marginal_record_discrete_verification <- function(
    metadata, component, selected, verification,
    probabilities = NULL, reference = NULL, ties = TRUE) {
  performed <- !is.null(verification)
  selected_values <- unname(as.integer(selected))
  verification_values <- if (performed) {
    unname(as.integer(verification))
  } else {
    NULL
  }
  passed <- if (performed) {
    identical(selected_values, verification_values)
  } else {
    NA
  }

  # An integer decision is not robust when the independent CDF error
  # interval overlaps the requested probability. Endpoints are exact.
  resolved <- NA
  tied <- NULL
  if (!is.null(reference)) {
    p <- reference$pmf
    u <- reference$error
    if (is.null(probabilities)) {
      k <- selected_values + 1L
      resolved <- p[[k]] - max(p[-k]) > 2 * u
      candidates <- if (ties && !resolved) .marginal_tied_modes(p, u)
      if (length(candidates) > 1L && performed &&
          all(c(selected_values, verification_values) %in% candidates)) {
        tied <- candidates
        selected_values <- verification_values <- min(tied)
        resolved <- passed <- TRUE
      }
    } else {
      cdf <- .marginal_cdf_from_pmf(p)
      k <- selected_values
      resolved <- all(probabilities %in% c(0, 1) |
                        ((k == 1L | cdf[k] + u < probabilities) &
                         (k == length(p) - 1L | cdf[k + 1L] - u >= probabilities)))
    }
    passed <- isTRUE(passed) && resolved
  }
  if (is.null(metadata$discrete_verification)) {
    metadata$discrete_verification <- list()
  }
  metadata$discrete_verification[[component]] <- list(
    performed = performed,
    passed = passed,
    probabilities = if (is.null(probabilities)) {
      NULL
    } else {
      unname(probabilities)
    },
    selected = selected_values,
    verification = verification_values,
    reference_resolved = resolved
  )
  if (!is.null(tied)) metadata$discrete_verification[[component]]$tied <- tied

  if (identical(passed, FALSE)) {
    if (identical(metadata$status, "converged")) {
      metadata$reason <- paste0("discrete_", component, "_disagreement")
    }
    metadata$status <- "approximate"
    metadata$verification$passed <- FALSE
  }
  metadata
}


.marginal_enforce_discrete_verification <- function(
    metadata, strict, context) {
  failed <- names(Filter(
    function(record) identical(record$passed, FALSE),
    metadata$discrete_verification
  ))
  if (length(failed) && startsWith(metadata$reason, "discrete_")) {
    notify <- if (isTRUE(strict)) .dpprior_abort_invalid else .dpprior_warn
    notify(
      sprintf(
        "%s is not stable under independent verification (%s)",
        context, paste(failed, collapse = ", ")
      ),
      if (isTRUE(strict)) "dpprior_marginal_convergence_error" else
        c("dpprior_marginal_convergence_warning", "dpprior_marginal_warning"), "M_verify",
      metadata$verification$M_verification,
      "stable selected and verification discrete summaries",
      paste0("discrete_", paste(failed, collapse = "_"), "_disagreement")
    )
  }
  invisible(metadata)
}

#' Log probabilities of the cluster count under a Gamma prior
#'
#' Combine conditional count distributions on the log scale to preserve
#' small tail probabilities. See [pmf_K_marginal()] for probabilities on
#' the original scale.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param logS Log Stirling table from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, by default 80.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for comparing distributions and moments.
#' @param strict If `TRUE`, require a second order and successful verification.
#'
#' @details
#' At each node \eqn{m}, first normalize the conditional probabilities
#' \eqn{p_{k\mid m}}{p_(k|m)}. For quadrature weights \eqn{w_m}, sum on the log scale,
#' \deqn{\log p_k \approx \log\sum_m
#'   \exp\{\log w_m+\log p_{k\mid m}\}.}{log p_k is approximately log(sum over m of exp(log w_m + log p_(k|m))).}
#' Verification compares the full distributions, the probability of
#' one cluster and the moments computed directly and from the probabilities.
#' It also checks both orders against an integral over log concentration.
#' A replacement integral requires a separate check.
#'
#' @return A numeric vector of length `J + 1`. Entry `k + 1` holds the
#'   log probability of `k` clusters. The first entry is `-Inf`.
#'   The `"marginal_metadata"` attribute records the method and checks,
#'   including the original comparisons if a replacement was used.
#' @keywords internal
log_pmf_K_marginal <- function(
    J, a, b, logS, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  .dp_log_pmf_impl(J, a, b, logS, M, M_verify, abs_tol, rel_tol, strict)
}

# During validation of an unsuccessful historical attempt, recompute the
# original two orders without replacing them with a now-available integral.
# Public calculations always request the independent computation.
.dp_log_pmf_impl <- function(J, a, b, logS, M, M_verify, abs_tol, rel_tol,
                             strict, replay_unavailable = FALSE) {
  # Input validation
  assert_valid_J(J)
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  .check_logS_size(J, logS)
  J <- as.integer(J)
  controls <- .marginal_verification_controls(
    M, M_verify, abs_tol, rel_tol, strict
  )
  orders <- .dp_verify_orders(controls$M, controls$M_verify)
  lower <- .dp_log_first_bound(J, a, b)
  selected <- .marginal_gl_pmf(J, a, b, logS, controls$M, controls, lower)
  verification <- NULL
  reference <- NULL
  performed <- orders$requested
  orders$attempted <- orders$used
  passed <- NA
  reason <- if (!selected$ok) {
    selected$reason
  } else if (!orders$available) {
    orders$reason
  } else if (selected$limits != "ok") {
    selected$limits
  } else orders$reason
  comparison <- list(l1_difference = NA_real_, max_difference = NA_real_,
                     tolerance = NA_real_, l1_passed = NA,
                     moment_consistency = list(passed = NA, selected = NULL,
                                               verification = NULL))
  attempts <- NULL
  if (performed) {
    verification <- .marginal_gl_pmf(J, a, b, logS, controls$M_verify, controls, lower)
    if (identical(verification$reason, "quadrature_unavailable")) {
      orders$used <- NA_integer_
      orders$reason <- "quadrature_unavailable"
    }
    comparison <- .marginal_compare_pmf(selected, verification, controls)
    # Switching algorithms must not conceal a corrupted Stirling table.
    row <- J + 1L
    table_ok <- identical(as.numeric(logS[row, 2:row]),
                          as.numeric(compute_log_stirling(J)[row, 2:row]))
    reference <- if (replay_unavailable) {
      list(ok = FALSE, engine = "legendre", reason = "independent_reference_unavailable")
    } else .marginal_reference_pmf(J, a, b, "legendre", controls, lower)
    first <- .marginal_compare_pmf(selected, reference, controls, TRUE)
    second <- .marginal_compare_pmf(verification, reference, controls, TRUE)
    attempts <- list(
      gauss_laguerre = list(selected = .marginal_pmf_evidence(selected),
                            verification = .marginal_pmf_evidence(verification),
                            table_passed = table_ok, comparison = comparison),
      legendre = .marginal_pmf_evidence(reference),
      selected_vs_legendre = first, verification_vs_legendre = second
    )
    passed <- table_ok && comparison$passed && first$passed && second$passed
    reason <- if (!table_ok) "stirling_table_mismatch" else if (!comparison$passed) {
      comparison$reason
    } else if (!reference$ok) reference$reason else if (!passed) {
      "independent_pmf_disagreement"
    } else "higher_order_agreement"

    attempts$original_reason <- reason
    # If a PMF disagrees with the direct calculation at its own nodes,
    # preserve the failure. A different integrator may repair quadrature
    # bias or unavailable nodes, but may not mask malformed input.
    coherent <- function(x) !x$ok || isTRUE(x$audit$passed)
    if (!passed && table_ok && coherent(selected) && coherent(verification) &&
        isTRUE(reference$ok)) {
      alternative <- .marginal_reference_pmf(J, a, b, "chebyshev", controls, lower)
      fallback <- .marginal_compare_pmf(reference, alternative, controls, TRUE)
      attempts$chebyshev <- .marginal_pmf_evidence(alternative)
      attempts$fallback <- fallback
      if (fallback$passed) {
        selected <- reference
        verification <- alternative
        reference <- alternative
        comparison <- fallback
        passed <- TRUE
        reason <- "alternative_independently_verified"
      }
    }
  }
  if (!selected$ok || (controls$strict && !isTRUE(passed))) {
    .dpprior_abort_invalid(
      sprintf("marginal PMF could not establish distribution accuracy (%s)", reason),
      "dpprior_marginal_convergence_error", "M_verify",
      attempts, "independent distribution and moment agreement", reason
    )
  }
  status <- if (isTRUE(passed)) "converged" else "approximate"
  comparison$reason <- NULL
  comparison$passed <- NULL
  metadata <- list(
    schema_version = 2L,
    engine = if (identical(selected$engine, "legendre")) "log-gamma-legendre" else
      selected$engine,
    orders = orders,
    status = status,
    reason = reason,
    support = c(lower = 1L, upper = J),
    returned_support = c(lower = 0L, upper = J),
    normalization = list(
      log_constant = selected$log_normalization,
      probability_sum = selected$probability_sum,
      underflow_zero_count = selected$underflow_zero_count,
      conditional_max_error = selected$conditional_max_error,
      log_p1 = selected$logp[[2L]], log_bound = lower, limits = selected$limits
    ),
    truncation = list(
      truncated = FALSE, requested_mass = 1, achieved_mass = 1, omitted_mass = 0
    ),
    verification = c(list(
      performed = performed, passed = passed,
      M_selected = controls$M,
      M_verification_required = controls$M_verification_required,
      verification_available = controls$verification_available,
      M_verification = orders$used,
      absolute_tolerance = controls$abs_tol,
      relative_tolerance = controls$rel_tol,
      attempts = attempts
    ), comparison),
    selected = selected$node_rule,
    verification_rule = verification$node_rule
  )
  logp <- selected$logp
  attr(logp, "marginal_metadata") <- metadata
  if (!is.null(verification$logp)) {
    attr(logp, ".marginal_verification_logp") <- verification$logp
  }
  if (isTRUE(passed)) {
    attr(logp, ".marginal_reference") <- list(pmf = reference$pmf,
                                              error = reference$tv_error)
  }
  logp
}


# =============================================================================
# Core Exported Functions
# =============================================================================

#' Prior probabilities for the number of occupied clusters
#'
#' Find the probability of each possible cluster count among `J` units,
#' averaging over a Gamma prior for the concentration parameter.
#' Use [pmf_K_given_alpha()] to hold the concentration fixed instead.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter \eqn{\alpha}{alpha}.
#' @param logS Log Stirling numbers from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512. Omit it for a single, unchecked calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for numerical comparisons.
#' @param strict If `TRUE`, require `M_verify` and stop if verification fails.
#'
#' @details
#' Let \eqn{g_{a,b}}{g_(a,b)} be the Gamma density. The probability of \eqn{k}
#' occupied clusters is
#' \deqn{\Pr(K_J=k) = \int_0^\infty \Pr(K_J=k \mid \alpha)
#'        g_{a,b}(\alpha)\,d\alpha.}{Pr(K_J=k) = integral(0,Inf) Pr(K_J=k | alpha) * g_(a,b)(alpha) d alpha.}
#' The integrand uses the count distribution in Antoniak (1974, p. 1161).
#' The numerical calculation combines conditional probabilities on the
#' log scale using the nodes and weights of [build_gamma_quadrature()].
#'
#' Supplying `M_verify` requests checks on the distribution as well as
#' its moments. The checks compare the two orders, including the sum of
#' absolute probability differences, and use a separate integral over
#' log concentration. A replacement integral must pass an independent
#' check. See [exact_K_moments()] for the limits on these calculations.
#'
#' @return A numeric vector of length `J + 1` whose entries sum to one.
#'   Entry `k + 1` gives the probability of `k` clusters. The first
#'   entry is zero. All counts from 1 through `J` are included.
#'   The `"marginal_metadata"` attribute reports the integration method,
#'   normalization and checks. Look for `status = "converged"`.
#'   Without successful verification, a returned result is marked
#'   `"approximate"`. An unsuccessful check can also give a warning.
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' p <- pmf_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
#' attr(p, "marginal_metadata")[c("status", "engine")]
#' # Compare the mean computed from the probabilities with direct integration.
#' m <- exact_K_moments(50, 1.5, 0.5, M_verify = 160, strict = TRUE)
#' c(from_pmf = sum((0:50) * p), direct = m$mean)
#'
#' @references
#' Antoniak, C. E. (1974). Mixtures of Dirichlet processes with applications
#' to Bayesian nonparametric problems. \emph{The Annals of Statistics},
#' 2(6), 1152--1174. \doi{10.1214/aos/1176342871}
#'
#' @concept marginal_K
#' @family marginal count functions
#' @export
pmf_K_marginal <- function(
    J, a, b, logS, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  # Compute in log-space for numerical stability
  logp <- log_pmf_K_marginal(
    J, a, b, logS, M, M_verify, abs_tol, rel_tol, strict
  )
  .dp_pmf_from_log(logp, J, M)
}

.dp_pmf_from_log <- function(logp, J, M) {
  metadata <- attr(logp, "marginal_metadata", exact = TRUE)
  verification_logp <- attr(
    logp, ".marginal_verification_logp", exact = TRUE
  )

  if (!isTRUE(metadata$verification$passed) &&
      !identical(metadata$reason, "fixed_order_unverified")) {
    .dpprior_warn(
      sprintf("marginal PMF is unverified (%s)", metadata$reason),
      c("dpprior_marginal_convergence_warning", "dpprior_marginal_warning"), "M", M,
      "verified probabilities before inference", metadata$reason
    )
  }
  # Convert to linear scale without leaking the private log vectors.
  pmf <- exp(as.numeric(logp))
  attr(pmf, ".marginal_reference") <- attr(logp, ".marginal_reference", exact = TRUE)

  # Enforce P(K=0) = 0 exactly. Any invalid mixed mass is a typed failure;
  # normalization is never replaced by a synthetic distribution.
  pmf[1L] <- 0.0
  pre_rescale_sum <- sum(pmf)
  if (!is.finite(pre_rescale_sum) || pre_rescale_sum <= 0) {
    .marginal_pmf_abort(
      "marginal PMF has invalid linear-scale probability mass",
      "probability_sum", pre_rescale_sum,
      "finite positive probability mass", "invalid_probability_mass"
    )
  }
  pmf <- pmf / pre_rescale_sum
  .dpprior_validate_pmf(pmf, expected_length = as.integer(J) + 1L)

  metadata$normalization$pre_rescale_probability_sum <- pre_rescale_sum
  metadata$normalization$probability_sum <- sum(pmf)
  metadata$normalization$linear_rescale <- abs(pre_rescale_sum - 1)
  metadata$normalization$underflow_zero_count <- sum(pmf[-1L] == 0)
  metadata$truncation$achieved_mass <- sum(pmf[-1L])
  metadata$truncation$omitted_mass <- 0
  attr(pmf, "marginal_metadata") <- metadata

  # Retain the independent distribution only as private computational state
  # for CDF/quantile/mode/summary verification. It is never returned in place
  # of the selected-order PMF.
  if (!is.null(verification_logp)) {
    verification_pmf <- exp(verification_logp)
    verification_pmf[[1L]] <- 0
    verification_mass <- sum(verification_pmf)
    if (!is.finite(verification_mass) || verification_mass <= 0) {
      .marginal_pmf_abort(
        "verification PMF has invalid linear-scale probability mass",
        "verification_probability_sum", verification_mass,
        "finite positive probability mass", "invalid_probability_mass"
      )
    }
    verification_pmf <- verification_pmf / verification_mass
    .dpprior_validate_pmf(
      verification_pmf, expected_length = as.integer(J) + 1L
    )
    attr(pmf, ".marginal_verification_pmf") <- verification_pmf
  }

  pmf
}


#' Cumulative probabilities for the cluster count under a Gamma prior
#'
#' Find the prior probability that `J` units occupy at most \eqn{k}
#' clusters for each \eqn{k} from 0 through `J`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter \eqn{\alpha}{alpha}.
#' @param logS Log Stirling numbers from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512. Omit it for a single, unchecked calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for numerical comparisons.
#' @param strict If `TRUE`, require `M_verify` and stop if verification fails.
#'
#' @return A nondecreasing numeric vector of length `J + 1`, starting
#'   at zero and ending at one. Entry `k + 1` gives
#'   \eqn{\Pr(K_J \leq k)}{Pr(K_J <= k)}. The `"marginal_metadata"` attribute records
#'   the checks described in [pmf_K_marginal()].
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' F_K <- cdf_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
#' # Probability of at most 10 clusters, then of 4 through 10 clusters.
#' c(at_most_10 = F_K[11], four_to_ten = F_K[11] - F_K[4])
#'
#' @concept marginal_K
#' @family marginal count functions
#' @export
cdf_K_marginal <- function(
    J, a, b, logS, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  pmf <- pmf_K_marginal(
    J, a, b, logS, M, M_verify, abs_tol, rel_tol, strict
  )
  metadata <- attr(pmf, "marginal_metadata", exact = TRUE)
  verification_pmf <- attr(
    pmf, ".marginal_verification_pmf", exact = TRUE
  )
  cdf <- .marginal_cdf_from_pmf(pmf)
  attr(cdf, ".marginal_reference") <- attr(pmf, ".marginal_reference", exact = TRUE)
  attr(cdf, "marginal_metadata") <- metadata
  if (!is.null(verification_pmf)) {
    attr(cdf, ".marginal_verification_cdf") <-
      .marginal_cdf_from_pmf(verification_pmf)
  }
  cdf
}


#' Quantiles of the cluster count under a Gamma prior
#'
#' Find the smallest cluster count whose cumulative prior probability
#' reaches `p`. At the endpoints the function returns 1 for `p = 0` and
#' `J` for `p = 1`.
#'
#' @param p One or more probabilities between zero and one, inclusive.
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter \eqn{\alpha}{alpha}.
#' @param logS Log Stirling numbers from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512. Omit it for a single, unchecked calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for numerical comparisons.
#' @param strict If `TRUE`, require `M_verify` and stop if verification fails.
#'
#' @details
#' A small error in a probability can change an integer quantile. With
#' `M_verify`, the two quantiles must agree and the independent integration
#' check must distinguish the requested probability from a jump that
#' could change the answer. For an unresolved quantile the result is
#' marked `"approximate"`, or an error is raised if `strict = TRUE`.
#'
#' @return An integer vector of the same length as `p`. The
#'   `"marginal_metadata"` attribute includes `status` and the results
#'   of the discrete comparisons. The check does not substitute the
#'   second quantile for the first.
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' q <- quantile_K_marginal(c(0, 0.25, 0.5, 0.75, 1), 50, 1.5, 0.5, logS,
#'                          M_verify = 160, strict = TRUE)
#' as.integer(q)
#' q[4] - q[2]  # Interquartile range in clusters
#'
#' @concept marginal_K
#' @family marginal count functions
#' @export
quantile_K_marginal <- function(
    p, J, a, b, logS, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  # Input validation
  assert_probability(p, "p")
  assert_valid_J(J)

  J <- as.integer(J)
  cdf <- cdf_K_marginal(
    J, a, b, logS, M, M_verify, abs_tol, rel_tol, strict
  )

  quantiles <- .marginal_quantile_from_cdf(p, cdf, J)
  verification_cdf <- attr(
    cdf, ".marginal_verification_cdf", exact = TRUE
  )
  verification_quantiles <- if (is.null(verification_cdf)) {
    NULL
  } else {
    .marginal_quantile_from_cdf(p, verification_cdf, J)
  }
  metadata <- .marginal_record_discrete_verification(
    attr(cdf, "marginal_metadata", exact = TRUE),
    "quantile", quantiles, verification_quantiles,
    probabilities = p, reference = attr(cdf, ".marginal_reference", exact = TRUE)
  )
  .marginal_enforce_discrete_verification(
    metadata, strict, "marginal quantile"
  )
  attr(quantiles, "marginal_metadata") <- metadata
  quantiles
}


#' Most likely cluster count under a Gamma prior
#'
#' Find the most probable number of clusters among `J` units. If the
#' largest computed probability occurs at several counts, the function
#' takes the smallest of them.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter \eqn{\alpha}{alpha}.
#' @param logS Log Stirling numbers from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512. Omit it for a single, unchecked calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for numerical comparisons.
#' @param strict If `TRUE`, require `M_verify` and stop if verification fails.
#'
#' @details
#' With `M_verify`, the function also checks the mode. Usually both
#' calculations must give the same mode, and an independent integral must
#' separate its probability from the next largest one. Two or more counts
#' can also share the largest probability. If their probabilities are equal
#' within a small calculation error, each calculation may pick any of them
#' and the function returns the smallest. Without `M_verify` there is no
#' check, and rounding error decides which of the tied counts is returned.
#'
#' @return One integer between 1 and `J`. Inspect `status` in the
#'   `"marginal_metadata"` attribute. If the check cannot resolve the
#'   mode, the function retains the first mode as `"approximate"`
#'   or signals an error when `strict = TRUE`.
#'
#'   After a check that found a tie, the element
#'   `discrete_verification$mode$tied` of the attribute lists all the
#'   tied counts.
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' k <- mode_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
#' p <- pmf_K_marginal(50, 1.5, 0.5, logS, M_verify = 160, strict = TRUE)
#' c(mode = as.integer(k), probability = p[k + 1L])
#'
#' @concept marginal_K
#' @family marginal count functions
#' @export
mode_K_marginal <- function(
    J, a, b, logS, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  pmf <- pmf_K_marginal(
    J, a, b, logS, M, M_verify, abs_tol, rel_tol, strict
  )
  mode <- as.integer(which.max(pmf) - 1L)
  verification_pmf <- attr(
    pmf, ".marginal_verification_pmf", exact = TRUE
  )
  verification_mode <- if (is.null(verification_pmf)) {
    NULL
  } else {
    as.integer(which.max(verification_pmf) - 1L)
  }
  metadata <- .marginal_record_discrete_verification(
    attr(pmf, "marginal_metadata", exact = TRUE),
    "mode", mode, verification_mode,
    reference = attr(pmf, ".marginal_reference", exact = TRUE)
  )
  .marginal_enforce_discrete_verification(metadata, strict, "marginal mode")
  mode <- metadata$discrete_verification$mode$selected
  attr(mode, "marginal_metadata") <- metadata
  mode
}


#' Summarize the prior distribution of the cluster count
#'
#' Calculate moments, quantiles and the mode of the number of clusters
#' occupied by `J` units. The moments use [pmf_K_marginal()]. For a
#' calculation from the conditional moments, see
#' [exact_K_moments()].
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter \eqn{\alpha}{alpha}.
#' @param logS Log Stirling numbers from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param probs Probabilities for the quantiles, each in `[0, 1]`.
#'   The median is reported separately even when 0.5 is omitted.
#' @param M_verify Optional second order, at least `max(2 * M, M + 40)`
#'   and at most 512. Omit it for a single, unchecked calculation.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for numerical comparisons.
#' @param strict If `TRUE`, require `M_verify` and stop if verification fails.
#'
#' @details
#' Discrete quantiles can cover more probability than requested. To see
#' how much, compare each requested probability with the cumulative
#' probabilities immediately before and at the corresponding count.
#' When `M_verify` is supplied, the checks include the median, every
#' requested quantile and the mode. An unresolved comparison gives
#' status `"approximate"` or an error when `strict = TRUE`.
#'
#' @return A list containing `J`, `a`, `b`, `mean`, `var`, `sd`, `cv`,
#'   `mode`, `median`, `quantiles` and the full vectors `pmf` and `cdf`
#'   indexed from count zero. The integer `quantiles` follow the order
#'   of `probs`. Their names round percentages to whole numbers.
#'   Use `metadata$quantiles` for the original probabilities,
#'   `previous_cdf` and `achieved_cdf`. See `metadata$status` for the
#'   overall check. When the check of the mode finds a tie, `mode` is the
#'   smallest tied count and `metadata$discrete_verification$mode$tied`
#'   lists them all. Without `M_verify`, or if that check fails, `mode` is
#'   the count from the first calculation.
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' s <- summary_K_marginal(50, 1.5, 0.5, logS, probs = c(0.025, 0.975),
#'                         M_verify = 160, strict = TRUE)
#' s[c("mean", "var", "mode", "median")]
#' as.data.frame(s$metadata$quantiles)
#' lo <- s$quantiles[[1]]
#' hi <- s$quantiles[[2]]
#' sum(s$pmf[(lo:hi) + 1L])
#'
#' @concept marginal_K
#' @family marginal count functions
#' @export
summary_K_marginal <- function(
    J, a, b, logS, M = .QUAD_NODES_DEFAULT,
    probs = c(0.05, 0.25, 0.5, 0.75, 0.95),
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  # Input validation
  assert_probability(probs, "probs")
  assert_valid_J(J)
  J <- as.integer(J)

  # Compute PMF and CDF
  pmf <- pmf_K_marginal(
    J, a, b, logS, M, M_verify, abs_tol, rel_tol, strict
  )
  metadata <- attr(pmf, "marginal_metadata", exact = TRUE)
  verification_pmf <- attr(
    pmf, ".marginal_verification_pmf", exact = TRUE
  )
  cdf <- .marginal_cdf_from_pmf(pmf)
  verification_cdf <- if (is.null(verification_pmf)) {
    NULL
  } else {
    .marginal_cdf_from_pmf(verification_pmf)
  }

  k_vals <- 0:J

  # Mean and variance from PMF
  mean_K <- .quadrature_weighted_sum(pmf, k_vals)
  var_K <- .quadrature_weighted_sum(pmf, (k_vals - mean_K)^2)
  if (!is.finite(mean_K) || mean_K < 1 || mean_K > J ||
      !is.finite(var_K) || var_K < 0) {
    .dpprior_abort_invalid(
      "marginal PMF summary violated support or variance requirements",
      c("dpprior_marginal_summary_error", "dpprior_numerical_error"),
      "summary", c(mean = mean_K, var = var_K),
      sprintf("finite mean in [1,%d] and non-negative variance", J),
      "moment_contract"
    )
  }
  sd_K <- sqrt(var_K)
  cv_K <- if (mean_K > 0) sd_K / mean_K else Inf

  # Mode
  mode_K <- as.integer(which.max(pmf) - 1L)

  # Quantiles (vectorized)
  qs <- .marginal_quantile_from_cdf(probs, cdf, J)
  names(qs) <- paste0("q", formatC(100 * probs, format = "f", digits = 0))

  # Median (always include even if not in probs)
  median_K <- .marginal_quantile_from_cdf(0.5, cdf, J)[[1L]]

  verification_mode <- if (is.null(verification_pmf)) {
    NULL
  } else {
    as.integer(which.max(verification_pmf) - 1L)
  }
  verification_qs <- if (is.null(verification_cdf)) {
    NULL
  } else {
    .marginal_quantile_from_cdf(probs, verification_cdf, J)
  }
  verification_median <- if (is.null(verification_cdf)) {
    NULL
  } else {
    .marginal_quantile_from_cdf(0.5, verification_cdf, J)[[1L]]
  }
  reference <- attr(pmf, ".marginal_reference", exact = TRUE)
  metadata <- .marginal_record_discrete_verification(
    metadata, "mode", mode_K, verification_mode, reference = reference
  )
  mode_K <- metadata$discrete_verification$mode$selected
  metadata <- .marginal_record_discrete_verification(
    metadata, "quantile", qs, verification_qs, probabilities = probs, reference = reference
  )
  metadata <- .marginal_record_discrete_verification(
    metadata, "median", median_K, verification_median,
    probabilities = 0.5, reference = reference
  )
  .marginal_enforce_discrete_verification(
    metadata, strict, "marginal summary"
  )

  metadata$quantiles <- list(
    probabilities = probs,
    values = unname(qs),
    achieved_cdf = unname(cdf[qs + 1L]),
    previous_cdf = vapply(qs, function(q) {
      if (q <= 1L) 0 else unname(cdf[[q]])
    }, numeric(1))
  )
  attr(pmf, "marginal_metadata") <- metadata
  attr(cdf, "marginal_metadata") <- metadata
  attr(cdf, ".marginal_reference") <- reference
  if (!is.null(verification_cdf)) {
    attr(cdf, ".marginal_verification_cdf") <- verification_cdf
  }

  list(
    J = J,
    a = a,
    b = b,
    mean = as.numeric(mean_K),
    var = as.numeric(var_K),
    sd = sd_K,
    cv = cv_K,
    mode = mode_K,
    median = median_K,
    quantiles = qs,
    pmf = pmf,
    cdf = cdf,
    metadata = metadata
  )
}


# =============================================================================
# Convenience Functions
# =============================================================================

#' Compute the mean from the marginal count probabilities
#'
#' Use a single call to [pmf_K_marginal()] at order `M`. The first
#' entry represents count zero and has probability zero.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param logS Log Stirling table from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, by default 80.
#'
#' @return The mean \eqn{\sum_{k=1}^J k p_k}{sum(k=1,...,J) k * p_k}.
#'   For a comparison of integration orders, use [summary_K_marginal()]
#'   with `M_verify`.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' DPprior:::mean_K_from_marginal_pmf(50, 1.5, 0.5, logS)
#' }
#' @keywords internal
mean_K_from_marginal_pmf <- function(J, a, b, logS, M = .QUAD_NODES_DEFAULT) {
  pmf <- pmf_K_marginal(J, a, b, logS, M)
  sum((0:J) * pmf)
}


#' Compute the variance from the marginal count probabilities
#'
#' Use a single call to [pmf_K_marginal()] at order `M`. The first
#' entry represents count zero and has probability zero.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param logS Log Stirling table from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, by default 80.
#'
#' @return The variance \eqn{\sum_{k=1}^J (k-\bar{k})^2p_k}{sum(k=1,...,J) (k-k_bar)^2 * p_k}, using the mean of the same distribution.
#'   For a comparison of integration orders, use [summary_K_marginal()]
#'   with `M_verify`.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' DPprior:::var_K_from_marginal_pmf(50, 1.5, 0.5, logS)
#' }
#' @keywords internal
var_K_from_marginal_pmf <- function(J, a, b, logS, M = .QUAD_NODES_DEFAULT) {
  pmf <- pmf_K_marginal(J, a, b, logS, M)
  k_vals <- 0:J
  mean_K <- sum(k_vals * pmf)
  sum((k_vals - mean_K)^2 * pmf)
}


# =============================================================================
# Verification Functions
# =============================================================================

#' Check the marginal count probabilities
#'
#' Check that the probabilities sum to one, that count zero has no
#' mass and that no probability is negative. Also check that the
#' cumulative probabilities are nondecreasing and end at one.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param logS Log Stirling table from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, by default 80.
#' @param tol Absolute tolerance, by default `1e-10`.
#' @param verbose If `TRUE`, print the comparisons.
#'
#' @return Invisibly, `TRUE` if all comparisons pass and `FALSE` otherwise.
#'   Agreement at one order cannot establish integration accuracy.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' DPprior:::verify_pmf_marginal_properties(50, 1.5, 0.5, logS)
#' }
#' @keywords internal
verify_pmf_marginal_properties <- function(J, a, b, logS, M = .QUAD_NODES_DEFAULT,
                                           tol = 1e-10, verbose = TRUE) {
  pmf <- pmf_K_marginal(J, a, b, logS, M)

  # Test 1: Sum to 1
  sum_test <- abs(sum(pmf) - 1.0) < tol

  # Test 2: P(K=0) = 0
  zero_test <- pmf[1L] < tol

  # Test 3: All non-negative
  nonneg_test <- all(pmf >= -tol)

  # Test 4: CDF is monotonic
  cdf <- cumsum(pmf)
  monotone_test <- all(diff(cdf) >= -tol)

  # Test 5: CDF ends at 1
  cdf_end_test <- abs(cdf[J + 1L] - 1.0) < tol

  all_pass <- sum_test && zero_test && nonneg_test && monotone_test && cdf_end_test

  if (isTRUE(verbose)) {
    cat(sprintf("Marginal PMF Properties (J=%d, a=%.2f, b=%.2f):\n", J, a, b))
    cat(sprintf("  Sum = 1:          %s (sum = %.12f)\n",
                if (sum_test) "PASS" else "FAIL", sum(pmf)))
    cat(sprintf("  P(K=0) = 0:       %s (P(K=0) = %.2e)\n",
                if (zero_test) "PASS" else "FAIL", pmf[1L]))
    cat(sprintf("  Non-negative:     %s (min = %.2e)\n",
                if (nonneg_test) "PASS" else "FAIL", min(pmf)))
    cat(sprintf("  CDF monotonic:    %s\n",
                if (monotone_test) "PASS" else "FAIL"))
    cat(sprintf("  CDF[J] = 1:       %s (CDF[J] = %.12f)\n",
                if (cdf_end_test) "PASS" else "FAIL", cdf[J + 1L]))
    cat(sprintf("  Overall: %s\n", if (all_pass) "PASS" else "FAIL"))
  }

  invisible(all_pass)
}


#' Compare two calculations of the marginal count moments
#'
#' Compare the mean and variance from [summary_K_marginal()] with
#' [exact_K_moments()] at the same quadrature order. Each absolute
#' difference must be strictly less than `tol`.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param logS Log Stirling table from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M Number of quadrature nodes, by default 80.
#' @param tol Absolute tolerance, by default `1e-6`.
#' @param verbose If `TRUE`, print the comparisons.
#'
#' @return Invisibly, `TRUE` if all comparisons pass and `FALSE` otherwise.
#'   Agreement at one order cannot establish integration accuracy.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' DPprior:::verify_pmf_marginal_moments(50, 1.5, 0.5, logS)
#' }
#' @keywords internal
verify_pmf_marginal_moments <- function(J, a, b, logS, M = .QUAD_NODES_DEFAULT,
                                        tol = 1e-6, verbose = TRUE) {
  # Moments from PMF
  summary <- summary_K_marginal(J, a, b, logS, M)

  # Moments from quadrature (exact method)
  exact <- exact_K_moments(J, a, b, M)

  # Errors
  mean_err <- abs(summary$mean - exact$mean)
  var_err <- abs(summary$var - exact$var)

  pass_mean <- mean_err < tol
  pass_var <- var_err < tol
  all_pass <- pass_mean && pass_var

  if (isTRUE(verbose)) {
    cat(sprintf("Moments Consistency (J=%d, a=%.2f, b=%.2f):\n", J, a, b))
    cat(sprintf("  Mean (PMF):       %.8f\n", summary$mean))
    cat(sprintf("  Mean (quadrature):%.8f\n", exact$mean))
    cat(sprintf("  Mean error:       %.2e [%s]\n",
                mean_err, if (pass_mean) "PASS" else "FAIL"))
    cat(sprintf("  Var (PMF):        %.8f\n", summary$var))
    cat(sprintf("  Var (quadrature): %.8f\n", exact$var))
    cat(sprintf("  Var error:        %.2e [%s]\n",
                var_err, if (pass_var) "PASS" else "FAIL"))
    cat(sprintf("  Overall: %s\n", if (all_pass) "PASS" else "FAIL"))
  }

  invisible(all_pass)
}


#' Compare the marginal count distribution at successive orders
#'
#' Sum the absolute changes in probability over all counts. This
#' discrepancy is twice the total variation distance between the two
#' computed distributions. It need not decrease at every step.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive Gamma shape and rate for the concentration.
#' @param logS Log Stirling table from [compute_log_stirling()] for
#'   at least `J` units.
#' @param M_values Quadrature orders to compare, in the order given.
#' @param verbose If `TRUE`, print the comparisons.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances.
#'
#' @return Invisibly, a data frame with the order, moments and absolute
#'   changes in the moments. The column `within_budget` compares only
#'   `L1_change` with `abs_tol + rel_tol`. The first row has `NA` for
#'   the comparisons.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' DPprior:::verify_pmf_marginal_convergence(50, 1.5, 0.5, logS)
#' }
#' @keywords internal
verify_pmf_marginal_convergence <- function(J, a, b, logS,
                                            M_values = c(20L, 40L, 80L, 120L),
                                            verbose = TRUE,
                                            abs_tol = 1e-10,
                                            rel_tol = 1e-8) {
  abs_tol <- .dpprior_validate_scalar(
    abs_tol, "abs_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  rel_tol <- .dpprior_validate_scalar(
    rel_tol, "rel_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  results <- data.frame(
    M = integer(length(M_values)),
    mean = numeric(length(M_values)),
    var = numeric(length(M_values)),
    mean_change = rep(NA_real_, length(M_values)),
    var_change = rep(NA_real_, length(M_values)),
    L1_change = rep(NA_real_, length(M_values)),
    L1_tolerance = rep(NA_real_, length(M_values)),
    within_budget = rep(NA, length(M_values))
  )

  prev_pmf <- NULL

  for (i in seq_along(M_values)) {
    M <- M_values[i]
    pmf <- pmf_K_marginal(J, a, b, logS, M)
    summary <- summary_K_marginal(J, a, b, logS, M)

    results$M[i] <- M
    results$mean[i] <- summary$mean
    results$var[i] <- summary$var

    if (i > 1L) {
      results$mean_change[i] <- abs(results$mean[i] - results$mean[i - 1L])
      results$var_change[i] <- abs(results$var[i] - results$var[i - 1L])
      results$L1_change[i] <- sum(abs(pmf - prev_pmf))
      results$L1_tolerance[i] <- abs_tol + rel_tol
      results$within_budget[i] <-
        results$L1_change[i] <= results$L1_tolerance[i]
    }

    prev_pmf <- pmf
  }

  if (isTRUE(verbose)) {
    cat(sprintf("Quadrature Order Discrepancies (J=%d, a=%.2f, b=%.2f):\n",
                J, a, b))
    print(results, row.names = FALSE)
  }

  invisible(results)
}


#' Check marginal count distributions in five examples
#'
#' Check each distribution and compare its moments with direct
#' integration at the same order.
#'
#' @param verbose If `TRUE`, print the comparisons.
#'
#' @return Invisibly, `TRUE` if both checks pass for all five choices
#'   of sample size and Gamma parameters and `FALSE` otherwise.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_pmf_marginal_all()
#' }
#' @keywords internal
verify_pmf_marginal_all <- function(verbose = TRUE) {
  if (isTRUE(verbose)) {
    cat("=", rep("=", 69), "\n", sep = "")
    cat("Module 06: Marginal PMF - Full Verification Suite\n")
    cat("=", rep("=", 69), "\n\n", sep = "")
  }

  # Pre-compute Stirling numbers
  logS <- compute_log_stirling(100)

  all_pass <- TRUE

  # Test cases
  test_cases <- list(
    list(J = 50, a = 1.5, b = 0.5),
    list(J = 50, a = 2.0, b = 1.0),
    list(J = 100, a = 1.5, b = 0.5),
    list(J = 30, a = 1.0, b = 0.5),
    list(J = 50, a = 3.0, b = 1.5)
  )

  for (tc in test_cases) {
    if (isTRUE(verbose)) {
      cat(sprintf("\n[Test case: J=%d, a=%.2f, b=%.2f]\n",
                  tc$J, tc$a, tc$b))
      cat(strrep("-", 50), "\n")
    }

    pass1 <- verify_pmf_marginal_properties(tc$J, tc$a, tc$b, logS,
                                            verbose = verbose)
    pass2 <- verify_pmf_marginal_moments(tc$J, tc$a, tc$b, logS,
                                         verbose = verbose)

    all_pass <- all_pass && pass1 && pass2
  }

  # Convergence test
  if (isTRUE(verbose)) {
    cat("\n[Convergence test]\n")
    cat(strrep("-", 50), "\n")
  }
  verify_pmf_marginal_convergence(50, 1.5, 0.5, logS, verbose = verbose)

  # Summary
  if (isTRUE(verbose)) {
    cat("\n", strrep("=", 70), "\n", sep = "")
    cat(sprintf("Overall Result: %s\n",
                if (all_pass) "ALL TESTS PASSED" else "SOME TESTS FAILED"))
    cat(strrep("=", 70), "\n")
  }

  invisible(all_pass)
}
