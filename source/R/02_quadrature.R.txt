# =============================================================================
# Module 02: Gauss-Laguerre Quadrature for Gamma Distributions
# =============================================================================
#
# This module provides numerical integration against Gamma distributions
# using generalized Gauss-Laguerre quadrature.
#
# Theory Background:
# -----------------
# Standard Laguerre quadrature integrates:
#   int_0^inf f(x) x^beta e^{-x} dx = sum w_m f(x_m)
#
# For Gamma(a, b) prior expectations E[g(alpha)]:
#   E[g(alpha)] = int_0^inf g(alpha) p(alpha|a,b) d_alpha
#
# Using change of variables x = b*alpha:
#   E[g(alpha)] = (1/Gamma(a)) int_0^inf g(x/b) x^{a-1} e^{-x} dx
#
# Generalized Gauss-Laguerre quadrature with parameter alpha_param = a - 1
# provides nodes and weights for exact integration of polynomial * weight.
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Reference: Lee (2026), Sections 2--3
# =============================================================================


# Dense symmetric eigendecomposition has O(M^2) memory and O(M^3) time.
# Keep the supported node count and cache policy local to this implementation;
# callers continue to use the existing public APIs.
.QUADRATURE_MAX_NODES <- 512L
.QUADRATURE_CACHE_MAX_ENTRIES <- 16L


# A verification computation must be materially higher order than the selected
# rule. Keep this formula in one place so generic quadrature and all marginal
# distribution callers enforce the same independence contract.
.quadrature_verification_required_order <- function(M) {
  as.integer(max(2 * M, M + 40L))
}

.dpprior_quadrature_cache <- local({
  cache <- new.env(parent = emptyenv())
  cache$entries <- new.env(parent = emptyenv())
  cache$order <- character()
  cache$hits <- 0L
  cache$misses <- 0L
  cache$evictions <- 0L
  cache
})


.quadrature_cache_key <- function(M, alpha_param) {
  if (identical(alpha_param, -0)) alpha_param <- 0
  sprintf("M=%d|alpha=%.17g", as.integer(M), alpha_param)
}


.clear_quadrature_cache <- function() {
  keys <- ls(.dpprior_quadrature_cache$entries, all.names = TRUE)
  if (length(keys)) {
    rm(list = keys, envir = .dpprior_quadrature_cache$entries)
  }
  .dpprior_quadrature_cache$order <- character()
  .dpprior_quadrature_cache$hits <- 0L
  .dpprior_quadrature_cache$misses <- 0L
  .dpprior_quadrature_cache$evictions <- 0L
  invisible(TRUE)
}


.quadrature_cache_info <- function() {
  keys <- ls(.dpprior_quadrature_cache$entries, all.names = TRUE)
  bytes <- if (!length(keys)) {
    0
  } else {
    sum(vapply(keys, function(key) {
      as.numeric(utils::object.size(get(
        key,
        envir = .dpprior_quadrature_cache$entries,
        inherits = FALSE
      )))
    }, numeric(1)))
  }

  list(
    policy = "LRU",
    max_entries = .QUADRATURE_CACHE_MAX_ENTRIES,
    entries = length(keys),
    keys = .dpprior_quadrature_cache$order,
    hits = .dpprior_quadrature_cache$hits,
    misses = .dpprior_quadrature_cache$misses,
    evictions = .dpprior_quadrature_cache$evictions,
    bytes = bytes
  )
}


.quadrature_cache_get <- function(key) {
  if (!exists(key, envir = .dpprior_quadrature_cache$entries,
              inherits = FALSE)) {
    .dpprior_quadrature_cache$misses <-
      .dpprior_quadrature_cache$misses + 1L
    return(NULL)
  }

  .dpprior_quadrature_cache$hits <- .dpprior_quadrature_cache$hits + 1L
  .dpprior_quadrature_cache$order <- c(
    setdiff(.dpprior_quadrature_cache$order, key), key
  )
  result <- get(key, envir = .dpprior_quadrature_cache$entries,
                inherits = FALSE)
  metadata <- attr(result, "quadrature_metadata", exact = TRUE)
  metadata$cache_hit <- TRUE
  attr(result, "quadrature_metadata") <- metadata
  result
}


.quadrature_cache_set <- function(key, value) {
  entries <- .dpprior_quadrature_cache$entries
  is_new <- !exists(key, envir = entries, inherits = FALSE)

  if (is_new && length(.dpprior_quadrature_cache$order) >=
      .QUADRATURE_CACHE_MAX_ENTRIES) {
    evict <- .dpprior_quadrature_cache$order[1L]
    rm(list = evict, envir = entries)
    .dpprior_quadrature_cache$order <-
      .dpprior_quadrature_cache$order[-1L]
    .dpprior_quadrature_cache$evictions <-
      .dpprior_quadrature_cache$evictions + 1L
  }

  assign(key, value, envir = entries)
  .dpprior_quadrature_cache$order <- c(
    setdiff(.dpprior_quadrature_cache$order, key), key
  )
  invisible(value)
}


# Retrieve the versioned computation metadata without changing the public
# list components returned by the quadrature constructors.
.quadrature_metadata <- function(x) {
  metadata <- attr(x, "quadrature_metadata", exact = TRUE)
  if (is.null(metadata)) {
    stop("x does not contain DPprior quadrature metadata", call. = FALSE)
  }
  metadata
}


# Evaluate a scalar integrand at quadrature nodes without allowing recycling,
# vector-valued returns, or non-finite values to enter a weighted sum.
.quadrature_evaluate_integrand <- function(f, nodes) {
  if (!is.function(f)) {
    .dpprior_abort_invalid(
      "f must be a function",
      "dpprior_integrand_error", "f", f, "function", "type"
    )
  }

  vapply(nodes, function(node) {
    .dpprior_validate_scalar(
      f(node), "f(alpha)", .subclass = "dpprior_integrand_error"
    )
  }, numeric(1))
}


# Form a convex quadrature sum after scaling by the largest absolute value.
# This avoids overflow in intermediate partial sums when every nodewise value
# is finite but close to the largest representable double.
.quadrature_weighted_sum <- function(weights, values,
                                     fail_on_nonfinite = TRUE) {
  if (!is.numeric(weights) || !is.numeric(values) ||
      length(weights) != length(values) || length(weights) == 0L ||
      any(!is.finite(weights)) || any(weights < 0) ||
      any(!is.finite(values))) {
    .dpprior_abort_invalid(
      "quadrature weights and values must be equal-length finite numeric vectors with non-negative weights",
      "dpprior_numerical_error", "weights/values", list(weights, values),
      "valid weighted-sum inputs", "invalid_weighted_sum"
    )
  }
  weight_total <- sum(weights)
  if (!is.finite(weight_total) || weight_total <= 0) {
    .dpprior_abort_invalid(
      "quadrature weights must have a finite positive total",
      "dpprior_numerical_error", "weights", weights,
      "finite positive weight total", "invalid_weight_total"
    )
  }
  normalized_weights <- weights / weight_total
  max_abs <- max(abs(values))
  result <- if (max_abs == 0) {
    0
  } else {
    scaled_result <- sum(normalized_weights * (values / max_abs))
    # Exact convexity bounds the scaled result to [-1,1]. Enforce only that
    # structural bound so a 1+epsilon normalized-weight total cannot turn a
    # finite double-maximum constant into a false overflow.
    if (scaled_result > 1 && scaled_result <= 1 + 64 * .Machine$double.eps) {
      scaled_result <- 1
    }
    if (scaled_result < -1 && scaled_result >= -1 - 64 * .Machine$double.eps) {
      scaled_result <- -1
    }
    max_abs * scaled_result
  }

  if (!is.finite(result) && fail_on_nonfinite) {
    .dpprior_abort_invalid(
      "Gamma quadrature produced a non-finite weighted integral",
      "dpprior_numerical_error", "f", values,
      "finite weighted integral", "nonfinite_integral"
    )
  }
  result
}


#' Compute generalized Gauss-Laguerre nodes and weights
#'
#' Use the rule to approximate an integral with weight
#' \eqn{x^\beta e^{-x}}{x^beta * exp(-x)} on the positive real line. The argument
#' `alpha_param` supplies \eqn{\beta}{beta}. With the unnormalized weights
#' \eqn{w_m}, the approximation is
#' \deqn{\int_0^\infty f(x)x^\beta e^{-x}\,dx
#'   \approx \sum_{m=1}^M w_m f(x_m).}{integral(0,Inf) f(x) * x^beta * exp(-x) dx is approximately sum(m=1,...,M) w_m * f(x_m).}
#'
#' @param M Number of nodes, an integer from 1 to 512.
#' @param alpha_param Finite exponent greater than -1. The default
#'   of zero gives the standard Laguerre rule. For a Gamma distribution
#'   with shape `a` use `a - 1`. See [build_gamma_quadrature()] to
#'   account for the rate.
#'
#' @details
#' The generalized Laguerre polynomials are orthogonal under this
#' weight. The Golub-Welsch method uses their symmetric tridiagonal
#' Jacobi matrix of order \eqn{M}. Its diagonal entries are
#' \eqn{2k + 1 + \beta}{2k + 1 + beta} for \eqn{k = 0,\ldots,M-1}{k = 0,...,M-1}. The adjacent
#' off-diagonal entries are \eqn{\sqrt{k(k+\beta)}}{sqrt(k*(k+beta))} for
#' \eqn{k = 1,\ldots,M-1}{k = 1,...,M-1}. The eigenvalues give the nodes. The squared
#' first entries of the corresponding unit eigenvectors give the
#' normalized weights.
#'
#' @return A list of four numeric vectors, each of length `M`.
#'
#'   * `nodes` gives the points \eqn{x_m} in increasing order.
#'   * `weights` gives the integration weights. In exact arithmetic they
#'     sum to \eqn{\Gamma(\beta+1)}{Gamma(beta+1)}. Large exponents can give `Inf`.
#'   * `weights_log` gives their natural logarithms.
#'   * `weights_norm` gives weights scaled to sum to one. Small weights
#'     can round to zero, in which case `weights_log` can contain `-Inf`.
#'
#'   The `quadrature_metadata` attribute records the order, exponent,
#'   algorithm, number of zero normalized weights, and whether the
#'   function reused a previously computed rule.
#'
#' @examples
#' q <- gauss_laguerre_nodes(40)
#' sum(q$weights)                           # Gamma(1) = 1
#'
#' q <- gauss_laguerre_nodes(80, alpha_param = 1.5)
#' c(raw = sum(q$weights), expected = gamma(2.5))
#' sum(q$weights_norm)                      # 1
#'
#' @references
#' Golub, G. H., & Welsch, J. H. (1969). Calculation of Gauss Quadrature Rules.
#' \emph{Mathematics of Computation}, 23(106), 221-230.
#'
#' @seealso [build_gamma_quadrature()], [integrate_gamma()].
#'
#' @export
gauss_laguerre_nodes <- function(M, alpha_param = 0) {
  # Input validation
  if (!.dpprior_is_plain_numeric(M) || length(M) != 1L || !is.finite(M) ||
      M != floor(M) || M < 1L) {
    .dpprior_abort_legacy_numeric(
      "M must be a positive integer", M, "M", "positive integer",
      "dpprior_control_error", scalar = TRUE, integer = TRUE
    )
  }
  if (!.dpprior_is_plain_numeric(alpha_param) || length(alpha_param) != 1L ||
      !is.finite(alpha_param) || alpha_param <= -1) {
    .dpprior_abort_legacy_numeric(
      "alpha_param must be a finite number > -1", alpha_param,
      "alpha_param", "finite scalar > -1",
      "dpprior_quadrature_parameter_error", scalar = TRUE
    )
  }

  if (M > .QUADRATURE_MAX_NODES) {
    .dpprior_abort_invalid(
      sprintf(
        "M exceeds maximum supported value for dense quadrature (%d)",
        .QUADRATURE_MAX_NODES
      ),
      c("dpprior_control_error", "dpprior_bounds_error"), "M", M,
      sprintf("<= %d", .QUADRATURE_MAX_NODES), "bounds"
    )
  }

  # Check the bound before integer coercion. Keep caller labels out of the cache.
  M <- as.integer(M)
  alpha_param <- as.numeric(alpha_param)
  cache_key <- .quadrature_cache_key(M, alpha_param)
  cached <- .quadrature_cache_get(cache_key)
  if (!is.null(cached)) {
    return(cached)
  }

  # Handle M = 1 special case
  if (M == 1L) {
    node <- alpha_param + 1
    weights_norm <- 1.0
    weight_log <- lgamma(alpha_param + 1)
    weight <- exp(weight_log)
    result <- list(
      nodes = node,
      weights = weight,
      weights_log = weight_log,
      weights_norm = weights_norm
    )
    attr(result, "quadrature_metadata") <- list(
      schema_version = 1L,
      engine = "golub-welsch-dense-eigen",
      M_selected = M,
      alpha_param = alpha_param,
      cache_key = cache_key,
      cache_hit = FALSE,
      zero_normalized_weights = 0L,
      normalized_weight_sum = 1
    )
    .quadrature_cache_set(cache_key, result)
    return(result)
  }

  # Construct tridiagonal Jacobi matrix
  # Diagonal elements: a_k = 2k + 1 + alpha for k = 0, ..., M-1
  n <- 0:(M - 1L)
  diag_elem <- 2 * n + alpha_param + 1

  # Off-diagonal elements: b_k = sqrt(k * (k + alpha)) for k = 1, ..., M-1
  k <- 1:(M - 1L)
  off_diag <- sqrt(k * (k + alpha_param))
  if (any(!is.finite(diag_elem)) || any(!is.finite(off_diag))) {
    .dpprior_abort_invalid(
      "Gauss-Laguerre recurrence produced non-finite matrix entries; alpha_param is outside the numerical domain",
      "dpprior_numerical_domain_error", "alpha_param", alpha_param,
      "finite Jacobi-matrix entries", "nonfinite_recurrence"
    )
  }

  # Build symmetric tridiagonal matrix
  J <- diag(diag_elem)
  for (i in seq_len(M - 1L)) {
    J[i, i + 1L] <- off_diag[i]
    J[i + 1L, i] <- off_diag[i]
  }

  # Eigendecomposition (symmetric matrix)
  eig <- tryCatch(
    eigen(J, symmetric = TRUE),
    error = function(error) {
      .dpprior_abort_invalid(
        sprintf(
          "Gauss-Laguerre eigendecomposition failed: %s",
          conditionMessage(error)
        ),
        "dpprior_numerical_error", "alpha_param", alpha_param,
        "stable finite eigendecomposition", "eigendecomposition"
      )
    }
  )

  # Sort by eigenvalues (nodes)
  ord <- order(eig$values)
  nodes <- eig$values[ord]
  V <- eig$vectors[, ord, drop = FALSE]

  # Normalized weights are V[1,]^2 (sum to 1 up to rounding)
  weights_norm <- V[1L, ]^2
  weights_norm_sum <- sum(weights_norm)
  if (!is.finite(weights_norm_sum) || weights_norm_sum <= 0) {
    stop("Gauss-Laguerre normalized weights are non-finite or sum to zero",
         call. = FALSE)
  }
  weights_norm <- weights_norm / weights_norm_sum

  # Log weights (allow -Inf if some weights_norm are numerically zero)
  weights_log <- lgamma(alpha_param + 1) + suppressWarnings(log(weights_norm))

  # Raw weights can overflow for large alpha_param; kept for completeness
  weights <- suppressWarnings(exp(weights_log))

  result <- list(
    nodes = nodes,
    weights = weights,
    weights_log = weights_log,
    weights_norm = weights_norm
  )
  attr(result, "quadrature_metadata") <- list(
    schema_version = 1L,
    engine = "golub-welsch-dense-eigen",
    M_selected = M,
    alpha_param = alpha_param,
    cache_key = cache_key,
    cache_hit = FALSE,
    zero_normalized_weights = sum(weights_norm == 0),
    normalized_weight_sum = sum(weights_norm)
  )
  .quadrature_cache_set(cache_key, result)
  result
}


#' Construct a quadrature rule for a Gamma distribution
#'
#' Obtain nodes and normalized weights for averaging a function of
#' the concentration parameter \eqn{\alpha}{alpha} under a Gamma prior.
#' The same rule can be used for several functions.
#'
#' @param a Positive, finite Gamma shape. The calculation requires
#'   `a - 1` to be distinguishable from -1 in floating-point arithmetic.
#' @param b Positive, finite Gamma rate. The scale is `1 / b`.
#' @param M Number of nodes, an integer from 1 to 512 (default 80).
#'
#' @details
#' For shape \eqn{a} and rate \eqn{b}, set \eqn{x = b\alpha}{x = b * alpha}.
#' The expectation then has the form
#' \deqn{E[g(\alpha)] = \frac{1}{\Gamma(a)}
#'   \int_0^\infty g(x/b)x^{a-1}e^{-x}\,dx.}{E[g(alpha)] = integral(0,Inf) g(x/b) * x^(a-1) * exp(-x) dx / Gamma(a).}
#' The generalized Laguerre rule uses exponent \eqn{a-1}. Dividing
#' each node by the rate puts it on the scale of \eqn{\alpha}{alpha}. The
#' weights are normalized on the log scale. For normalized weights
#' \eqn{\tilde w_m}{w_tilde_m} and transformed nodes \eqn{\alpha_m}{alpha_m}, use
#' \deqn{E[g(\alpha)] \approx \sum_{m=1}^M \tilde w_m g(\alpha_m).}{E[g(alpha)] is approximately sum(m=1,...,M) w_tilde_m * g(alpha_m).}
#' Accuracy depends on the function. Increasing `M` need not reduce
#' the error at every step.
#'
#' @return A list with the supplied shape `a` and rate `b`, the `M`
#'   transformed nodes `alpha_nodes` and their `weights_normalized`.
#'   The weights sum to one up to rounding. Some can be zero. An
#'   extreme rate can produce nonfinite nodes and an error.
#'
#'   The `quadrature_metadata` attribute records the order, Gamma
#'   parameterization, normalization method, and details of the
#'   original rule, including whether it was reused.
#'
#' @examples
#' q <- build_gamma_quadrature(a = 2.5, b = 1.5)
#' sum(q$weights_normalized)
#' c(mean = sum(q$weights_normalized * q$alpha_nodes), expected = 2.5 / 1.5)
#'
#' @seealso [gauss_laguerre_nodes()] for the original nodes,
#'   [integrate_gamma()] to evaluate an expectation directly.
#'
#' @export
build_gamma_quadrature <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  # Input validation
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  M <- .dpprior_validate_count(
    M, "M", minimum = 1L, maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_control_error"
  )

  # Get standard Laguerre nodes and weights with parameter a - 1
  quad <- gauss_laguerre_nodes(M, alpha_param = a - 1)

  # Transform nodes to alpha scale
  alpha_nodes <- quad$nodes / b
  if (any(!is.finite(alpha_nodes))) {
    .dpprior_abort_invalid(
      "Gamma quadrature produced non-finite transformed nodes; use less extreme a/b values",
      "dpprior_numerical_domain_error", "a/b", c(a = a, b = b),
      "finite transformed quadrature nodes", "nonfinite_transform"
    )
  }

  # Normalize weights in log-space for numerical stability. This does not
  # imply monotone convergence in M for a general integrand.
  # Raw weights include the common lgamma(a) offset. Once Gamma(a)
  # overflows, subtracting that offset loses digits (about 1e-9 in the
  # total mass at a=3e6). The eigenvector weights already omit it.
  logw <- if (a > 171) log(quad$weights_norm) else quad$weights_log
  logw_norm <- logw - logsumexp_vec(logw)
  weights_normalized <- exp(logw_norm)
  normalized_sum <- sum(weights_normalized)
  if (any(!is.finite(weights_normalized)) || !is.finite(normalized_sum) ||
      normalized_sum <= 0) {
    .dpprior_abort_invalid(
      "Gamma quadrature produced invalid normalized weights; use less extreme a values",
      "dpprior_numerical_domain_error", "a", a,
      "finite normalized quadrature weights", "nonfinite_weights"
    )
  }

  result <- list(
    a = a,
    b = b,
    alpha_nodes = alpha_nodes,
    weights_normalized = weights_normalized
  )
  node_metadata <- .quadrature_metadata(quad)
  attr(result, "quadrature_metadata") <- list(
    schema_version = 1L,
    distribution = "Gamma(shape, rate)",
    shape = a,
    rate = b,
    M_selected = M,
    M_verification = NA_integer_,
    normalization = "log-sum-exp",
    normalized_weight_sum = normalized_sum,
    node_rule = node_metadata
  )
  result
}


#' Approximate an expectation under a Gamma distribution
#'
#' Average `f(alpha)` over a Gamma distribution with shape `a` and
#' rate `b`. The quadrature weights already account for the density,
#' so supply only the function to be averaged.
#'
#' @param f A function called once at each node with one numeric
#'   argument. Each call must return one finite numeric value.
#' @param a Positive, finite Gamma shape.
#' @param b Positive, finite Gamma rate. The scale is `1 / b`.
#' @param M Number of nodes, an integer from 1 to 512 (default 80).
#'
#' @details
#' With nodes \eqn{\alpha_m}{alpha_m} and normalized weights \eqn{w_m} from
#' [build_gamma_quadrature()], the calculation approximates
#' \deqn{E[f(\alpha)] =
#'   \int_0^\infty f(\alpha)\frac{b^a}{\Gamma(a)}
#'   \alpha^{a-1}e^{-b\alpha}\,d\alpha
#'   \approx \sum_{m=1}^M w_m f(\alpha_m).}{E[f(alpha)] = integral(0,Inf) f(alpha) * b^a/Gamma(a) * alpha^(a-1) * exp(-b*alpha) d alpha, approximately sum(m=1,...,M) w_m * f(alpha_m).}
#'
#' In exact arithmetic, the rule integrates polynomials of degree at
#' most \eqn{2M-1} exactly. For other functions, comparing two orders
#' can reveal sensitivity to the choice of `M`. Their difference does
#' not bound the integration error.
#'
#' @return One number estimating the expectation in the units of `f`.
#'   The function uses the specified order and supplies no error estimate.
#'
#' @examples
#' a <- 2.5
#' b <- 1.5
#' integrate_gamma(identity, a, b)             # a / b
#' integrate_gamma(function(x) x^2, a, b)      # a * (a + 1) / b^2
#'
#' # Compare two approximations to E[log(1 + alpha)].
#' integrate_gamma(log1p, a, b, M = 40)
#' integrate_gamma(log1p, a, b, M = 80)
#'
#' @seealso [build_gamma_quadrature()] for the rule and its numerical limits.
#'
#' @export
integrate_gamma <- function(f, a, b, M = .QUAD_NODES_DEFAULT) {
  # Build quadrature
  quad <- build_gamma_quadrature(a, b, M)

  # Evaluate function at quadrature nodes
  f_vals <- .quadrature_evaluate_integrand(f, quad$alpha_nodes)

  # Stable weighted sum
  .quadrature_weighted_sum(quad$weights_normalized, f_vals)
}


#' Check a quadrature rule against known Gamma moments
#'
#' Compare the numerical mean, second moment, and variance with
#' \eqn{a/b}, \eqn{a(a+1)/b^2}, and \eqn{a/b^2}, respectively.
#' The numerical variance is the second moment minus the squared
#' mean. Agreement for these moments alone says little about the
#' accuracy for a different integrand.
#'
#' @param a Positive, finite Gamma shape.
#' @param b Positive, finite Gamma rate.
#' @param M Number of quadrature nodes, an integer from 1 to 512.
#' @param tol Absolute tolerance for each comparison (default `1e-10`).
#' @param verbose If `TRUE`, print the values and absolute errors.
#'
#' @return A single logical value, returned invisibly. All three
#'   absolute errors must be strictly less than `tol` for `TRUE`.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_quadrature(2.5, 1.5, M = 80)
#' DPprior:::verify_quadrature(0.5, 2, M = 100, verbose = TRUE)
#' }
#' @keywords internal
verify_quadrature <- function(a, b, M, tol = 1e-10, verbose = TRUE) {
  assert_positive(a, "a")
  assert_positive(b, "b")

  # Theoretical moments
  E_alpha_true <- a / b
  E_alpha_sq_true <- a * (a + 1) / b^2
  Var_alpha_true <- a / b^2

  # Computed via quadrature
  E_alpha_quad <- integrate_gamma(identity, a, b, M)
  E_alpha_sq_quad <- integrate_gamma(function(x) x^2, a, b, M)
  Var_alpha_quad <- E_alpha_sq_quad - E_alpha_quad^2

  # Errors
  err_mean <- abs(E_alpha_quad - E_alpha_true)
  err_sq <- abs(E_alpha_sq_quad - E_alpha_sq_true)
  err_var <- abs(Var_alpha_quad - Var_alpha_true)

  pass_mean <- err_mean < tol
  pass_sq <- err_sq < tol
  pass_var <- err_var < tol
  all_pass <- pass_mean && pass_sq && pass_var

  if (verbose) {
    cat(sprintf("Quadrature verification (a=%.2f, b=%.2f, M=%d):\n", a, b, M))
    cat(sprintf("  E[alpha]:   true=%.6f, quad=%.10f, error=%.2e [%s]\n",
                E_alpha_true, E_alpha_quad, err_mean,
                if (pass_mean) "PASS" else "FAIL"))
    cat(sprintf("  E[alpha^2]:  true=%.6f, quad=%.10f, error=%.2e [%s]\n",
                E_alpha_sq_true, E_alpha_sq_quad, err_sq,
                if (pass_sq) "PASS" else "FAIL"))
    cat(sprintf("  Var(alpha): true=%.6f, quad=%.10f, error=%.2e [%s]\n",
                Var_alpha_true, Var_alpha_quad, err_var,
                if (pass_var) "PASS" else "FAIL"))
    cat(sprintf("  Overall: %s\n", if (all_pass) "PASS" else "FAIL"))
  }

  invisible(all_pass)
}


#' Inspect the range of Gamma quadrature nodes and weights
#'
#' The session keeps up to 16 Laguerre rules, indexed by order and
#' exponent `a - 1`. Changing only the rate `b` allows reuse of the
#' rule. [build_gamma_quadrature()] divides its nodes by the new rate.
#'
#' @param a Positive, finite Gamma shape.
#' @param b Positive, finite Gamma rate.
#' @param M Number of quadrature nodes, an integer from 1 to 512
#'   (default 80).
#'
#' @return A list giving the node count (`n_nodes`), ranges of
#'   transformed nodes (`alpha_range`) and normalized weights
#'   (`weight_range`), and the Gamma mean (`gamma_mean`) and standard
#'   deviation (`gamma_sd`). The two values in `coverage` are distances
#'   from the mean to the extreme nodes in standard deviations.
#'   They do not measure probability mass.
#'
#' @examples
#' \dontrun{
#' DPprior:::summary_quadrature(2.5, 1.5, M = 80)
#' }
#' @keywords internal
summary_quadrature <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  quad <- build_gamma_quadrature(a, b, M)

  gamma_mean <- a / b
  gamma_sd <- sqrt(a) / b

  list(
    n_nodes = M,
    alpha_range = c(min = min(quad$alpha_nodes), max = max(quad$alpha_nodes)),
    weight_range = c(min = min(quad$weights_normalized),
                     max = max(quad$weights_normalized)),
    gamma_mean = gamma_mean,
    gamma_sd = gamma_sd,
    coverage = c(
      lower_sd = (gamma_mean - min(quad$alpha_nodes)) / gamma_sd,
      upper_sd = (max(quad$alpha_nodes) - gamma_mean) / gamma_sd
    )
  )
}


#' Compare Gamma expectations across quadrature orders
#'
#' Evaluate [integrate_gamma()] at each requested order. A small
#' change between estimates does not guarantee a small integration
#' error.
#'
#' @param f Function of one node returning one finite number.
#' @param a Positive, finite Gamma shape.
#' @param b Positive, finite Gamma rate.
#' @param M_values Integer orders from 1 to 512 in the order to compare.
#'   The default is `c(10, 20, 50, 80, 100)`.
#' @param true_value Optional known expectation for comparison.
#'
#' @return A data frame with the order `M` and its `estimate`. The
#'   signed `change` subtracts the preceding estimate. `relative_change`
#'   divides the absolute change by the absolute preceding estimate.
#'   Both are `NA` in the first row. Supplying `true_value` adds the
#'   absolute `error` and `relative_error`, which divides that error
#'   by `abs(true_value)`. A zero denominator can give `Inf` or `NaN`.
#'
#' @examples
#' \dontrun{
#' DPprior:::convergence_quadrature(identity, 2.5, 1.5,
#'                        M_values = c(10, 20, 50, 80, 100),
#'                        true_value = 2.5 / 1.5)
#' }
#' @keywords internal
convergence_quadrature <- function(f, a, b, M_values = c(10, 20, 50, 80, 100),
                                   true_value = NULL) {
  estimates <- sapply(M_values, function(M) integrate_gamma(f, a, b, M))

  result <- data.frame(
    M = M_values,
    estimate = estimates,
    change = c(NA, diff(estimates)),
    relative_change = c(NA, abs(diff(estimates)) / abs(estimates[-length(estimates)]))
  )

  if (!is.null(true_value)) {
    result$error <- abs(estimates - true_value)
    result$relative_error <- result$error / abs(true_value)
  }

  result
}


#' Check a Gamma expectation at a higher quadrature order
#'
#' Compare two Gauss-Laguerre approximations to the same expectation.
#' This checks sensitivity to the order within one quadrature method.
#'
#' @param f Function of one node returning one finite number.
#' @param a,b Positive, finite Gamma shape and rate.
#' @param M Initial order (default 80). Integers from 1 to 512 are
#'   accepted as orders, but checking requires `M <= 256`.
#' @param M_verify Second order, at least `max(2 * M, M + 40)` and
#'   at most 512. The default `NULL` uses the minimum. For `M > 256`, the error
#'   `dpprior_quadrature_verification_error` occurs even with an explicit order.
#' @param abs_tol,rel_tol Nonnegative finite absolute and relative
#'   tolerances, by default `1e-12` and `1e-10`.
#'
#' @return A list with estimates `selected` and `verification`, their
#'   `abs_difference`, and the `tolerance`, calculated as
#'   `abs_tol + rel_tol * max(abs(selected), abs(verification))`.
#'   When both estimates and their difference are finite and the
#'   difference is at most the tolerance, `passed` is true and `status`
#'   is `"converged"`. A nonfinite estimate gives `"failed"`. Other
#'   discrepancies give `"approximate"`. The `metadata` list records
#'   both orders, the required minimum, and details of both rules.
#'
#' @keywords internal
.verify_gamma_quadrature_order <- function(
    f, a, b, M = .QUAD_NODES_DEFAULT,
    M_verify = NULL,
    abs_tol = 1e-12, rel_tol = 1e-10) {
  if (!is.function(f)) {
    .dpprior_abort_invalid(
      "f must be a function",
      "dpprior_integrand_error", "f", f, "function", "type"
    )
  }
  M <- .dpprior_validate_count(
    M, "M", minimum = 1L, maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_control_error"
  )
  orders <- .dp_verify_orders(M, M_verify)
  M_verification_required <- orders$required
  verification_available <- orders$available
  if (!verification_available) {
    .dpprior_abort_invalid(
      sprintf(
        paste(
          "quadrature verification is unavailable for M=%d:",
          "required M_verify=%d exceeds the supported ceiling (%d)"
        ),
        M, M_verification_required, .QUADRATURE_MAX_NODES
      ),
      c("dpprior_quadrature_verification_error", "dpprior_bounds_error"),
      "M_verify", M_verification_required,
      sprintf("required order <= %d", .QUADRATURE_MAX_NODES),
      "verification_unavailable"
    )
  }
  if (is.null(M_verify)) {
    M_verify <- M_verification_required
  }
  M_verify <- .dpprior_validate_count(
    M_verify, "M_verify", minimum = 1L,
    maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_quadrature_verification_error"
  )
  if (M_verify < M_verification_required) {
    .dpprior_abort_invalid(
      sprintf(
        "M_verify must be at least %d for selected order M=%d",
        M_verification_required, M
      ),
      c("dpprior_quadrature_verification_error", "dpprior_bounds_error"),
      "M_verify", M_verify,
      sprintf(
        "integer in [%d, %d]",
        M_verification_required, .QUADRATURE_MAX_NODES
      ),
      "insufficient_verification_order"
    )
  }
  abs_tol <- .dpprior_validate_scalar(
    abs_tol, "abs_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )
  rel_tol <- .dpprior_validate_scalar(
    rel_tol, "rel_tol", lower = 0,
    .subclass = "dpprior_control_error"
  )

  selected_quad <- build_gamma_quadrature(a, b, M)
  verification_quad <- build_gamma_quadrature(a, b, M_verify)
  selected_values <- .quadrature_evaluate_integrand(
    f, selected_quad$alpha_nodes
  )
  verification_values <- .quadrature_evaluate_integrand(
    f, verification_quad$alpha_nodes
  )
  selected <- .quadrature_weighted_sum(
    selected_quad$weights_normalized, selected_values,
    fail_on_nonfinite = FALSE
  )
  verification <- .quadrature_weighted_sum(
    verification_quad$weights_normalized, verification_values,
    fail_on_nonfinite = FALSE
  )
  abs_difference <- abs(selected - verification)
  tolerance <- abs_tol + rel_tol * max(abs(selected), abs(verification))
  estimates_finite <- is.finite(selected) && is.finite(verification)
  passed <- estimates_finite &&
    is.finite(abs_difference) && abs_difference <= tolerance

  list(
    status = if (!estimates_finite) {
      "failed"
    } else if (passed) {
      "converged"
    } else {
      "approximate"
    },
    passed = passed,
    selected = selected,
    verification = verification,
    abs_difference = abs_difference,
    tolerance = tolerance,
    metadata = list(
      schema_version = 1L,
      M_selected = as.integer(M),
      M_verification = as.integer(M_verify),
      M_verification_required = M_verification_required,
      verification_available = verification_available,
      selected = .quadrature_metadata(selected_quad),
      verification = .quadrature_metadata(verification_quad)
    )
  )
}

# Record the requested order separately from an order that is actually usable.
# Public entry points validate counts and may have different typed errors.
.dp_verify_orders <- function(M, M_verify = NULL) {
  selected <- as.integer(M)
  required <- .quadrature_verification_required_order(selected)
  available <- required <= .QUADRATURE_MAX_NODES
  requested <- !is.null(M_verify)
  valid <- requested && available && is.numeric(M_verify) &&
    length(M_verify) == 1L && is.null(dim(M_verify)) && is.finite(M_verify) &&
    M_verify == floor(M_verify) && M_verify >= required &&
    M_verify <= .QUADRATURE_MAX_NODES
  reason <- if (!available) "verification_unavailable" else if (!requested) {
    "fixed_order_unverified"
  } else if (!valid) "insufficient_verification_order" else "verification_requested"
  list(selected = selected, required = required, used = if (valid) as.integer(M_verify) else NA_integer_,
       available = available, requested = requested, reason = reason,
       ceiling = as.integer(.QUADRATURE_MAX_NODES))
}

# Compare scalar components with their own tolerances. For a reference error u,
# d + u must fit in T, and the reference must resolve at least one tenth of T.
.dp_verify_numeric <- function(x, ref, u, abs_tol = 1e-10, rel_tol = 1e-8) {
  if (!is.numeric(x) || !is.numeric(ref) || !is.numeric(u) || !length(x) ||
      length(x) != length(ref) || length(x) != length(u) ||
      any(!is.finite(c(x, ref, u))) || any(u < 0) ||
      length(abs_tol) != 1L || length(rel_tol) != 1L ||
      any(!is.finite(c(abs_tol, rel_tol))) || abs_tol < 0 || rel_tol < 0) return(FALSE)
  tol <- abs_tol + rel_tol * pmax(abs(x), abs(ref))
  delta <- abs(x - ref)
  all(is.finite(tol) & u <= tol / 10 & delta <= tol & u <= tol - delta)
}
