# The product for K=1 dominates exp(-alpha H), H=sum(1/i).
# Its Gamma expectation is (1+H/b)^(-a). Avoid overflow at small rates.
.dp_log_first_bound <- function(J, a, b) {
  if (J == 1L) return(0)
  H <- sum(1 / seq_len(J - 1L))
  if (b >= 1e6) return(-a * log1p(H / b))
  x <- log(H) - log(b)
  if (x < -36) return(-exp(log(a) + x))
  -a * (max(x, 0) + log1p(exp(-abs(x))))
}

.dp_check_count_limits <- function(J, log_bound, log_p1, mean, variance,
                                   deficit = J - mean) {
  if (any(!is.finite(c(mean, variance, deficit, log_p1, log_bound)))) {
    return("nonfinite_bound_evidence")
  }
  if (log_p1 > 0 || mean < 1 || mean > J || deficit < 0 || variance < 0)
    return("outside_support")
  if (J == 1L) return(if (variance == 0 && log_p1 == 0) "ok" else "outside_support")
  slack <- 64 * .Machine$double.eps
  if (log_p1 < log_bound - slack * max(1, abs(log_bound)) ||
      (exp(log_bound) > 0 && exp(log_p1) == 0))
    return("first_mass_lower_bound")
  if (log_p1 < log_bound) return("first_mass_uncertain")
  lower <- (J - 1) * exp(log_bound)
  if (deficit < lower - slack * max(deficit, lower))
    return("mean_upper_bound")
  # The deficit is computed directly when mean is close to J.
  upper <- (mean - 1) * deficit
  # E[J-K] is available directly even when E[K] rounds to J. Do not
  # hide a relative support violation behind a tolerance of order J^2.
  if (variance > upper + slack * (upper + abs(mean) * deficit))
    return("variance_upper_bound")
  "ok"
}

# This scalar diagnostic does not allocate a Stirling table or compute a full PMF.
.dp_gl_check <- function(J, a, b, M, quad = NULL) {
  if (is.null(quad)) quad <- build_gamma_quadrature(a, b, M)
  alpha <- quad$alpha_nodes
  w <- quad$weights_normalized
  log_bound <- .dp_log_first_bound(J, a, b)
  if (J == 1L) return(list(ok = TRUE, value = c(mean = 1, variance = 0, P1 = 1),
                          log_p1 = 0, log_bound = 0, reason = "ok", deficit = 0,
                          stress = FALSE, within_alpha = 0, between_alpha = 0))
  r <- seq_len(J - 1L)
  # Arithmetic in both tails uses the small probability directly. Avoid
  # evaluating log1p(alpha/i) by dividing i by tiny values of alpha.
  z <- outer(alpha, r, "/")
  cond <- rowSums(z / (1 + z))
  loss <- rowSums(1 / (1 + z))
  cond_var <- rowSums((z / (1 + z)) / (1 + z))
  conditional <- -rowSums(log1p(z))
  lost <- sum(w * (-expm1(conditional))) / sum(w)
  log_p1 <- if (lost < .5) log1p(-lost) else logsumexp_vec(log(w) + conditional)
  excess <- sum(w * cond)
  deficit <- sum(w * loss)
  left <- excess <= deficit
  mean <- if (left) 1 + excess else J - deficit
  within <- sum(w * cond_var)
  between <- sum(w * if (left) (cond - excess)^2 else (loss - deficit)^2)
  variance <- within + between
  reason <- .dp_check_count_limits(J, log_bound, log_p1, mean, variance, deficit)
  list(ok = identical(reason, "ok"), reason = reason,
       value = c(mean = mean, variance = variance, P1 = exp(log_p1)),
       log_bound = log_bound, log_p1 = log_p1, deficit = deficit, stress = min(alpha) > .1,
       within_alpha = within, between_alpha = between)
}

# The comparison is meaningful only for the specified kernel, with complete
# finite evidence for the order refinements, both tails and the requested J.
.dp_count_reference_ok <- function(x, engine, J, a, b) {
  finite <- function(z, n = 1L) is.numeric(z) && is.null(dim(z)) && length(z) == n && all(is.finite(z))
  keys <- c("mean", "variance", "P1")
  required <- c("ok", "engine", "inputs", "raw_moment_tail_bounds", "value", "error", "log_p1", "deficit",
                "normalization", "nodes", "panels", "range",
                "omitted_mass", "tail_correction_error", "tail_error",
                "within_alpha", "between_alpha", "rounding_error", "grid_error")
  if (!is.list(x) || anyDuplicated(names(x)) || !all(required %in% names(x)) ||
      !isTRUE(x$ok) || !identical(x$engine, engine) ||
      !identical(x$inputs, c(J = as.numeric(J), a = as.numeric(a), b = as.numeric(b))) ||
      !finite(x$raw_moment_tail_bounds, 2L) ||
      !identical(names(x$value), keys) || !identical(names(x$error), keys) ||
      !finite(x$value, 3L) || !finite(x$error, 3L) || any(x$error <= 0) ||
      !finite(x$log_p1) || !finite(x$deficit) || !finite(x$normalization) ||
      abs(x$normalization - 1) > 1e-11 ||
      !length(x$nodes) %in% 2:3 || !finite(x$nodes, length(x$nodes)) ||
      any(x$nodes < 1 | x$nodes > 65536 | x$nodes != floor(x$nodes)) ||
      any(diff(x$nodes) <= 0) ||
      !finite(x$panels) || x$panels < 1 || x$panels > 4096 || x$panels != floor(x$panels) ||
      !finite(x$range, 2L) || x$range[1L] >= x$range[2L] ||
      !finite(x$omitted_mass) || x$omitted_mass < 0 ||
      !finite(x$tail_correction_error) || x$tail_correction_error < 0 ||
      !finite(x$within_alpha) || !finite(x$between_alpha) ||
      x$within_alpha < 0 || x$between_alpha < 0 ||
      !finite(x$tail_error, 3L) || !finite(x$rounding_error, 3L) ||
      !finite(x$grid_error, 3L)) return(FALSE)
  if (!.dp_component_evidence_ok(x, J)) return(FALSE)
  if (.dp_needs_first_enclosure(J, a, b)) {
    proof <- x[["first_mass_enclosure", exact = TRUE]]
    pmf <- x[["log_pmf", exact = TRUE]]
    if (!is.list(proof) || !finite(proof[["direct"]]) ||
        !(if (is.null(pmf)) is.null(proof[["pmf"]]) else
          finite(proof[["pmf"]]) && length(pmf) == J+1L && identical(pmf[[2L]], x$log_p1)))
      return(FALSE)
    replay <- tryCatch(.dp_near_first_mass(J, a, b, proof[["direct"]], proof[["pmf"]]),
                       error = function(e) NULL)
    if (!.dp_same_record(proof, replay) || !identical(proof$estimate, x$log_p1)) return(FALSE)
  } else if ("first_mass_enclosure" %in% names(x)) return(FALSE)
  if (!.dp_log_evidence_ok(x, if (is.null(x[["log_pmf"]])) 1L else J)) return(FALSE)
  delta <- x$omitted_mass + x$tail_correction_error
  all(x$raw_moment_tail_bounds >= c(J, J^2) * x$omitted_mass) &&
    all(x$tail_error >= c(J, 3 * J^2 + J^2 * delta, 1) * delta) &&
    all(x$rounding_error >= (48 * .Machine$double.eps + abs(x$normalization - 1)) *
          pmax(1, abs(x$value))) &&
    all(x$grid_error >= 0) && all(x$rounding_error > 0) &&
    all(x$error >= x$grid_error + x$tail_error + x$rounding_error) &&
    .dp_same_numbers(x$value[["P1"]], exp(x$log_p1)) &&
    x$value[["variance"]] == x$within_alpha + x$between_alpha
}


# Linear-scale agreement is uninformative after underflow. The two
# endpoints control the tails of all tilted integrands in the PMF.
.dp_log_evidence_ok <- function(x, n) {
  fields <- c("log_error", "log_tail_error", "log_rounding_error", "log_grid_error")
  valid <- function(z, size) is.numeric(z) && is.null(dim(z)) &&
    length(z) == size && all(is.finite(z) & z >= 0)
  if (!all(c(fields, "log_p1_error", "tail_certificate") %in% names(x)) ||
      !all(vapply(x[fields], valid, logical(1), size = n)) ||
      !valid(x$log_p1_error, 1L)) return(FALSE)
  cert <- x$tail_certificate
  limits <- c("lower", "upper", "correction")
  is.list(cert) && !anyDuplicated(names(cert)) &&
    identical(cert[["method", exact = TRUE]], "tilted_log_alpha") &&
    all(limits %in% names(cert)) && all(vapply(cert[limits], valid, logical(1), size = 1L)) &&
    isTRUE(cert$lower + cert$upper == x$omitted_mass) &&
    isTRUE(cert$correction == x$tail_correction_error) &&
    x$omitted_mass + cert$correction < 1 &&
    all(x$log_tail_error >= -2 * log1p(-(x$omitted_mass + cert$correction))) &&
    all(x$log_rounding_error > 0) &&
    all(x$log_error > 0 & x$log_error <= 1e-8) &&
    all(x$log_error >= (1 - 8 * .Machine$double.eps) *
          (x$log_tail_error + x$log_rounding_error + x$log_grid_error)) &&
    x$log_p1_error >= x$log_error[[1L]] && x$log_p1_error <= 1e-8
}

.dp_log_agree <- function(x, y, u, at, rt) {
  if (!.dp_verify_numeric(x, y, u, at, rt)) return(FALSE)
  # Relative tolerance on a very negative log must not permit a
  # materially different likelihood.
  all(u <= 1e-7 & abs(x - y) <= 1e-6 - u)
}

.dp_small_variance_ok <- function(x, y) {
  isTRUE(is.finite(x) && is.finite(y) && x >= 0 && y >= 0 &&
           abs(x - y) <= 1e-7 * max(x, y))
}

.dp_needs_first_enclosure <- function(J, a, b) {
  J > 1L && b >= 1e10 && .dp_log_first_bound(J, a, b) >= -1e-7
}

# If the true gap between log P1 and log B is below quadrature resolution,
# use an independent analytic interval. With S a sum of independent Exp(i)
# variables, P1 = E exp(-alpha S) and B = E exp(-alpha E[S]).
# Convexity and the Taylor polynomials of degrees 2 and 3 imply
# D - E[alpha^3] E[S^3]/6 <= P1-B <= D, D=E[alpha^2] Var(S)/2.
# Retain unmodified integrals and reject disagreement before using the bound.
.dp_near_first_mass <- function(J, a, b, direct, pmf = NULL) {
  if (!.dp_needs_first_enclosure(J, a, b)) return(NULL)
  lower <- .dp_log_first_bound(J, a, b)
  if (!is.finite(lower) || lower >= 0) stop("unrepresentable log first mass")
  h <- 1 / seq_len(J - 1L)
  H <- sum(h)
  H2 <- sum(h*h)
  second <- (a / b) * ((a + 1) / b)
  gap <- log1p(.5 * H2 * second * exp(-lower))
  width <- second * ((a + 2) / b) * (H^3 + 3 * H * H2 + 2 * sum(h^3)) *
    exp(-lower) / 6
  if (width > 1e-13 * abs(lower)) stop("unresolved first-mass interval")
  estimate <- lower + gap
  eps <- .Machine$double.eps
  tiny <- .Machine$double.xmin * eps
  rounding <- 16 * eps * abs(lower) + 4 * tiny
  original <- c(direct, pmf)
  discrepancy <- max(abs(original - estimate))
  if (!is.finite(discrepancy) || any(original >= 0) || estimate >= 0 ||
      discrepancy > 64 * eps * (1 + J + abs(log(a)) + abs(log(b))) * abs(lower) + 8 * tiny)
    stop("unresolved first-mass complement")
  list(log_lower = lower, estimate = estimate, width = width, rounding = rounding,
       direct = direct, pmf = pmf, discrepancy = discrepancy)
}

.dp_component_evidence_ok <- function(x, J) {
  fields <- c("component_grid_error", "component_rounding_error",
              "component_tail_error", "component_error")
  keys <- c("within_alpha", "between_alpha")
  if (!all(fields %in% names(x)) || !all(vapply(x[fields], function(z)
    is.numeric(z) && identical(names(z), keys) && is.null(dim(z)) &&
      all(is.finite(z) & z >= 0), logical(1)))) return(FALSE)
  if (J == 1L) return(all(x$component_error == 0) && all(unlist(x[fields]) == 0))
  all(x$component_rounding_error > 0 & x$component_tail_error > 0) &&
    all(x$component_error >= x$component_grid_error + x$component_rounding_error +
        x$component_tail_error)
}

.dp_component_agreement <- function(x, ref, at, rt) {
  components <- function(r) c(r[["within_alpha"]], r[["between_alpha"]])
  lhs <- components(x)
  rhs <- components(ref)
  extra <- x[["component_error", exact = TRUE]]
  u <- ref$component_error + if (is.null(extra)) 0 else extra
  length(lhs) == 2L && length(rhs) == 2L &&
    .dp_verify_numeric(lhs, rhs, u, at, rt) &&
    all(abs(lhs - rhs) <= 1e-7 * pmax(lhs, rhs))
}

.dp_first_log_close <- function(x, y) {
  if (min(x, y) < -1e-6) return(TRUE)
  if (x == 0 || y == 0) return(x == y)
  abs(x-y) <= max(1e-10 * max(abs(x), abs(y)),
                  8 * .Machine$double.xmin * .Machine$double.eps)
}
