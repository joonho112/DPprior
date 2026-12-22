# W_SB and rho share a mean, but not a second moment.  The independent
# calculation integrates the Gamma Laplace transform L(t), not the Gamma
# density or the Laguerre nodes.  Work on s = log(t), even when 1/b overflows.
.dp_weight_log_laplace <- function(s, a, log_b) {
  z <- s - log_b
  left <- z < -37
  out <- numeric(length(z))
  out[left] <- -exp(log(a) + z[left])
  z <- z[!left]
  out[!left] <- -a * (pmax(z, 0) + log1p(exp(-abs(z))))
  out
}

.dp_weight_log_bound <- function(a, b, thresholds) {
  # 1/(1+alpha) >= exp(-alpha) and E[W] >= t * Pr(W > t).
  log_l <- .dp_weight_log_laplace(c(0, log(-log1p(-thresholds))), a, log(b))
  max(log_l + c(0, log(thresholds)))
}

.dp_weight_laplace <- function(a, b) {
  lb <- log(b)
  # Expand the left end to cover the transition at t ~ b/max(1,a).
  lo <- floor(min(0, lb - log(max(1, a)))) - 44
  hi <- 5
  n <- as.integer(10 * (hi - lo))
  stopifnot(n + 1L <= 65536L)
  s <- seq(lo, hi, length.out = n + 1L)
  t <- exp(s)
  u <- exp(-t)
  log_l <- .dp_weight_log_laplace(s, a, lb)
  w <- exp(s - t)
  w[c(1L, n + 1L)] <- w[c(1L, n + 1L)] / 2
  # For small alpha evaluate E[(1-X)^2] - E[1-X]^2, using 1-L directly.
  # Otherwise integrate E[X^2].  With F_j = integral exp(-jt)*L(t) dt,
  # these second moments are 2(F1-F2) and 2.5 F1-4 F2+1.5 F3, respectively.
  m <- w * exp(log_l)
  complement <- sum(m) / 10 > 0.5
  if (complement) {
    m <- w * (-expm1(log_l))
    w2 <- m * (2 * u)
    r2 <- m * (-0.5 + u * (4 - 1.5 * u))
  } else {
    d <- -expm1(-t)
    w2 <- m * (2 * d)
    r2 <- m * d * (1 + 1.5 * d)
  }
  integral <- function(x) c(sum(x[seq.int(1L, n + 1L, 2L)]) / 5, sum(x) / 10)
  x <- integral(m)
  y <- integral(w2)
  z <- integral(r2)
  mu <- if (complement) 1 - x[2L] else x[2L]
  value <- c(mean = mu, var_w = y[2L] - x[2L]^2, var_rho = z[2L] - x[2L]^2)

  # |kernel| <= 2.5. Bounds apply before subtracting the squared mean.
  # Grid convergence and floating point errors are estimates, not bounds.
  tail <- 2.5 * (exp(lo) + exp(-exp(hi)))
  rounding <- 32 * .Machine$double.eps * (1 + abs(lb) + abs(log(a))) *
    c(max(mu, x[2L]), y[2L], sum(abs(r2)) / 10)
  grid <- 4 * abs(c(diff(x), diff(y), diff(z)))
  err <- tail + grid + rounding
  err[2:3] <- err[2:3] + (2 * x[2L] + err[1L]) * err[1L]
  names(err) <- names(value)
  list(engine = "log_laplace", value = value, error = err, range = c(lo, hi),
       nodes = c(n %/% 2L + 1L, n + 1L), complement = complement,
       tail_error = tail, grid_error = grid, rounding_error = rounding)
}

.dp_weight_gl <- function(a, b, M) {
  tryCatch({
    q <- build_gamma_quadrature(a, b, M)
    w <- q$weights_normalized
    alpha <- q$alpha_nodes
    p <- 1 / (1 + alpha)
    mu <- .quadrature_weighted_sum(w, p)
    # Center on the smaller side so a mean near 1 does not erase variation.
    h <- if (mu > 0.5) alpha / (1 + alpha) else p
    center <- if (mu > 0.5) .quadrature_weighted_sum(w, h) else mu
    between <- .quadrature_weighted_sum(w, (h - center)^2)
    within <- (alpha / (1 + alpha)) * p / (2 + alpha)
    value <- c(mean = mu, var_w = between + .quadrature_weighted_sum(w, within),
               var_rho = between + .quadrature_weighted_sum(w, within * (2 / (3 + alpha))))
    list(order = M, value = value, min_alpha = min(alpha), coverage_risk = min(alpha) > 0.1)
  }, error = function(e) list(order = M, error = conditionMessage(e),
                              value = c(mean = NA_real_, var_w = NA_real_, var_rho = NA_real_)))
}

.dp_weight_in_bounds <- function(value, lower) {
  mu <- value[["mean"]]
  all(is.finite(value)) && all(value > 0) && mu <= 1 &&
    log(mu) >= lower - 64 * .Machine$double.eps * max(1, abs(lower)) &&
    all(value[-1L] <= mu * (1 - mu + 64 * .Machine$double.eps))
}

.dp_weight_compare <- function(x, ref, err, abs_tol, rel_tol) {
  delta <- abs(x - ref)
  scale <- pmax(abs(x), abs(ref))
  tol <- pmin(abs_tol + rel_tol * scale, 1e-10)
  # A tiny absolute tolerance alone cannot distinguish a tiny mean from zero.
  # Guard against large relative discrepancies even below the absolute floor.
  pass <- is.finite(delta) & is.finite(tol) & is.finite(err) & err >= 0 &
    err <= tol / 10 & delta <= tol & err <= tol - delta & delta <= 1e-7 * scale
  list(difference = delta, tolerance = tol, uncertainty = err, passed = pass)
}

# An incomplete computation is not evidence. In particular, all(logical(0))
# must never turn missing uncertainty estimates into an approval.
.dp_weight_evidence_ok <- function(x, engine) {
  keys <- c("mean", "var_w", "var_rho")
  fields <- c("engine", "value", "error", "range", "nodes", "tail_error",
              "grid_error", "rounding_error")
  if (engine != "log_laplace") {
    fields <- c(fields, "ok", "panels", "normalization", "omitted_mass", "tail_correction_error")
  }
  finite <- function(z, n) {
    is.numeric(z) && is.null(dim(z)) && length(z) == n && all(is.finite(z))
  }
  if (!is.list(x) || anyDuplicated(names(x)) || !all(fields %in% names(x)) ||
      !identical(x$engine, engine) ||
      !identical(names(x$value), keys) || !identical(names(x$error), keys) ||
      !finite(x$value, 3L) || !finite(x$error, 3L) || any(x$error <= 0) ||
      !finite(x$grid_error, 3L) || any(x$grid_error < 0) ||
      !finite(x$rounding_error, 3L) || any(x$rounding_error < 0) ||
      !finite(x$range, 2L) || x$range[1] >= x$range[2] ||
      !length(x$nodes) %in% 2:3 || !finite(x$nodes, length(x$nodes)) ||
      any(x$nodes < 1 | x$nodes > 65536L | x$nodes != floor(x$nodes))) {
    return(FALSE)
  }
  if (engine == "log_laplace") {
    return(finite(x$tail_error, 1L) && x$tail_error > 0 &&
           all(x$error >= x$tail_error + x$grid_error + x$rounding_error))
  }
  isTRUE(x$ok) && finite(x$panels, 1L) && x$panels >= 1 && x$panels <= 4096L &&
    x$panels == floor(x$panels) &&
    finite(x$normalization, 1L) && abs(x$normalization - 1) <= 1e-11 &&
    finite(x$omitted_mass, 1L) && x$omitted_mass >= 0 &&
    finite(x$tail_correction_error, 1L) && x$tail_correction_error >= 0 &&
    finite(x$tail_error, 3L) && all(x$tail_error >= 0) &&
    all(x$error >= x$grid_error + x$tail_error + x$rounding_error)
}

# The public scalar functions are also used for individual fixed orders
# (including 320 and 512) by refinements in callers. Their contract is one
# order plus an independent calculation. A requested order pair is stricter.
.dp_weight_moments <- function(
    a, b, M, M_verify = NULL, components = "mean", abs_tol = 1e-10,
    rel_tol = 1e-8, thresholds = c(.3, .5, .7, .9), require_order = FALSE) {
  a <- unname(.dpprior_validate_scalar(a, "a", lower = 0, lower_open = TRUE,
                                       .subclass = "dpprior_gamma_parameter_error"))
  b <- unname(.dpprior_validate_scalar(b, "b", lower = 0, lower_open = TRUE,
                                       .subclass = "dpprior_gamma_parameter_error"))
  M <- .dpprior_validate_count(M, "M", minimum = 1L, maximum = .QUADRATURE_MAX_NODES,
                               .subclass = "dpprior_control_error")
  components <- unique(c("mean", components))
  orders <- .dp_verify_orders(M, M_verify)
  paired <- !is.na(orders$used)
  eligible <- paired || (!require_order && !orders$requested)
  lower <- .dp_weight_log_bound(a, b, thresholds)
  gl <- .dp_weight_gl(a, b, M)
  high <- if (paired) .dp_weight_gl(a, b, orders$used)
  lap <- tryCatch(.dp_weight_laplace(a, b),
                  error = function(e) list(reason = conditionMessage(e)))
  lap_ok <- .dp_weight_evidence_ok(lap, "log_laplace")
  x <- gl$value[components]
  y <- if (paired) high$value[components] else x
  ref <- if (lap_ok) lap$value[components] else x * NA_real_
  u <- if (lap_ok) lap$error[components] else x * NA_real_
  compare <- function(left, right, error) {
    .dp_weight_compare(left, right, error, abs_tol, rel_tol)
  }
  bounds <- .dp_weight_in_bounds(x, lower) && .dp_weight_in_bounds(y, lower)
  lap_ok <- lap_ok && .dp_weight_in_bounds(ref, lower)
  order_test <- if (paired) compare(x, y, 0)
  gl_test <- compare(x, ref, u)
  high_test <- if (paired) compare(y, ref, u)
  reason <- if (!eligible) orders$reason else if (!bounds) {
    "laguerre_domain_or_bound"
  } else if (!lap_ok) {
    "unresolved_laplace"
  } else if (paired && !all(order_test$passed)) {
    "laguerre_disagreement"
  } else if (!all(gl_test$passed) || (paired && !all(high_test$passed))) {
    "independent_disagreement"
  } else "verified"
  verified <- reason == "verified"
  fallback <- FALSE
  method <- "generalized_gauss_laguerre"
  check <- if (paired) y else ref
  test <- if (paired) order_test else gl_test
  independent <- alt_test <- NULL
  if (!verified && eligible && lap_ok) {
    # A rejected Laguerre value cannot validate its replacement. Integrate
    # centered conditional moments on log(alpha), without Laplace nodes.
    independent <- tryCatch(
      .dp_integrate_gamma(2L, a, b, what = "weights", engine = "legendre"),
      error = function(e) list(ok = FALSE, reason = conditionMessage(e))
    )
    if (.dp_weight_evidence_ok(independent, "legendre")) {
      alternative <- independent$value[components]
      v <- independent$error[components]
      alt_test <- compare(ref, alternative, u + v)
      if (.dp_weight_in_bounds(alternative, lower) && all(alt_test$passed)) {
        x <- ref
        check <- alternative
        test <- alt_test
        verified <- fallback <- TRUE
        method <- "log_laplace"
      }
    }
  }
  orders$attempted <- orders$used
  if (paired && !is.null(high$error)) orders$used <- NA_integer_
  evidence <- list(
    orders = orders, require_order = require_order, components = components,
    abs_tol = abs_tol, rel_tol = rel_tol, log_lower_bound = lower,
    selected = gl, refinement = high,
    order_test = order_test, laguerre_reason = reason,
    laplace = lap, selected_test = gl_test, refinement_test = high_test,
    fallback_verifier = independent, fallback_test = alt_test,
    verified = verified, method = method
  )
  if (!paired && require_order) {
    check[] <- NA_real_
    test$difference[] <- test$tolerance[] <- NA_real_
  }
  audit <- lapply(seq_along(x), function(i) {
    list(selected = x[[i]], verification = check[[i]],
         difference = test$difference[[i]], tolerance = test$tolerance[[i]],
         passed = verified && isTRUE(test$passed[[i]]))
  })
  names(audit) <- components
  list(value = x, audit = audit, verified = verified, method = method,
       is_fallback = fallback, evidence = evidence)
}

.dp_weight_scalar <- function(a, b, M, component) {
  result <- .dp_weight_moments(a, b, M, components = component)
  .dp_weight_require(result)
  result$value[[component]]
}

.dp_weight_require <- function(result) {
  if (!result$verified) {
    stop(.dpprior_new_condition(
      "Unable to verify the requested Gamma-mixed weight moment independently",
      classes = c("dpprior_weight_verification_error", "dpprior_numerical_error",
                  "dpprior_error", "error"),
      result = result, code = "unresolved_weight_moment"
    ))
  }
  invisible(result)
}
