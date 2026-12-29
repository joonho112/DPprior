# A bounded profile search for Gamma mixtures. The Laplace grid below is
# used ONLY to find a candidate. It is never used to certify that candidate.
#
# With n = J-1 and p_i = alpha/(alpha+i), E[p_i] is the integral of
# i exp(-it) (1-L(t)) dt, where L is the Gamma Laplace transform. For i < j,
# p_i p_j = (j p_j - i p_i)/(j-i), so the second factorial moment of K-1
# is a linear combination of the same integrals. For means near J use J-K
# instead, with success probabilities 1-p_i, to reduce cancellation.
.dp_profile_grid <- function(J, mu_K) {
  i <- seq_len(J - 1L)
  h <- c(0, cumsum(1 / i))
  coefficient <- i * (h[i] - rev(h[i]))
  deficit <- (J - mu_K) < (mu_K - 1)
  if (deficit) coefficient <- J - 2 - coefficient
  s <- seq(-59, 5, by = 1 / 8)
  z <- outer(exp(s), i)
  kernel <- (z * exp(-z)) / 8
  kernel[c(1L, length(s)), ] <- kernel[c(1L, length(s)), ] / 2
  list(s = s, first = rowSums(kernel), second = drop(kernel %*% (2 * coefficient)),
       deficit = deficit, target = if (deficit) J - mu_K else mu_K - 1)
}

.dp_profile_rate <- function(grid, log_shape) {
  a <- exp(log_shape)
  calls <- 0L
  # Search over representable positive rates, including subnormals. The
  # mean for any fixed a is strictly decreasing in b. Work entirely in logs
  # until the solver returns, then evaluate the representable rate itself.
  endpoints <- log(c(.Machine$double.xmin * .Machine$double.eps, .Machine$double.xmax))
  factor <- function(log_rate) {
    l <- .dp_weight_log_laplace(grid$s, a, log_rate)
    if (grid$deficit) exp(l) else -expm1(l)
  }
  residual <- function(log_rate) {
    if (calls >= 99L) stop("rate_iteration_limit")
    calls <<- calls + 1L
    sum(grid$first * factor(log_rate)) - grid$target
  }
  solve <- function() {
    f_lo <- residual(endpoints[1L])
    f_hi <- residual(endpoints[2L])
    if (!is.finite(f_lo) || !is.finite(f_hi)) stop("nonfinite_rate_residual")
    if (sign(f_lo) * sign(f_hi) > 0) stop("rate_not_bracketed")
    root <- stats::uniroot(
      residual, endpoints, f.lower = f_lo, f.upper = f_hi, tol = 1e-13,
      maxiter = 96L, check.conv = TRUE
    )
    b <- exp(root$root)
    if (!is.finite(b) || b <= 0) stop("rate_not_representable")
    calls <<- calls + 1L
    f <- factor(log(b))
    first <- sum(grid$first * f)
    second <- sum(grid$second * f)
    delta <- (first - grid$target) * if (grid$deficit) -1 else 1
    variance <- second + first * (1 - first)
    if (!is.finite(delta) || !is.finite(variance)) stop("nonfinite_profile")
    list(ok = TRUE, b = b, mean_residual = delta, variance = variance,
         iterations = root$iter, evaluations = calls)
  }
  tryCatch(solve(), error = function(e) list(
    ok = FALSE, reason = conditionMessage(e), evaluations = calls
  ))
}

# Target checks and quadrature stability are separate. Every accepted
# candidate must pass both log-Gamma engines and the requested strict path.
.dp_profile_verify <- function(J, a, b, target, tolerance, M, M_verify,
                               verification_abs_tol, verification_rel_tol) {
  reference <- function(engine) {
    tryCatch(.dp_integrate_gamma(J, a, b, engine = engine),
             error = function(e) list(ok = FALSE, reason = conditionMessage(e)))
  }
  leg <- reference("legendre")
  cheb <- reference("chebyshev")
  refs <- list(legendre = leg, chebyshev = cheb)
  moments <- NULL
  residuals <- NULL
  result <- function(reason, detail = NULL) {
    list(ok = identical(reason, "verified"), reason = reason, detail = detail,
         moments = moments, references = refs, residuals = residuals)
  }
  for (engine in names(refs)) {
    x <- refs[[engine]]
    if (!.dp_count_reference_ok(x, engine, J, a, b)) {
      detail <- if (is.list(x) && identical(x[["ok"]], FALSE)) {
        x[["reason"]]
      } else "invalid_integration_evidence"
      return(result(paste0(engine, "_verification_failed"), detail))
    }
  }
  agree <- function(x, y, error) {
    .dp_verify_numeric(x, y, error, verification_abs_tol, verification_rel_tol)
  }
  if (!agree(leg$value, cheb$value, leg$error + cheb$error) ||
      !.dp_log_agree(leg$log_p1, cheb$log_p1, leg$log_p1_error + cheb$log_p1_error,
                     verification_abs_tol, verification_rel_tol) ||
      !.dp_small_variance_ok(leg$value[[2L]], cheb$value[[2L]]) ||
      !.dp_verify_numeric(leg$value[3L], cheb$value[3L],
                          leg$error[3L] + cheb$error[3L], 1e-8, 0)) {
    return(result("independent_disagreement"))
  }
  strict <- tryCatch(exact_K_moments(
    J, a, b, M = M, M_verify = M_verify, abs_tol = verification_abs_tol,
    rel_tol = verification_rel_tol, strict = TRUE
  ), error = identity)
  if (inherits(strict, "error")) {
    return(result("strict_verification_failed", conditionMessage(strict)))
  }
  moments <- strict
  q <- moments$quadrature
  if (!identical(moments$status, "converged") || !isTRUE(q$verification_passed) ||
      !isTRUE(q$verification_performed) || !identical(q$M_selected, M) ||
      !identical(q$M_verification, M_verify)) return(result("strict_evidence_missing"))
  selected <- c(mean = moments$mean, variance = moments$var)
  if (!.dp_count_reference_ok(q$audit$independent, "legendre", J, a, b)) {
    return(result("strict_evidence_missing"))
  }
  verified <- if (identical(q$engine, "gauss-laguerre")) {
    q$audit$verification$value[1:2]
  } else if (identical(q$engine, "log-gamma-legendre")) {
    verifier <- q$audit$alternative_verifier
    if (!.dp_count_reference_ok(verifier, "chebyshev", J, a, b)) {
      return(result("strict_evidence_missing"))
    }
    verifier$value[1:2]
  } else return(result("unrecognized_engine"))
  if (!identical(names(selected), names(target)) ||
      !identical(names(verified), names(target))) return(result("invalid_moment_names"))
  for (x in list(selected, verified)) {
    if (!agree(x, leg$value[1:2], leg$error[1:2]) ||
        !agree(x, cheb$value[1:2], cheb$error[1:2])) {
      return(result("strict_independent_disagreement"))
    }
  }
  residuals <- list(selected = selected - target, verification = verified - target,
                    legendre = leg$value[1:2] - target, chebyshev = cheb$value[1:2] - target)
  if (any(abs(residuals$selected) > tolerance) ||
      any(abs(residuals$verification) > tolerance)) return(result("target_residual"))
  for (engine in names(refs)) {
    u <- refs[[engine]]$error[1:2]
    if (!.dp_endpoint_ok(J, target, refs[[engine]]$value)) return(result("target_residual"))
    d <- abs(residuals[[engine]])
    if (any(d > tolerance | u > tolerance / 10 | u > tolerance - d)) {
      return(result("independent_target_residual"))
    }
  }
  result("verified")
}

.dp_profile_solve <- function(
    J, mu_K, var_K, M = 80L, M_verify = 160L, tol_F = 1e-8, tol_rel = 1e-8,
    verification_abs_tol = 1e-10, verification_rel_tol = 1e-8, recorded = NULL) {
  # The public solver owns the feasibility decision. Neither a missing
  # bracket nor any other numerical failure here is a proof of infeasibility.
  mu_K <- unname(mu_K)
  var_K <- unname(var_K)
  target <- c(mean = mu_K, variance = var_K)
  tolerance <- tol_F + tol_rel * pmax(abs(target), 1)
  trials <- list()
  bracket <- c(lower = NA_real_, upper = NA_real_)
  cost <- list(expansions = 0L, outer_iterations = 0L, outer_evaluations = 0L,
               inner_iterations = 0L, max_inner_iterations = 0L,
               inner_evaluations = 0L, max_inner_evaluations = 0L, laplace_nodes = 0L,
               verification_nodes = 0L, strict_calls = 0L)
  a <- b <- NA_real_
  finish <- function(reason, detail = NULL, check = NULL) {
    list(ok = isTRUE(check$ok) && identical(reason, "verified"),
         reason = reason, detail = detail, a = a, b = b, moments = check$moments, references = check$references,
         target = target, tolerance = tolerance, residuals = check$residuals,
         bracket = bracket,
         rate_bracket = log(c(.Machine$double.xmin * .Machine$double.eps, .Machine$double.xmax)),
         trace = trials, cost = cost)
  }
  if (!isTRUE(J >= 3 && J <= 500 && J == floor(J) && mu_K > 1 && mu_K < J &&
              is.finite(var_K) && var_K > 0) ||
      !isTRUE(tol_F >= 0 && tol_rel >= 0) ||
      any(!is.finite(tolerance)) || any(tolerance < 0)) return(finish("invalid_profile_input"))
  controls <- tryCatch(.marginal_verification_controls(
    M, M_verify, verification_abs_tol, verification_rel_tol, strict = TRUE
  ), error = identity)
  if (inherits(controls, "error")) {
    reason <- if (is.character(controls$code)) controls$code else "invalid_verification_controls"
    return(finish(reason, conditionMessage(controls)))
  }
  J <- as.integer(J)
  grid <- .dp_profile_grid(J, mu_K)
  trial <- function(x, stage) {
    if (stage == "root") {
      if (cost$outer_evaluations >= 100L) stop("shape_iteration_limit")
      cost$outer_evaluations <<- cost$outer_evaluations + 1L
    }
    r <- .dp_profile_rate(grid, x)
    if (r$ok) {
      cost$inner_iterations <<- cost$inner_iterations + r$iterations
      cost$max_inner_iterations <<- max(cost$max_inner_iterations, r$iterations)
    }
    cost$inner_evaluations <<- cost$inner_evaluations + r$evaluations
    cost$max_inner_evaluations <<- max(cost$max_inner_evaluations, r$evaluations)
    cost$laplace_nodes <<- cost$laplace_nodes + length(grid$s) * r$evaluations
    delta <- if (r$ok) r$variance - var_K else NA_real_
    trials[[length(trials) + 1L]] <<- c(
      list(stage = stage, log_shape = x, log_rate = if (r$ok) log(r$b) else NA_real_,
           variance_residual = delta), r
    )
    if (!r$ok) stop(r$reason)
    delta
  }
  search <- function() {
    # Normalize the starting shape by the ratio of the support variance
    # bound to the requested variance. Expand one octave per evaluation.
    x <- log(mu_K - 1) + log(J - mu_K) - log(var_K)
    f <- trial(x, "start")
    bracket <<- c(lower = x, upper = x)
    if (f == 0) return(x)
    step <- sign(f) * log(2)
    for (i in seq_len(32L)) {
      cost$expansions <<- i
      y <- x + step
      bracket <<- c(lower = min(x, y), upper = max(x, y))
      g <- trial(y, "expand")
      if (g == 0) return(y)
      if (sign(f) != sign(g)) {
        ends <- if (x < y) c(f, g) else c(g, f)
        root <- stats::uniroot(
          function(z) trial(z, "root"), unname(bracket),
          f.lower = ends[1L], f.upper = ends[2L],
          maxiter = 96L, tol = 1e-12, check.conv = TRUE
        )
        cost$outer_iterations <<- root$iter
        return(root$root)
      }
      x <- y
      f <- g
    }
    stop("shape_not_bracketed")
  }
  if (!is.null(recorded)) {
    # Verify a saved solution. How many steps the search took can depend on
    # the computer, so the saved path only has to be consistent with it.
    path <- .dp_profile_path(recorded, target, J, length(grid$s))
    if (is.null(path)) return(finish("invalid_profile_path"))
    a <- recorded$a
    b <- recorded$b
    trials <- recorded$trace
    bracket <- path$bracket
    cost[names(path$cost)] <- path$cost
  }
  root <- if (is.null(recorded)) tryCatch(search(), error = identity)
  if (inherits(root, "error")) {
    message <- conditionMessage(root)
    if (message %in% c("rate_iteration_limit", "nonfinite_rate_residual",
                       "rate_not_bracketed", "rate_not_representable",
                       "nonfinite_profile", "shape_iteration_limit", "shape_not_bracketed")) {
      return(finish(message))
    }
    return(finish("profile_search_failed", message))
  }
  # Retrieve the already evaluated rate at the reported root. Do not spend
  # an unrecorded inner solve or accept a stale neighboring ordinate.
  if (is.null(recorded)) {
    index <- which(vapply(trials, function(x) identical(x$log_shape, root), logical(1)))
    if (!length(index)) return(finish("shape_root_not_evaluated"))
    a <- exp(root)
    b <- trials[[index[1L]]]$b
  }
  check <- tryCatch(.dp_profile_verify(
    J, a, b, target, tolerance, controls$M, controls$M_verify,
    controls$abs_tol, controls$rel_tol
  ), error = identity)
  if (inherits(check, "error")) return(finish("verification_error", conditionMessage(check)))
  cost$strict_calls <- as.integer(!is.null(check$moments) ||
                                    identical(check$reason, "strict_verification_failed"))
  audit <- check$moments$quadrature$audit
  counted <- function(x) {
    if (is.list(x) && is.numeric(x$nodes) && all(is.finite(x$nodes)) &&
        all(x$nodes >= 0)) sum(x$nodes) else 0
  }
  cost$verification_nodes <- sum(vapply(
    c(check$references, list(audit$independent, audit$alternative_verifier)),
    counted, numeric(1)
  ))
  finish(check$reason, check$detail, check)
}

# The number of steps and the bracket implied by the trace of a saved search.
# NULL means that the trace is incomplete or does not contain the solution.
.dp_profile_path <- function(recorded, target, J, nodes) {
  number <- function(z) is.double(z) && is.null(attributes(z)) && length(z) == 1L && is.finite(z)
  count <- function(z) is.integer(z) && is.null(attributes(z)) && length(z) == 1L && !is.na(z) && z >= 1L
  trace <- recorded$trace
  if (!number(recorded$a) || !number(recorded$b) || recorded$a <= 0 || recorded$b <= 0 ||
      !is.list(trace) || !is.null(attributes(trace)) || !length(trace)) return(NULL)
  numbers <- c("log_shape", "log_rate", "variance_residual", "b", "mean_residual", "variance")
  counts <- c("iterations", "evaluations")
  keys <- c("stage", numbers[1:3], "ok", numbers[4:6], counts)
  row_ok <- function(x) {
    is.list(x) && identical(attributes(x), list(names = keys)) && identical(x$ok, TRUE) &&
      all(vapply(x[numbers], number, logical(1))) && all(vapply(x[counts], count, logical(1))) &&
      x$evaluations <= 100L && x$iterations <= 96L &&
      .dp_same_numbers(x$log_rate, log(x$b)) &&
      .dp_same_numbers(x$variance_residual, x$variance - target[[2L]], target[[2L]])
  }
  if (!all(vapply(trace, row_ok, logical(1)))) return(NULL)
  stage <- lapply(trace, `[[`, "stage")
  expansions <- sum(vapply(stage, identical, logical(1), "expand"))
  roots <- sum(vapply(stage, identical, logical(1), "root"))
  if (expansions > 32L || roots > 100L || !identical(
    stage, as.list(rep(c("start", "expand", "root"), c(1L, expansions, roots))))) return(NULL)
  value <- function(key) vapply(trace, `[[`, trace[[1L]][[key]], key)
  x <- value("log_shape")
  start <- log(target[[1L]] - 1) + log(J - target[[1L]]) - log(target[[2L]])
  found <- .dp_near(exp(x), recorded$a) & .dp_near(value("b"), recorded$b)
  outer <- recorded$cost[["outer_iterations"]]
  if (!.dp_same_numbers(x[[1L]], start) || !any(found) ||
      !is.integer(outer) || length(outer) != 1L || !outer %in% 0:96) return(NULL)
  ends <- if (expansions) range(x[expansions + 0:1]) else x[c(1L, 1L)]
  inner <- value("iterations")
  calls <- value("evaluations")
  list(bracket = c(lower = ends[[1L]], upper = ends[[2L]]),
       cost = list(expansions = expansions, outer_iterations = outer, outer_evaluations = roots,
                   inner_iterations = sum(inner), max_inner_iterations = max(inner),
                   inner_evaluations = sum(calls), max_inner_evaluations = max(calls),
                   laplace_nodes = nodes * sum(calls)))
}
