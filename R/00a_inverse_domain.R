# Feasibility of exact moment inversion under a positive, finite Gamma
# prior. A target distribution can be useful even when no such Gamma
# matches its moments. Do not apply this gate to generic target creation,
# A1 approximation, or a pure KL projection for J >= 3.

.dp_inverse_slack <- function(x) 64 * .Machine$double.eps * max(1, abs(x))


.dp_inverse_profile <- function(J, mu_K) {
  i <- seq_len(J - 1L)
  gain <- mu_K - 1
  loss <- J - mu_K
  # Compare the smaller of E[K-1] and E[J-K] directly near an endpoint.
  residual <- if (gain <= loss) {
    function(a) sum(a / (a + i)) - gain
  } else {
    function(a) loss - sum(i / (a + i))
  }
  variance <- function(a) sum((a / (a + i)) * (i / (a + i)))

  # Each Bernoulli probability lies between a/(a+J-1) and a/(a+1).
  # The corresponding odds bracket the root, including for arbitrarily
  # skewed representable targets. Enlarge the bracket before bisection.
  odds <- gain / loss
  bracket <- function(target) {
    lo <- odds / 2
    hi <- 2 * (J - 1) * odds
    for (iter in seq_len(80L)) {
      mid <- lo + (hi - lo) / 2
      if (mid == lo || mid == hi) break
      if (residual(mid) < target) lo <- mid else hi <- mid
    }
    if (target < 0) lo else hi
  }
  # Enclose the uncertainty of the smaller positive sum itself. A
  # rounded-to-zero residual alone does not establish an exact root.
  # Both the root sum and the variance are positive sums bounded by the
  # smaller endpoint distance at the root. Allow for sequential rounding
  # in all J-1 terms, products, divisions and endpoint subtraction.
  neps <- max(64, J + 8) * .Machine$double.eps
  margin <- neps / (1 - neps) * min(gain, loss)
  lo <- bracket(-margin)
  hi <- bracket(margin)
  alpha <- lo + (hi - lo) / 2
  # d Var / d Mean is a weighted average of 1-2p_i, hence bounded by
  # one in modulus. Propagate both root residual and finite-sum error.
  u <- max(abs(c(residual(lo), residual(hi)))) + 2 * margin
  v <- c(variance(lo), variance(hi))
  list(alpha = alpha, alpha_bracket = c(lower = lo, upper = hi),
       lower = variance(alpha),
       lower_interval = c(lower = max(0, min(v) - u), upper = max(v) + u))
}


.dp_inverse_domain <- function(J, mu_K, var_K) {
  assert_valid_J(J)
  J <- as.integer(J)
  mu_K <- unname(.dpprior_validate_scalar(
    mu_K, "mu_K", .subclass = "dpprior_target_moment_error"
  ))
  var_K <- unname(.dpprior_validate_scalar(
    var_K, "var_K", .subclass = "dpprior_target_moment_error"
  ))
  request <- list(J = J, mu_K = mu_K, var_K = var_K)
  profile <- list(alpha = NA_real_, alpha_bracket = c(lower = NA_real_, upper = NA_real_),
                  lower = NA_real_, lower_interval = c(lower = NA_real_, upper = NA_real_))
  upper <- NA_real_
  decision <- function(status, code, reason) {
    c(list(status = status, code = code, reason = reason), request,
      profile, list(upper = upper))
  }
  if (J == 1L && mu_K == 1 && var_K == 0) {
    return(decision("nonidentifiable", "j1_deterministic",
                    "K_1 is always one and contains no information about a or b."))
  }
  if (mu_K <= 1 || mu_K >= J) {
    return(decision("infeasible", if (mu_K <= 1) "support_lower" else "support_upper",
                    if (mu_K <= 1) "mu_K must be > 1." else "mu_K must be < J."))
  }
  upper <- (mu_K - 1) * (J - mu_K)
  if (var_K <= 0) {
    return(decision("infeasible", "positive",
                    "var_K must be positive for a finite positive Gamma prior."))
  }
  if (J == 2L) {
    profile$lower <- upper
    profile$lower_interval[] <- upper
    if (abs(var_K - upper) > .dp_inverse_slack(var_K)) {
      return(decision("infeasible", "j2_variance_conflict",
                      sprintf("For J = 2, K - 1 is Bernoulli and var_K must equal (mu_K - 1)(2 - mu_K) = %.17g.", upper)))
    }
    return(decision("nonidentifiable", "j2_nonidentifiable",
                    paste("For J = 2, K - 1 is Bernoulli. Its distribution cannot",
                          "identify both Gamma parameters. Supply additional information",
                          "or specify a and b directly.")))
  }
  profile <- .dp_inverse_profile(J, mu_K)
  # No unit-scale floor: this product can itself be many orders below 1.
  slack <- 64 * .Machine$double.eps * upper
  if (var_K > upper + slack) {
    return(decision("infeasible", "variance_above_support",
                    sprintf("var_K = %.4g exceeds maximum possible variance %.4g for K in {1,...,%d} with mu_K = %.4g",
                            var_K, upper, J, mu_K)))
  }
  if (abs(var_K - upper) <= slack) {
    return(decision("boundary_limit", "variance_upper_limit",
                    "The support variance limit is unattainable by a finite positive Gamma prior."))
  }
  if (var_K < profile$lower_interval[["lower"]]) {
    return(decision("infeasible", "variance_below_floor",
                    sprintf("var_K = %.17g is below the fixed-alpha variance floor (approximately %.17g).",
                            var_K, profile$lower)))
  }
  if (var_K <= profile$lower_interval[["upper"]]) {
    return(decision("boundary_uncertain", "variance_floor_uncertain",
                    paste("var_K overlaps the numerical interval for the fixed-alpha",
                          "variance floor. A finite Gamma solution is not established.")))
  }
  decision("interior", "interior", "The target lies inside the open variance interval.")
}


.dp_stop_inverse <- function(domain, request) {
  status <- domain$status
  scalar <- domain$code %in% c("support_lower", "support_upper")
  argument <- if (!is.null(domain$pmf)) "pmf" else if (scalar) "mu_K" else "var_K"
  subtypes <- if (scalar) {
    c("dpprior_target_moment_support_error", "dpprior_moment_target_error",
      "dpprior_bounds_error")
  } else if (domain$code == "positive") {
    c("dpprior_target_moment_error", "dpprior_moment_target_error", "dpprior_bounds_error")
  } else if (status == "nonidentifiable") {
    "dpprior_calibration_nonidentifiable"
  } else if (status == "infeasible") {
    c("dpprior_moment_feasibility_error", "dpprior_bounds_error")
  }
  stop(.dpprior_new_condition(
    message = domain$reason,
    classes = c(paste0("dpprior_", status, "_error"),
                "dpprior_inverse_domain_error", subtypes,
                "dpprior_invalid_input", "dpprior_error", "error"),
    argument = argument, value = domain[[argument]],
    expected = "identifiable inverse target for a positive finite Gamma prior",
    status = status, code = domain$code, reason = domain$reason, domain = domain,
    requested = domain[c("J", "mu_K", "var_K")], request = request,
    usable = FALSE, verified = FALSE
  ))
}


.dp_assert_inverse <- function(J, mu_K, var_K, request = NULL) {
  domain <- .dp_inverse_domain(J, mu_K, var_K)
  if (is.null(request)) request <- list(J = J, mu_K = mu_K, var_K = var_K)
  if (domain$status != "interior") .dp_stop_inverse(domain, request)
  invisible(domain)
}


# The input has already passed PMF validation and is on support 1:J.
# A positive entry can be so small that 1 + p rounds to 1. Classify
# identification directly from the masses, not their rounded mean.
.dp_assert_inverse_pmf <- function(J, pmf, request) {
  if (J != 2L) return(invisible(NULL))
  variance <- pmf[[1L]] * pmf[[2L]]
  domain <- .dp_inverse_domain(2L, 1 + pmf[[2L]], variance)
  domain$pmf <- pmf
  domain$lower <- domain$upper <- variance
  domain$lower_interval[] <- variance
  if (any(pmf == 0)) {
    domain$status <- "infeasible"
    domain$code <- "j2_point_mass"
    domain$reason <- "For J = 2, a finite positive Gamma prior gives both counts positive probability."
  } else {
    domain$status <- "nonidentifiable"
    domain$code <- "j2_nonidentifiable"
    domain$reason <- paste("For J = 2, one free probability cannot identify both Gamma",
                           "parameters. Supply additional information or specify a and b directly.")
  }
  .dp_stop_inverse(domain, request)
}
