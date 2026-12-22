# =============================================================================
# Module 13: Error Bounds Implementation
# =============================================================================
#
# This module provides functions for quantifying approximation errors in the
# A1 large-J approximation, implementing the error quantification framework
# from Lee (2026, Section 3.3).
#
# The A1 approximation (shifted NegBin after Gamma mixing) differs from the
# exact K_J distribution through two conditional approximation steps:
# 1. Poissonization error: Bernoulli sum -> Poisson approximation
# 2. Mean-linearization error: Exact mean lambda_J(alpha) -> alpha*c_J
# Gamma mixing is exact for the proxy and propagates, rather than creates, the
# two conditional errors.
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Reference: Lee (2026), Section 3.3
# =============================================================================


# =============================================================================
# Poissonization Error Bound
# =============================================================================

# Evaluate lambda_J(alpha) = sum_{r=1}^{J-1} alpha/(alpha+r) directly.
# Subtracting one from E[K_J|alpha] loses the shifted mean when alpha is tiny;
# the finite sum is also the independent Bernoulli representation used by the
# manuscript theorem.
.a1_shifted_mean <- function(J, alpha) {
  if (J == 1L) return(rep(0, length(alpha)))
  offsets <- seq_len(J - 1L)
  vapply(alpha, function(value) {
    sum(value / (value + offsets))
  }, numeric(1))
}


# TV bounds are mathematical probabilities.  Permit only a small floating
# rounding excursion before projection; clipping an invalid computation must
# never manufacture a seemingly valid bound.
.a1_clamp_tv_bound <- function(x, quantity = "TV bound") {
  rounding_tol <- 64 * .Machine$double.eps
  if (any(!is.finite(x)) || any(x < -rounding_tol) ||
      any(x > 1 + rounding_tol)) {
    stop(.dpprior_new_condition(
      sprintf("%s must be finite and in [0, 1]", quantity),
      classes = c(
        "dpprior_tv_bound_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      quantity = quantity,
      value = x,
      expected = "finite value in [0, 1]",
      code = "invalid_tv_bound"
    ))
  }
  pmin(1, pmax(0, x))
}


.a1_validate_cJ <- function(cJ) {
  .dpprior_validate_scalar(
    cJ, "cJ", lower = 0,
    .subclass = "dpprior_a1_scaling_error"
  )
}


.a1_logspace_add <- function(log_x, log_y) {
  if (log_x >= log_y) {
    log_x + log1p(exp(log_y - log_x))
  } else {
    log_y + log1p(exp(log_x - log_y))
  }
}


.a1_nonnegative_from_log <- function(log_value, quantity) {
  if (identical(log_value, -Inf)) return(0)
  if (!is.finite(log_value) || log_value > log(.Machine$double.xmax)) {
    stop(.dpprior_new_condition(
      sprintf("%s is outside the representable finite range", quantity),
      classes = c(
        "dpprior_a1_moment_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      quantity = quantity,
      log_value = log_value,
      code = "unrepresentable_a1_moment"
    ))
  }
  value <- exp(log_value)
  if (!is.finite(value) || value < 0) {
    stop(.dpprior_new_condition(
      sprintf("%s could not be evaluated as a finite non-negative value", quantity),
      classes = c(
        "dpprior_a1_moment_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      quantity = quantity,
      log_value = log_value,
      value = value,
      code = "invalid_a1_moment"
    ))
  }
  value
}


.a1_proxy_moments <- function(a, b, cJ) {
  if (cJ == 0) return(list(mean_shifted = 0, variance = 0))
  log_a <- log(a)
  log_b <- log(b)
  log_cJ <- log(cJ)
  log_b_plus_cJ <- .a1_logspace_add(log_b, log_cJ)
  list(
    mean_shifted = .a1_nonnegative_from_log(
      log_a + log_cJ - log_b, "A1 shifted mean"
    ),
    variance = .a1_nonnegative_from_log(
      log_a + log_cJ + log_b_plus_cJ - 2 * log_b,
      "A1 variance"
    )
  )
}

#' Sum of squared probabilities of starting a new cluster
#'
#' Given \eqn{\alpha}{alpha}, the first unit starts a cluster. The remaining units
#' start new clusters independently with probabilities
#' \eqn{p_i = \alpha/(\alpha+i-1)}{p_i = alpha/(alpha+i-1)}. Thus the mean of \eqn{S_J = K_J - 1}
#' exceeds its variance by \eqn{\sum_{i=2}^J p_i^2}{sum(i=2,...,J) p_i^2}.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param alpha One or more positive finite concentration parameters.
#'
#' @return One sum per value of `alpha`. The sum is zero for `J = 1` and
#'   can exceed one for larger samples.
#'
#' @details
#' With \eqn{\psi_1}{psi_1} denoting the trigamma function,
#' \deqn{\sum_{i=2}^J p_i^2 =
#'   \alpha^2 \{\psi_1(\alpha+1) - \psi_1(\alpha+J)\}.}{sum(i=2,...,J) p_i^2 = alpha^2 * [psi_1(alpha+1) - psi_1(alpha+J)].}
#' The function sums the squares directly. For large \eqn{\alpha}{alpha}, the two
#' trigamma values can be nearly equal.
#'
#' @seealso [compute_poissonization_bound()]
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @examples
#' \dontrun{
#' DPprior:::compute_sum_p_squared(J = 50, alpha = c(0.5, 1, 2))
#' }
#' @keywords internal
compute_sum_p_squared <- function(J, alpha) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")

  if (J == 1L) return(rep(0, length(alpha)))

  # The trigamma identity in the documentation is exact, but subtracting two
  # nearly equal trigamma values can return zero or NaN for large alpha.  The
  # direct finite Bernoulli sum is O(J), with J <= 500 in the supported domain,
  # and keeps every summand in [0, 1].
  offsets <- seq_len(J - 1L)
  vapply(alpha, function(value) {
    probabilities <- value / (value + offsets)
    sum(probabilities * probabilities)
  }, numeric(1))
}


#' Bound the error of a Poisson approximation with the same mean
#'
#' At fixed \eqn{\alpha}{alpha}, approximate the number of clusters after the first,
#' \eqn{S_J = K_J - 1}, by a Poisson variable with mean
#' \eqn{\lambda = E(S_J \mid \alpha)}{lambda = E(S_J | alpha)}. The Chen-Stein bound limits the
#' total variation distance between these distributions.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param alpha One or more positive finite concentration parameters.
#' @param raw If `TRUE`, return the sum of squared probabilities alone.
#'
#' @return One upper bound per value of `alpha`, capped at one unless
#'   `raw = TRUE`. Both versions give zero for `J = 1`.
#'
#' @details
#' The independent indicators of new clusters have probabilities
#' \eqn{p_i = \alpha/(\alpha+i-1)}{p_i = alpha/(alpha+i-1)} for \eqn{i = 2,\ldots,J}{i = 2,...,J}. Then
#' \eqn{\lambda = \sum_{i=2}^J p_i}{lambda = sum(i=2,...,J) p_i} and
#' \deqn{d_{\mathrm{TV}}(\mathcal{L}(S_J \mid \alpha),
#'   \mathrm{Poisson}(\lambda)) \le
#'   \frac{1-e^{-\lambda}}{\lambda} \sum_{i=2}^J p_i^2.}{d_TV(Law(S_J | alpha), Poisson(lambda)) <= (1-exp(-lambda))/lambda * sum(i=2,...,J) p_i^2.}
#' The multiplier tends to one as \eqn{\lambda}{lambda} tends to zero. For positive
#' \eqn{\lambda}{lambda} it is at most \eqn{\min(1,1/\lambda)}{min(1,1/lambda)}, the multiplier in
#' equation (D.5) of Lee's online supplement.
#'
#' @seealso [compute_sum_p_squared()], [compute_linearization_bound()]
#'
#' @references
#' Le Cam, L. (1960). An approximation theorem for the Poisson binomial
#' distribution. \emph{Pacific Journal of Mathematics}, 10(4), 1181-1197.
#'
#' Chen, L. H. Y. (1975). Poisson approximation for dependent trials.
#' \emph{The Annals of Probability}, 3(3), 534-545.
#'
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @examples
#' \dontrun{
#' alpha <- c(0.5, 1, 2, 5)
#' cbind(alpha, bound = DPprior:::compute_poissonization_bound(50, alpha),
#'       raw = DPprior:::compute_poissonization_bound(50, alpha, raw = TRUE))
#' }
#' @keywords internal
compute_poissonization_bound <- function(J, alpha, raw = FALSE) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")
  raw <- .dpprior_validate_control(raw, "raw", type = "logical")

  # Sum_{i=2}^J p_i^2 in closed form via trigamma
  sum_p_sq <- compute_sum_p_squared(J, alpha)

  if (raw) {
    return(sum_p_sq)
  }


  # Shifted mean: lambda_J(alpha) = E[S_J | alpha] = E[K_J | alpha] - 1
  lambda <- .a1_shifted_mean(J, alpha)

  # Chen-Stein prefactor: (1 - exp(-lambda))/lambda
  # This equals 1 when lambda = 0 (by L'Hopital or Taylor expansion)
  # The prefactor is always in (0, 1], providing a tighter bound
  prefactor <- rep(1, length(lambda))
  positive <- lambda > 0
  prefactor[positive] <- -expm1(-lambda[positive]) / lambda[positive]

  # Cap at 1 (TV is bounded by 1)
  .a1_clamp_tv_bound(
    pmin(1, prefactor * sum_p_sq), "Poissonization TV bound"
  )
}


# =============================================================================
# Mean-Linearization Error Bound
# =============================================================================

#' Kullback-Leibler divergence from one Poisson law to another
#'
#' For positive finite means, the divergence from the first distribution
#' to the second is
#' \deqn{D(\mathrm{Poisson}(\lambda) \,\Vert\, \mathrm{Poisson}(\lambda')) =
#'   \lambda \log(\lambda/\lambda') + \lambda' - \lambda.}{D(Pois(lambda) || Pois(lambda')) = lambda * log(lambda/lambda') + lambda' - lambda.}
#'
#' @param lambda One or more nonnegative finite means for the first law.
#' @param lambda_prime Nonnegative means for the second law. `Inf` denotes
#'   the limit as the second mean increases without bound.
#'
#' @return A numeric vector of divergences in nats. Supply vectors of the
#'   same length or a single value for either argument.
#'
#' @details
#' If the first mean is zero, the divergence equals the second mean. It
#' is infinite if the first mean is positive and the second zero, or
#' if the second mean is infinite. A series expansion avoids subtracting
#' nearly equal terms when the means are close.
#'
#' @keywords internal
poisson_kl_divergence <- function(lambda, lambda_prime) {
  if (!is.numeric(lambda) || !is.numeric(lambda_prime) ||
      length(lambda) == 0L || length(lambda_prime) == 0L ||
      anyNA(lambda) || anyNA(lambda_prime) ||
      any(lambda < 0) || any(lambda_prime < 0) ||
      any(is.nan(lambda)) || any(is.nan(lambda_prime)) ||
      any(lambda == Inf) || any(lambda_prime == -Inf)) {
    .dpprior_abort_invalid(
      "lambda and lambda_prime must be non-empty non-negative numeric values; only lambda_prime may be +Inf",
      "dpprior_poisson_kl_error", "lambda/lambda_prime",
      list(lambda = lambda, lambda_prime = lambda_prime),
      "compatible non-negative Poisson means", "invalid_poisson_mean"
    )
  }
  n <- max(length(lambda), length(lambda_prime))
  if (!(length(lambda) %in% c(1L, n)) ||
      !(length(lambda_prime) %in% c(1L, n))) {
    .dpprior_abort_invalid(
      "lambda and lambda_prime must have equal lengths or one must be scalar",
      c("dpprior_poisson_kl_error", "dpprior_length_error"),
      "lambda/lambda_prime", c(length(lambda), length(lambda_prime)),
      "equal lengths or scalar recycling", "incompatible_lengths"
    )
  }
  lambda <- rep(lambda, length.out = n)
  lambda_prime <- rep(lambda_prime, length.out = n)
  kl <- rep(0, n)

  # Both zero: KL = 0 (already initialized)

  # lambda = 0, lambda' > 0: KL = lambda'
  idx0 <- (lambda == 0) & (lambda_prime > 0)
  kl[idx0] <- lambda_prime[idx0]

  # lambda > 0, finite lambda' > 0: use a centered expression.  The direct
  # formula subtracts nearly equal O(lambda) terms when the two means agree.
  idxp <- (lambda > 0) & is.finite(lambda_prime) & (lambda_prime > 0)
  lambda_positive <- lambda[idxp]
  lambda_prime_positive <- lambda_prime[idxp]
  difference <- lambda_prime_positive - lambda_positive
  near <- abs(difference) < 1e-4 * lambda_positive
  centered <- numeric(length(lambda_positive))
  if (any(near)) {
    u <- difference[near] / lambda_positive[near]
    series <- numeric(length(u))
    power <- u * u
    for (order in 2:12) {
      series <- series + if (order %% 2L == 0L) {
        power / order
      } else {
        -power / order
      }
      power <- power * u
    }
    centered[near] <- series
  }
  if (any(!near)) {
    # Log differences remain finite even when the ratio itself would overflow
    # or when (lambda_prime-lambda)/lambda rounds to exactly -1.
    centered[!near] <-
      log(lambda_positive[!near]) - log(lambda_prime_positive[!near]) +
      lambda_prime_positive[!near] / lambda_positive[!near] - 1
  }
  kl[idxp] <- lambda_positive * centered

  # A finite first mean and infinite second mean have infinite divergence.
  idx_prime_inf <- is.finite(lambda) & is.infinite(lambda_prime)
  kl[idx_prime_inf] <- Inf

  # lambda > 0, lambda' = 0: KL = Inf
  idx_inf <- (lambda > 0) & (lambda_prime == 0)
  kl[idx_inf] <- Inf

  # Protect only against a few ulps below zero from the centered calculation.
  tiny_negative <- kl < 0 & kl >= -64 * .Machine$double.eps *
    pmax(1, lambda, ifelse(is.finite(lambda_prime), lambda_prime, 1))
  kl[tiny_negative] <- 0
  if (any(kl < 0 | is.nan(kl))) {
    stop(.dpprior_new_condition(
      "Poisson KL calculation produced an invalid negative or NaN value",
      classes = c(
        "dpprior_poisson_kl_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      value = kl,
      code = "invalid_kl"
    ))
  }

  kl
}


#' Bound the error from changing the Poisson mean
#'
#' A1 replaces the conditional mean \eqn{\lambda = E(K_J - 1 \mid \alpha)}{lambda = E(K_J - 1 | alpha)}
#' by \eqn{\lambda' = \alpha c_J}{lambda' = alpha c_J}. This step compares two Poisson laws.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param alpha One or more positive finite concentration parameters.
#' @param cJ A finite nonnegative multiplier, by default `log(J)`.
#'
#' @return One upper bound on total variation distance per value of `alpha`.
#'
#' @details
#' Let \eqn{P} and \eqn{Q} be the Poisson laws with means \eqn{\lambda}{lambda}
#' and \eqn{\lambda'}{lambda'}, respectively. For positive finite means,
#' \eqn{D(P \,\Vert\, Q) = \lambda \log(\lambda/\lambda')+\lambda'-\lambda}{D(P || Q) = lambda * log(lambda/lambda') + lambda' - lambda}.
#' By Pinsker's inequality (Lee, online supplement, equation D.8),
#' \deqn{d_{\mathrm{TV}}(P,Q) \le \min\{1,\sqrt{D(P \,\Vert\, Q)/2}\}.}{d_TV(P,Q) <= min(1, sqrt(D(P || Q)/2)).}
#' Equal means give a bound of zero. The bound is one if a positive mean
#' is replaced by zero or if the replacement mean overflows.
#'
#' With one unit, the count beyond the first is always zero. The default
#' multiplier is also zero, giving a bound of zero. For a positive `cJ`,
#' the divergence equals the replacement mean. The bound is the square
#' root of half that mean, capped at one.
#'
#' @seealso [poisson_kl_divergence()], [compute_poissonization_bound()],
#'   [compute_total_tv_bound()]
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @examples
#' \dontrun{
#' sapply(c(25, 50, 100, 200), function(J)
#'   DPprior:::compute_linearization_bound(J, alpha = 2))
#' }
#' @keywords internal
compute_linearization_bound <- function(J, alpha, cJ = log(J)) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")
  cJ <- .a1_validate_cJ(cJ)

  # Exact conditional mean for shifted count S_J = K_J - 1
  lambda_exact <- .a1_shifted_mean(J, alpha)
  lambda_approx <- if (cJ == 0) {
    rep(0, length(alpha))
  } else {
    # Explicitly represent overflow as an infinite proxy mean; the KL and TV
    # limits are then Inf and 1 rather than NaN.
    ifelse(alpha > .Machine$double.xmax / cJ, Inf, alpha * cJ)
  }

  # Handle all edge cases properly
  both_zero <- (lambda_exact == 0) & (lambda_approx == 0)

  # Compute KL divergence with proper edge case handling
  kl_div <- poisson_kl_divergence(lambda_exact, lambda_approx)

  # Pinsker's inequality: d_TV <= sqrt(KL/2)
  out <- sqrt(0.5 * kl_div)

  # Both zero means identical distributions: TV = 0
  out[both_zero] <- 0

  # Infinite KL is a finite, valid but uninformative TV bound of one.
  out[is.infinite(out)] <- 1
  .a1_clamp_tv_bound(pmin(1, out), "mean-linearization TV bound")
}


# =============================================================================
# Total TV Bound (Conditional)
# =============================================================================

#' Bound the A1 error at a fixed concentration
#'
#' A1 approximates the conditional distribution of \eqn{S_J = K_J - 1}
#' by a Poisson law with mean \eqn{\alpha c_J}{alpha c_J}.
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param alpha One or more positive finite concentration parameters.
#' @param cJ A finite nonnegative multiplier, by default `log(J)`.
#'
#' @return One upper bound on total variation distance per value of `alpha`.
#'
#' @details
#' First approximate \eqn{S_J} by a Poisson variable with the same
#' conditional mean. Then change that mean to \eqn{\alpha c_J}{alpha c_J}.
#' If \eqn{B_{\mathrm{Pois}}}{B_Pois} and \eqn{B_{\mathrm{lin}}}{B_lin} bound the two
#' distances, the triangle inequality gives
#' \deqn{d_{\mathrm{TV}}(\mathcal{L}(S_J \mid \alpha),
#'   \mathrm{Poisson}(\alpha c_J)) \le
#'   \min\{1,B_{\mathrm{Pois}}+B_{\mathrm{lin}}\}.}{d_TV(Law(S_J | alpha), Poisson(alpha * c_J)) <= min(1,B_Pois+B_lin).}
#' Evaluating the bound at the prior mean of \eqn{\alpha}{alpha} still gives a
#' conditional bound. Use [expected_tv_bound()] to average over the prior.
#'
#' @seealso [compute_poissonization_bound()], [compute_linearization_bound()],
#'   [expected_tv_bound()]
#'
#' @examples
#' \dontrun{
#' DPprior:::compute_total_tv_bound(J = 50, alpha = c(0.5, 1, 2, 5))
#' }
#' @keywords internal
compute_total_tv_bound <- function(J, alpha, cJ = log(J)) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")
  cJ <- .a1_validate_cJ(cJ)

  B_pois <- compute_poissonization_bound(J, alpha, raw = FALSE)
  B_lin <- compute_linearization_bound(J, alpha, cJ)

  # TV distance is bounded by 1
  total <- .a1_clamp_tv_bound(
    pmin(1, B_pois + B_lin), "combined conditional TV bound"
  )
  ordering_tol <- 64 * .Machine$double.eps
  if (any(total + ordering_tol < B_pois) ||
      any(total + ordering_tol < B_lin)) {
    stop(.dpprior_new_condition(
      "combined TV bound violated component ordering",
      classes = c(
        "dpprior_tv_bound_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      poissonization = B_pois,
      linearization = B_lin,
      total = total,
      code = "component_ordering"
    ))
  }
  total
}


# =============================================================================
# A1 Moment Error
# =============================================================================

#' Measure the errors in the A1 mean and variance
#'
#' For a given Gamma prior, compare the moments of the A1 approximation
#' with the moments of the cluster count at the specified sample size.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior on the
#'   concentration parameter.
#' @param cJ Nonnegative scale in the approximate mean for one fewer
#'   than the cluster count. The default is `log(J)`.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Optional second order for [exact_K_moments()].
#'   Use at least `max(2 * M, M + 40)` and at most 512. Omitting it
#'   leaves the numerical moments unchecked.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for comparing the numerical moments.
#' @param strict If `TRUE`, require successful verification.
#'
#' @details
#' Under A1, \eqn{K_J-1} has a negative binomial distribution with size
#' \eqn{a} and probability \eqn{b/(b+c_J)}. Adding one gives a mean of
#' \eqn{1 + a c_J/b} and leaves the variance at
#' \eqn{a c_J(b+c_J)/b^2}. The comparison holds `a` and `b` fixed even
#' when `J` changes.
#'
#' @return A list with the numerically integrated `exact_mean` and
#'   `exact_var`, the corresponding `a1_mean` and `a1_var`, and absolute
#'   errors `error_mean_abs` and `error_var_abs`. The fields ending in
#'   `_rel` give absolute errors as percentages of the integrated moments.
#'   If the variance is at most machine precision, its percentage error
#'   is zero for a discrepancy within machine precision and `Inf`
#'   otherwise. Check the `"a1_error_metadata"` attribute for the status
#'   of the integration.
#'
#' @examples
#' sapply(c(25, 50, 100, 200), function(J) {
#'   err <- a1_moment_error(J, a = 2, b = 1, M_verify = 160, strict = TRUE)
#'   c(mean_pct = err$error_mean_rel, variance_pct = err$error_var_rel)
#' })
#'
#' @seealso [DPprior_error_bounds()], [DPprior_a1()]
#' @export
a1_moment_error <- function(
    J, a, b, cJ = log(J), M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  assert_valid_J(J)
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  cJ <- .a1_validate_cJ(cJ)

  # Exact moments via quadrature
  exact <- exact_K_moments(
    J, a, b, M = M, M_verify = M_verify,
    abs_tol = abs_tol, rel_tol = rel_tol, strict = strict
  )

  # A1 approximation moments (shifted NegBin from Poisson-Gamma identity)
  # S := K_J - 1 ~ NegBin(a, pJ) with pJ = b / (b + cJ)
  # Evaluate the algebraic forms in log space: direct products can overflow or
  # underflow even when the resulting moment is finite and representable.
  # NegBin(a, pJ), pJ=b/(b+cJ):
  # mean = a*cJ/b; variance = a*cJ*(b+cJ)/b^2.
  proxy_moments <- .a1_proxy_moments(a, b, cJ)
  mu_S <- proxy_moments$mean_shifted
  var_S <- proxy_moments$variance

  a1_mean <- 1 + mu_S
  a1_var <- var_S
  computed <- c(
    exact_mean = exact$mean, exact_var = exact$var,
    a1_mean = a1_mean, a1_var = a1_var
  )
  if (any(!is.finite(computed)) || any(computed < 0)) {
    stop(.dpprior_new_condition(
      "A1 moment calculation produced non-finite or negative moments",
      classes = c(
        "dpprior_a1_moment_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      value = computed,
      code = "invalid_a1_moments"
    ))
  }

  # Compute errors
  error_mean_abs <- abs(exact$mean - a1_mean)
  error_var_abs <- abs(exact$var - a1_var)
  error_mean_rel <- if (exact$mean > .Machine$double.eps) {
    100 * error_mean_abs / exact$mean
  } else NA_real_
  error_var_rel <- if (exact$var > .Machine$double.eps) {
    100 * error_var_abs / exact$var
  } else if (error_var_abs <= .Machine$double.eps) {
    0
  } else {
    Inf
  }

  result <- list(
    exact_mean = exact$mean,
    exact_var = exact$var,
    a1_mean = a1_mean,
    a1_var = a1_var,
    error_mean_abs = error_mean_abs,
    error_var_abs = error_var_abs,
    error_mean_rel = error_mean_rel,
    error_var_rel = error_var_rel
  )
  attr(result, "a1_error_metadata") <- list(
    schema_version = 1L,
    status = exact$status,
    verified = identical(exact$status, "converged"),
    exact_moment_quadrature = exact$quadrature,
    proxy = list(
      conditional = "Poisson(alpha * cJ)",
      marginal = "1 + NegativeBinomial(a, b/(b+cJ))",
      cJ = cJ
    )
  )
  result
}


# =============================================================================
# Expected (Marginal) TV Bound
# =============================================================================

.a1_expected_tv_adaptive <- function(J, a, b, cJ, tail_probability,
                                     rel_tol, abs_tol) {
  lower_alpha <- stats::qgamma(tail_probability, shape = a, rate = b)
  upper_alpha <- stats::qgamma(
    tail_probability, shape = a, rate = b, lower.tail = FALSE
  )
  if (!is.finite(lower_alpha) || lower_alpha < 0 ||
      !is.finite(upper_alpha) || upper_alpha <= 0) {
    stop(.dpprior_new_condition(
      "adaptive marginal TV integration could not construct finite Gamma quantiles",
      classes = c(
        "dpprior_tv_bound_integration_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      lower_alpha = lower_alpha,
      upper_alpha = upper_alpha,
      tail_probability = tail_probability,
      code = "invalid_integration_quantiles"
    ))
  }
  if (lower_alpha == 0) lower_alpha <- .Machine$double.xmin
  if (lower_alpha >= upper_alpha) {
    stop(.dpprior_new_condition(
      "adaptive marginal TV integration has an empty finite interval",
      classes = c(
        "dpprior_tv_bound_integration_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      lower_alpha = lower_alpha,
      upper_alpha = upper_alpha,
      code = "empty_integration_interval"
    ))
  }

  log_b <- log(b)
  log_integrand <- function(log_alpha) {
    alpha <- exp(log_alpha)
    log_measure <- stats::dgamma(
      alpha, shape = a, rate = b, log = TRUE
    ) + log_alpha
    # dgamma can lose b * alpha even though the log-scale density is
    # substantial. Evaluate alpha * f(alpha) directly on that part of the grid.
    log_z <- log_alpha + log_b
    tiny <- log_z < log(.Machine$double.xmin)
    if (any(tiny)) {
      log_measure[tiny] <- a * log_z[tiny] - exp(log_z[tiny]) - lgamma(a)
    }
    values <- compute_total_tv_bound(J, alpha, cJ) * exp(log_measure)
    values[!is.finite(values) & log_measure == -Inf] <- 0
    values
  }
  integral <- tryCatch(
    stats::integrate(
      log_integrand,
      lower = log(lower_alpha), upper = log(upper_alpha),
      subdivisions = 1000L,
      rel.tol = rel_tol, abs.tol = abs_tol,
      stop.on.error = FALSE
    ),
    error = function(error) error
  )
  if (inherits(integral, "error") ||
      !is.finite(integral$value) || !is.finite(integral$abs.error) ||
      integral$abs.error < 0 ||
      !identical(integral$message, "OK")) {
    stop(.dpprior_new_condition(
      sprintf(
        "adaptive marginal TV integration failed: %s",
        if (inherits(integral, "error")) {
          conditionMessage(integral)
        } else {
          integral$message
        }
      ),
      classes = c(
        "dpprior_tv_bound_integration_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      result = integral,
      code = "integration_failure"
    ))
  }

  # With z = b * lower_alpha, exp(-z) <= exp(-t) <= 1 on [0,z].
  # Thus z^a/Gamma(a+1) is an upper bound for the missing left mass,
  # tight to relative precision here even when the product rounds to zero.
  log_z <- log(lower_alpha) + log_b
  left_mass <- if (log_z < log(.Machine$double.eps)) {
    min(1, exp(a * log_z - lgamma(a + 1)))
  } else {
    stats::pgamma(lower_alpha, shape = a, rate = b)
  }
  right_mass <- stats::pgamma(
    upper_alpha, shape = a, rate = b, lower.tail = FALSE
  )
  omitted_probability <- .a1_clamp_tv_bound(
    left_mass + right_mass, "omitted Gamma probability"
  )
  numerical_error_bound <- integral$abs.error + omitted_probability
  upper_bound <- .a1_clamp_tv_bound(
    min(1, integral$value + numerical_error_bound),
    "adaptive marginal expected TV bound"
  )

  list(
    estimate = integral$value,
    upper_bound = upper_bound,
    numerical_error_bound = numerical_error_bound,
    integration_error = integral$abs.error,
    omitted_probability = omitted_probability,
    omitted_lower_probability = left_mass,
    omitted_upper_probability = right_mass,
    lower_alpha = lower_alpha,
    upper_alpha = upper_alpha,
    message = integral$message,
    subdivisions = integral$subdivisions
  )
}


.a1_expected_tv_gl_audit <- function(J, a, b, cJ, controls, adaptive,
                                     adaptive_verified) {
  evaluate <- function(order, label) {
    tryCatch(
      {
        value <- integrate_gamma(
          function(alpha) compute_total_tv_bound(J, alpha, cJ),
          a, b, order
        )
        .a1_clamp_tv_bound(
          value, sprintf("%s Gauss-Laguerre marginal TV audit", label)
        )
      },
      error = function(error) error
    )
  }

  selected <- evaluate(controls$M, "selected-order")
  verification <- if (is.null(controls$M_verify)) {
    NULL
  } else {
    evaluate(controls$M_verify, "verification-order")
  }
  errors <- Filter(
    function(value) inherits(value, "error"),
    list(selected = selected, verification = verification)
  )
  if (length(errors) > 0L) {
    return(list(
      status = "failed",
      verified = FALSE,
      reason = "quadrature_audit_failure",
      method = "Gauss-Laguerre secondary audit",
      M_selected = controls$M,
      M_verification = if (is.null(controls$M_verify)) {
        NA_integer_
      } else {
        controls$M_verify
      },
      selected = if (inherits(selected, "error")) NA_real_ else selected,
      verification = if (inherits(verification, "error")) {
        NA_real_
      } else {
        verification
      },
      absolute_difference = NA_real_,
      tolerance = NA_real_,
      message = paste(vapply(errors, conditionMessage, character(1)),
                      collapse = "; ")
    ))
  }

  if (is.null(verification)) {
    return(list(
      status = "approximate",
      verified = FALSE,
      reason = "fixed_order_unverified",
      method = "Gauss-Laguerre secondary audit",
      M_selected = controls$M,
      M_verification = NA_integer_,
      selected = selected,
      verification = NULL,
      absolute_difference = NA_real_,
      tolerance = NA_real_,
      message = "No independent Gauss-Laguerre audit order was requested"
    ))
  }

  difference <- abs(selected - verification)
  tolerance <- controls$abs_tol + controls$rel_tol *
    max(abs(selected), abs(verification))
  orders_agree <- is.finite(difference) && difference <= tolerance
  # Both orders can miss the same part of the Gamma distribution. Compare
  # both with the tighter adaptive integral. Include its error and omitted
  # mass in the discrepancy rather than widening the acceptance tolerance.
  reference <- adaptive$estimate
  reference_error <- adaptive$numerical_error_bound
  values <- c(selected, verification)
  deviations <- abs(values - reference)
  limits <- controls$abs_tol + controls$rel_tol *
    pmax(abs(values), abs(reference))
  reason <- if (!orders_agree) {
    "higher_order_disagreement"
  } else if (!isTRUE(adaptive_verified)) {
    "adaptive_reference_unverified"
  } else if (any(deviations > limits)) {
    "adaptive_reference_disagreement"
  } else if (!isTRUE(all(deviations + reference_error <= limits))) {
    "adaptive_reference_uncertain"
  } else {
    "higher_order_agreement"
  }
  passed <- identical(reason, "higher_order_agreement")
  list(
    status = if (passed) "converged" else "approximate",
    verified = passed,
    reason = reason,
    method = "Gauss-Laguerre secondary audit",
    M_selected = controls$M,
    M_verification = controls$M_verify,
    selected = selected,
    verification = verification,
    absolute_difference = difference,
    tolerance = tolerance,
    adaptive_estimate = reference,
    adaptive_error_bound = reference_error,
    adaptive_differences = deviations,
    adaptive_tolerances = limits,
    message = switch(reason,
      higher_order_agreement = "Both audit orders agree with the adaptive integral",
      higher_order_disagreement = "Gauss-Laguerre audit orders disagree",
      adaptive_reference_unverified = "The adaptive integral failed verification",
      adaptive_reference_disagreement = "The audit orders disagree with the adaptive integral",
      adaptive_reference_uncertain = "Adaptive uncertainty prevents verification of the audit"
    )
  )
}

#' Average the conditional A1 bound over the Gamma prior
#'
#' Mix the exact and approximate laws of \eqn{S_J = K_J - 1} over the same
#' Gamma distribution for \eqn{\alpha}{alpha}. The average conditional bound then
#' bounds the marginal total variation distance (Lee, online supplement,
#' equation D.4).
#'
#' @param J Number of units, an integer from 1 to 500.
#' @param a,b Positive finite Gamma shape and rate, respectively.
#' @param cJ A finite nonnegative multiplier, by default `log(J)`.
#' @param M Gauss-Laguerre order for a separate check, from 1 to 512.
#' @param M_verify Optional second order from `max(2*M, M+40)` to 512.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances for
#'   comparing results. Both checks use these tolerances.
#' @param strict If `TRUE`, supply `M_verify`. Disagreement between adaptive
#'   integrals raises a `dpprior_tv_bound_convergence_error`.
#'
#' @return A numerical upper bound in `[0, 1]`. The `"tv_bound_metadata"`
#'   attribute gives the two adaptive estimates, error and tail allowances,
#'   their comparison, the source of the inequality and the separate
#'   Gauss-Laguerre results in `quadrature_audit`.
#'
#' @details
#' Let \eqn{P} be the marginal law of the shifted count and \eqn{Q} the
#' mixture of Poisson laws with means \eqn{\alpha c_J}{alpha c_J}. For positive
#' \eqn{c_J}, \eqn{Q} is negative binomial. With \eqn{B(\alpha)}{B(alpha)} the
#' conditional bound capped at one,
#' \deqn{d_{\mathrm{TV}}(P,Q) \le E_{\alpha \sim \mathrm{Gamma}(a,b)}[B(\alpha)].}{d_TV(P,Q) <= E[B(alpha)] for alpha drawn from Gamma(a,b).}
#'
#' Adaptive integration on the log concentration scale covers a central
#' interval of the Gamma prior. The function adds the estimated absolute
#' integration error and an allowance for all omitted probability, then
#' caps the result at one. The lower tail can be substantial if the lower
#' quantile rounds to zero. The two tail allowances are reported separately.
#'
#' A second integration uses tighter tolerances. The status is `"converged"`
#' if the two bounds differ by at most `abs_tol` plus `rel_tol` times the
#' larger bound. Otherwise the status is `"approximate"`. The first bound
#' is returned in either case when `strict = FALSE`.
#'
#' The Gauss-Laguerre check requires both orders to agree with each other
#' and with the verified, tighter integral, allowing for its uncertainty
#' within the same tolerance. This check does not determine the status of
#' the adaptive result.
#'
#' @seealso [compute_total_tv_bound()], [integrate_gamma()]
#'
#' @examples
#' \dontrun{
#' # The two adaptive integrations can disagree for this prior.
#' z <- DPprior:::expected_tv_bound(J = 100, a = 1, b = 1)
#' as.numeric(z)
#' attr(z, "tv_bound_metadata")$status
#' }
#' @keywords internal
expected_tv_bound <- function(
    J, a, b, cJ = log(J), M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  assert_valid_J(J)
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  cJ <- .a1_validate_cJ(cJ)
  controls <- .marginal_verification_controls(
    M, M_verify, abs_tol, rel_tol, strict
  )

  selected_adaptive <- .a1_expected_tv_adaptive(
    J, a, b, cJ,
    tail_probability = 1e-11,
    rel_tol = 1e-9,
    abs_tol = 1e-11
  )
  verification_adaptive <- .a1_expected_tv_adaptive(
    J, a, b, cJ,
    tail_probability = 1e-13,
    rel_tol = 1e-11,
    abs_tol = 1e-13
  )
  selected <- selected_adaptive$upper_bound
  verification <- verification_adaptive$upper_bound
  difference <- abs(selected - verification)
  tolerance <- controls$abs_tol + controls$rel_tol *
    max(abs(selected), abs(verification))
  passed <- is.finite(difference) && difference <= tolerance
  reason <- if (passed) {
    "adaptive_integration_agreement"
  } else {
    "adaptive_integration_disagreement"
  }
  quadrature_audit <- .a1_expected_tv_gl_audit(
    J, a, b, cJ, controls, verification_adaptive, passed
  )

  status <- if (isTRUE(passed)) "converged" else "approximate"
  metadata <- list(
    schema_version = 1L,
    status = status,
    usable = identical(status, "converged"),
    verified = isTRUE(passed),
    reason = reason,
    method = paste(
      "adaptive log-alpha integration of capped conditional TV bound",
      "with numerical-error and omitted-tail allowance"
    ),
    theorem = "Lee (in press), online supplement, equation (D.4), common Gamma mixing",
    M_selected = controls$M,
    M_verification = if (is.null(controls$M_verify)) {
      NA_integer_
    } else {
      controls$M_verify
    },
    M_verification_required = controls$M_verification_required,
    verification_available = controls$verification_available,
    selected = selected,
    verification = verification,
    selected_estimate = selected_adaptive$estimate,
    verification_estimate = verification_adaptive$estimate,
    selected_numerical_error_bound =
      selected_adaptive$numerical_error_bound,
    verification_numerical_error_bound =
      verification_adaptive$numerical_error_bound,
    adaptive_selected = selected_adaptive,
    adaptive_verification = verification_adaptive,
    absolute_difference = difference,
    tolerance = tolerance,
    absolute_tolerance = controls$abs_tol,
    relative_tolerance = controls$rel_tol,
    quadrature_audit = quadrature_audit
  )

  if (controls$strict && !isTRUE(passed)) {
    stop(.dpprior_new_condition(
      sprintf(
        "marginal expected TV bound did not pass adaptive verification (%s)",
        reason
      ),
      classes = c(
        "dpprior_tv_bound_convergence_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      result = metadata,
      code = reason
    ))
  }

  attr(selected, "tv_bound_metadata") <- metadata
  selected
}


# =============================================================================
# Threshold J Finder
# =============================================================================

#' Find the first sample size tested that meets both A1 error targets
#'
#' Hold the Gamma prior fixed and compare the A1 mean and variance of
#' \eqn{K_J} with the corresponding integrated moments. The search uses
#' \eqn{c_J = \log J}{c_J = log J} at each sample size.
#'
#' @param a,b Positive finite Gamma shape and rate, respectively.
#' @param target_error Positive relative error limit for the mean, expressed
#'   as a fraction. The default `0.05` allows errors below five percent.
#' @param target_var_error Positive relative error limit for the variance,
#'   also a fraction. `NULL` sets it to twice `target_error`.
#' @param J_min,J_max First sample size and upper limit, integers satisfying
#'   \eqn{1 \le J_{\min} \le J_{\max} \le 500}{1 <= J_min <= J_max <= 500}.
#' @param step Positive integer increment in sample size.
#' @param M Gauss-Laguerre order for the integrated moments, from 1 to 512.
#' @param M_verify Optional second order from `max(2*M, M+40)` to 512.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances for
#'   comparing quadrature results.
#' @param strict If `TRUE`, supply `M_verify`. The function stops if the
#'   integrated moments fail verification at any sample size examined.
#'
#' @return The first integer tested that meets both targets, or `NA_integer_`
#'   if none does. The `"threshold_metadata"` attribute records the results
#'   in `scan`. The conclusion is provisional unless the integrated moments
#'   passed verification at every sample size examined.
#'
#' @details
#' The search examines `seq(J_min, J_max, by = step)` in order. It divides
#' the percentage errors from [a1_moment_error()] by 100 and stops when both
#' fractions are strictly below their limits. The stored errors remain in
#' percent. The result makes no claim about skipped or larger sample sizes.
#' If no size examined meets both targets, consider refining the fit with A2.
#'
#' @seealso [a1_moment_error()], [DPprior_error_bounds()]
#'
#' @examples
#' \dontrun{
#' # Both searches are provisional without a second quadrature order.
#' x <- DPprior:::find_a1_threshold_J(a = 1, b = 2)
#' as.integer(x)
#' attr(x, "threshold_metadata")$status
#' as.integer(DPprior:::find_a1_threshold_J(a = 2, b = 1))
#' }
#' @keywords internal
find_a1_threshold_J <- function(a, b, target_error = 0.05,
                                target_var_error = NULL,
                                J_min = 10, J_max = 500, step = 10,
                                M = .QUAD_NODES_DEFAULT, M_verify = NULL,
                                abs_tol = 1e-10, rel_tol = 1e-8,
                                strict = FALSE) {
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  target_error <- .dpprior_validate_scalar(
    target_error, "target_error", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_control_error"
  )

  if (is.null(target_var_error)) {
    target_var_error <- 2 * target_error
  }
  target_var_error <- .dpprior_validate_scalar(
    target_var_error, "target_var_error", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_control_error"
  )
  J_min <- .dpprior_validate_count(
    J_min, "J_min", minimum = 1L, maximum = .MAX_J_DEFAULT,
    .subclass = "dpprior_control_error"
  )
  J_max <- .dpprior_validate_count(
    J_max, "J_max", minimum = J_min, maximum = .MAX_J_DEFAULT,
    .subclass = "dpprior_control_error"
  )
  step <- .dpprior_validate_count(
    step, "step", minimum = 1L, .subclass = "dpprior_control_error"
  )

  scan <- vector("list", length(seq(J_min, J_max, by = step)))
  candidate <- NA_integer_
  evaluated <- 0L

  for (J in seq(J_min, J_max, by = step)) {
    evaluated <- evaluated + 1L
    errors <- a1_moment_error(
      J, a, b, M = M, M_verify = M_verify,
      abs_tol = abs_tol, rel_tol = rel_tol, strict = strict
    )
    error_metadata <- attr(errors, "a1_error_metadata", exact = TRUE)
    meets <- !is.na(errors$error_mean_rel) &&
      !is.na(errors$error_var_rel) &&
      errors$error_mean_rel / 100 < target_error &&
      errors$error_var_rel / 100 < target_var_error
    scan[[evaluated]] <- data.frame(
      J = as.integer(J),
      error_mean_rel = errors$error_mean_rel,
      error_var_rel = errors$error_var_rel,
      meets_criteria = meets,
      exact_moment_status = error_metadata$status,
      stringsAsFactors = FALSE
    )
    if (meets) {
      candidate <- as.integer(J)
      break
    }
  }

  scan <- do.call(rbind, scan[seq_len(evaluated)])
  verified <- nrow(scan) > 0L && all(scan$exact_moment_status == "converged")
  status <- if (verified) "converged" else "approximate"
  result <- candidate
  attr(result, "threshold_metadata") <- list(
    schema_version = 1L,
    status = status,
    usable = verified,
    verified = verified,
    message = if (verified) {
      "Every evaluated threshold-scan point passed exact-moment verification"
    } else {
      paste(
        "The threshold candidate is provisional because at least one",
        "evaluated exact-moment result is unverified"
      )
    },
    candidate = candidate,
    candidate_is_provisional = !verified,
    target_mean_relative_error = target_error,
    target_variance_relative_error = target_var_error,
    scan = scan,
    quadrature = list(
      M_selected = as.integer(M),
      M_verification = if (is.null(M_verify)) NA_integer_ else {
        as.integer(M_verify)
      },
      absolute_tolerance = abs_tol,
      relative_tolerance = rel_tol
    )
  )
  result
}


# =============================================================================
# Main User-Facing Function
# =============================================================================

#' Assess the A1 approximation at a given sample size
#'
#' Compare the mean and variance under A1 with the corresponding
#' finite-sample moments. A separate upper bound limits how much the
#' probability of any event involving the count can differ under the
#' two distributions.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param a,b Positive shape and rate of the Gamma prior on the
#'   concentration parameter.
#' @param cJ Nonnegative scale in the approximate mean for one fewer
#'   than the cluster count. The default is `log(J)`.
#' @param M Number of quadrature nodes, from 1 to 512. The default is 80.
#' @param M_verify Second quadrature order. When available the default
#'   is `max(2 * M, M + 40)`, also the minimum allowed. The maximum
#'   is 512. For `M > 256` no such order is available.
#' @param abs_tol,rel_tol Nonnegative absolute and relative tolerances
#'   for the numerical comparisons.
#' @param strict If `TRUE`, require the moments, all points examined
#'   in the search over sample sizes, and the marginal bound to pass
#'   their numerical checks.
#'
#' @details
#' The recommendation uses the two percentage errors from
#' [a1_moment_error()]. The result is `"A1_sufficient"` if the mean
#' error is below 5 percent and the variance error is below 10 percent.
#' Otherwise it is `"A2_recommended"`. These cutoffs describe accuracy
#' in the two moments. They do not constrain other features of the
#' distribution or turn starting values into a verified fit.
#'
#' At a fixed concentration, two approximations contribute to the
#' total variation bound. First, a Poisson variable replaces the number
#' of clusters beyond the first. Second, its mean is replaced by
#' \eqn{\alpha c_J}{alpha c_J}. See [compute_error_landscape()] for the two terms.
#' Averaging the bound over the same Gamma prior bounds the marginal
#' distance (Lee, in press, online supplement, equation D.4).
#'
#' The marginal bound allows for the entire Gamma probability outside
#' the integration range. This can matter for small shape parameters.
#' To find this probability, look for `omitted_probability` in
#' `verification$marginal_tv$adaptive_selected`.
#' A Gauss-Laguerre calculation checks the adaptive integral. The latter
#' supplies the reported bound.
#'
#' @return A `DPprior_error_bounds` object with the inputs `J`, `a`, `b`
#'   and `cJ`, the `moment_errors`, the conditional and marginal
#'   `tv_bounds`, and the `recommendation`.
#'
#'   The separate search for `threshold_J` uses `log(J)` at each of
#'   10, 20, ..., 500, even when the call specifies a different `cJ`.
#'   It stops at the first point meeting both cutoffs and returns `NA`
#'   if none qualifies. This search leaves intermediate sizes unexamined.
#'   See `verification$adequacy_threshold$scan` for the rows checked.
#'
#'   The fields `status`, `verified` and `usable` refer to the numerical
#'   error analysis. A verified calculation can show a large error in
#'   A1. The `verification` list gives the checks for each calculation,
#'   and `provenance$theorem_crosswalk` identifies the bounds used.
#'
#' @seealso [DPprior_a1()], [DPprior_a2_newton()].
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @family diagnostics
#' @examples
#' bounds <- DPprior_error_bounds(10, a = 2, b = 8, strict = TRUE)
#' bounds[c("verified", "recommendation", "threshold_J")]
#' bounds$moment_errors[c("error_mean_rel", "error_var_rel")]
#' as.numeric(bounds$tv_bounds$marginal)
#' @export
DPprior_error_bounds <- function(
    J, a, b, cJ = log(J), M = .QUAD_NODES_DEFAULT,
    M_verify = NULL, abs_tol = 1e-10, rel_tol = 1e-8,
    strict = FALSE) {
  assert_valid_J(J)
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  cJ <- .a1_validate_cJ(cJ)
  M <- .dpprior_validate_count(
    M, "M", minimum = 1L, maximum = .QUADRATURE_MAX_NODES,
    .subclass = "dpprior_control_error"
  )
  strict <- .dpprior_validate_control(strict, "strict", type = "logical")
  required_order <- .quadrature_verification_required_order(M)
  if (is.null(M_verify) && required_order <= .QUADRATURE_MAX_NODES) {
    M_verify <- required_order
  }

  # Moment errors
  moment_errors <- a1_moment_error(
    J, a, b, cJ = cJ, M = M, M_verify = M_verify,
    abs_tol = abs_tol, rel_tol = rel_tol, strict = strict
  )
  moment_metadata <- attr(moment_errors, "a1_error_metadata", exact = TRUE)

  # TV bounds at selected alpha values (around E[alpha] = a/b)
  E_alpha <- a / b
  alpha_multipliers <- c(0.1, 0.25, 0.5, 1, 2, 3, 5)
  alpha_vals <- alpha_multipliers * E_alpha
  # Filter to reasonable range
  alpha_vals <- alpha_vals[alpha_vals > 0.01 & alpha_vals < 100]

  cond_bounds <- data.frame(
    alpha = alpha_vals,
    poissonization_raw = sapply(alpha_vals, function(al)
      compute_poissonization_bound(J, al, raw = TRUE)),
    poissonization = sapply(alpha_vals, function(al)
      compute_poissonization_bound(J, al, raw = FALSE)),
    linearization = sapply(alpha_vals, function(al)
      compute_linearization_bound(J, al, cJ)),
    total = sapply(alpha_vals, function(al)
      compute_total_tv_bound(J, al, cJ))
  )

  # Marginal bound
  marginal_bound <- expected_tv_bound(
    J, a, b, cJ = cJ, M = M, M_verify = M_verify,
    abs_tol = abs_tol, rel_tol = rel_tol, strict = strict
  )
  marginal_metadata <- attr(
    marginal_bound, "tv_bound_metadata", exact = TRUE
  )

  # Recommendation based on moment errors
  a1_sufficient <- !is.na(moment_errors$error_mean_rel) &&
    !is.na(moment_errors$error_var_rel) &&
    moment_errors$error_mean_rel < 5 &&
    moment_errors$error_var_rel < 10
  recommendation <- if (a1_sufficient) "A1_sufficient" else "A2_recommended"

  # Threshold J estimation
  threshold_J <- find_a1_threshold_J(
    a, b, target_error = 0.05,
    M = M, M_verify = M_verify,
    abs_tol = abs_tol, rel_tol = rel_tol, strict = strict
  )
  threshold_metadata <- attr(
    threshold_J, "threshold_metadata", exact = TRUE
  )
  attr(threshold_J, "threshold_metadata") <- NULL

  component_status <- c(
    exact_moments = moment_metadata$status,
    marginal_tv = marginal_metadata$status,
    adequacy_threshold = threshold_metadata$status
  )
  status <- if (all(component_status == "converged")) {
    "converged"
  } else {
    "approximate"
  }
  message <- if (identical(status, "converged")) {
    "All primary numerical error-analysis components passed verification"
  } else {
    paste(
      "Finite selected-order results are retained, but at least one",
      "primary numerical verification tolerance was not met"
    )
  }

  result <- list(
    status = status,
    usable = identical(status, "converged"),
    verified = identical(status, "converged"),
    message = message,
    J = J,
    a = a,
    b = b,
    cJ = cJ,
    moment_errors = moment_errors,
    tv_bounds = list(
      conditional = cond_bounds,
      marginal = marginal_bound
    ),
    recommendation = recommendation,
    threshold_J = threshold_J,
    verification = list(
      component_status = component_status,
      exact_moments = moment_metadata$exact_moment_quadrature,
      marginal_tv = marginal_metadata,
      adequacy_threshold = threshold_metadata
    ),
    provenance = list(
      schema_version = 1L,
      selected_method = "A1_error_decomposition",
      conditional_proxy = "Poisson(alpha * cJ)",
      marginal_proxy = "1 + NegativeBinomial(a, b/(b+cJ))",
      cJ = cJ,
      theorem_crosswalk = list(
        poissonization = paste(
          "Online supplement (D.5). The implementation uses the stronger",
          "(1-exp(-lambda))/lambda Chen-Stein prefactor"
        ),
        linearization = "Online supplement (D.8) (Poisson KL plus Pinsker)",
        mixing = "Online supplement (D.4) (TV contraction under common Gamma mixing)",
        mixing_is_not_an_additional_approximation = TRUE
      )
    )
  )

  class(result) <- "DPprior_error_bounds"
  result
}


# =============================================================================
# S3 Print Method
# =============================================================================

#' Print the A1 moment errors and bounds
#'
#' Display the moment errors as percentages, the total variation bounds
#' and the result of the search over sample sizes. The conditional row
#' uses the tabulated concentration closest to the prior mean, when
#' available. Use [summary.DPprior_error_bounds()] to see the actual
#' concentrations.
#'
#' @param x A result from [DPprior_error_bounds()].
#' @param ... Ignored.
#'
#' @return The original object `x`, invisibly. Use its stored values
#'   for calculations that need more digits.
#'
#' @examples
#' x <- DPprior_error_bounds(10, a = 2, b = 8)
#' print(x)
#' @export
print.DPprior_error_bounds <- function(x, ...) {
  cat("DPprior A1 Approximation Error Analysis\n")
  cat(strrep("=", 50), "\n\n")

  cat(sprintf("Status:      %s\n", toupper(x$status)))
  cat(sprintf("Verified:    %s\n", if (isTRUE(x$verified)) "yes" else "no"))
  cat("Method used: A1 error decomposition; adaptive marginal-TV integration\n")
  marginal_metadata <- x$verification$marginal_tv
  gl_audit <- marginal_metadata$quadrature_audit
  if (!is.null(gl_audit)) {
    cat(sprintf("GL audit:    %s", toupper(gl_audit$status)))
    if (is.finite(gl_audit$absolute_difference)) {
      cat(sprintf(" (between orders %.3g)",
                  gl_audit$absolute_difference))
    }
    if (!is.null(gl_audit$adaptive_differences)) {
      cat(sprintf(" (max difference from adaptive %.3g)",
                  max(gl_audit$adaptive_differences)))
    }
    cat("\n")
  }
  if (!isTRUE(x$verified)) {
    cat(sprintf("Caveat:      %s\n", x$message))
  } else if (!is.null(gl_audit) &&
             !identical(gl_audit$status, "converged")) {
    cat(sprintf("Audit note:  %s\n", gl_audit$message))
  }
  cat("\n")

  cat(sprintf("Sample size J = %d, c_J = %.4f\n", x$J, x$cJ))
  cat(sprintf("Gamma prior: alpha ~ Gamma(%.4f, %.4f) [shape-rate]\n", x$a, x$b))
  cat(sprintf("E[alpha] = %.4f, CV(alpha) = %.4f\n\n", x$a / x$b, 1 / sqrt(x$a)))

  cat("Moment Errors (A1 vs Exact):\n")
  cat(strrep("-", 45), "\n")
  cat(sprintf("  E[K_J]:   exact = %8.4f, A1 = %8.4f, error = %6.2f%%\n",
              x$moment_errors$exact_mean, x$moment_errors$a1_mean,
              x$moment_errors$error_mean_rel))
  cat(sprintf("  Var(K_J): exact = %8.4f, A1 = %8.4f, error = %6.2f%%\n",
              x$moment_errors$exact_var, x$moment_errors$a1_var,
              x$moment_errors$error_var_rel))

  cat("\nTV Bounds:\n")
  cat(strrep("-", 45), "\n")
  cat(sprintf("  Marginal E[d_TV] <= %.4f\n", x$tv_bounds$marginal))
  allowance <- marginal_metadata$adaptive_selected$omitted_probability
  if (!is.null(allowance)) {
    cat(sprintf("  Omitted Gamma probability allowance: %.4g\n", allowance))
  }
  cat(sprintf("  At E[alpha] = %.2f:\n", x$a / x$b))

  # Find row closest to E[alpha]
  E_alpha <- x$a / x$b
  idx <- which.min(abs(x$tv_bounds$conditional$alpha - E_alpha))
  if (length(idx) > 0) {
    row <- x$tv_bounds$conditional[idx, ]
    cat(sprintf("    Poissonization: %.4f (raw: %.4f)\n",
                row$poissonization, row$poissonization_raw))
    cat(sprintf("    Linearization:  %.4f\n", row$linearization))
    cat(sprintf("    Total:          %.4f\n", row$total))
  }

  cat(sprintf("\nRecommendation: %s\n", x$recommendation))
  threshold_metadata <- x$verification$adequacy_threshold
  if (isTRUE(threshold_metadata$verified) && !is.na(x$threshold_J)) {
    cat(sprintf("  First verified scan-grid J meeting criteria: %d\n",
                x$threshold_J))
  } else if (isTRUE(threshold_metadata$verified)) {
    cat("  No scanned J met the A1 adequacy criteria.\n")
  } else if (!is.na(x$threshold_J)) {
    cat(sprintf("  Provisional unverified scan-grid candidate: J = %d\n",
                x$threshold_J))
  } else {
    cat("  Threshold scan is unverified; no certified conclusion is available.\n")
  }

  invisible(x)
}


# =============================================================================
# Summary Method
# =============================================================================

#' Inspect the conditional A1 bounds at several concentrations
#'
#' Print the moment comparison followed by the conditional bounds.
#' Use the table to see how the two sources of approximation error
#' vary with the concentration. The total column is an upper bound.
#'
#' @param object A result from [DPprior_error_bounds()].
#' @param ... Ignored.
#'
#' @return The original object, invisibly. For the unrounded table use
#'   `object$tv_bounds$conditional`.
#'
#' @examples
#' x <- DPprior_error_bounds(10, a = 2, b = 8)
#' summary(x)
#' @export
summary.DPprior_error_bounds <- function(object, ...) {
  print(object)

  cat("\nConditional TV Bounds at Various alpha:\n")
  cat(strrep("-", 70), "\n")
  cat(sprintf("%10s %12s %12s %12s %12s\n",
              "alpha", "Pois(raw)", "Pois(C-S)", "Linear", "Total"))
  cat(strrep("-", 70), "\n")

  for (i in seq_len(nrow(object$tv_bounds$conditional))) {
    row <- object$tv_bounds$conditional[i, ]
    cat(sprintf("%10.3f %12.4f %12.4f %12.4f %12.4f\n",
                row$alpha, row$poissonization_raw, row$poissonization,
                row$linearization, row$total))
  }

  invisible(object)
}


# =============================================================================
# Utility Function: Error Landscape
# =============================================================================

#' Tabulate upper bounds on A1 error for a grid of designs
#'
#' At each sample size and fixed concentration, bound the total
#' variation distance between the cluster count distribution and its
#' shifted Poisson approximation.
#'
#' @param J_seq Integer sample sizes from 1 to 500.
#' @param alpha_seq Positive values of the concentration parameter.
#' @param cJ_fun Function of one sample size returning a finite
#'   nonnegative scale. The default is the natural logarithm.
#'
#' @details
#' Let \eqn{\lambda}{lambda} denote the mean count beyond the first cluster.
#' For the first bound, the implementation multiplies the sum of the
#' squared new-cluster probabilities after the first unit by
#' \eqn{(1-\exp(-\lambda))/\lambda}{(1-exp(-lambda))/lambda}, with limiting value one for the
#' multiplier at zero. This gives a tighter bound than the multiplier
#' in Lee (in press, online supplement, equation D.5). The second bound
#' uses the divergence between the two Poisson distributions and
#' Pinsker's inequality (equation D.8 for the default scale).
#'
#' @return A data frame with one row per combination of `J` and `alpha`.
#'   The columns `lambda_exact` and `lambda_approx` give the conditional
#'   mean of \eqn{K_J-1} and its approximation \eqn{\alpha c_J}{alpha c_J}.
#'   `pois_raw` is the sum of squares above. The columns `pois_bound`
#'   and `lin_bound` bound the two errors, and `total_tv` is their sum
#'   capped at one. None of these columns measures the actual distance.
#'
#' @examples
#' grid <- compute_error_landscape(c(25, 50, 100), c(0.5, 1, 2, 5))
#' grid[grid$alpha == 1, c("J", "pois_bound", "lin_bound", "total_tv")]
#'
#' @seealso [DPprior_error_bounds()] for the marginal bound and reference.
#' @family diagnostics
#' @export
compute_error_landscape <- function(J_seq, alpha_seq, cJ_fun = log) {
  results <- expand.grid(J = J_seq, alpha = alpha_seq)

  results$lambda_exact <- mapply(function(J, alpha) {
    assert_valid_J(J)
    assert_positive(alpha, "alpha")
    .a1_shifted_mean(J, alpha)
  }, results$J, results$alpha)

  results$lambda_approx <- mapply(function(J, alpha) {
    cJ <- .a1_validate_cJ(cJ_fun(J))
    if (cJ > 0 && alpha > .Machine$double.xmax / cJ) Inf else alpha * cJ
  }, results$J, results$alpha)

  results$pois_raw <- mapply(function(J, alpha) {
    compute_poissonization_bound(J, alpha, raw = TRUE)
  }, results$J, results$alpha)

  results$pois_bound <- mapply(function(J, alpha) {
    compute_poissonization_bound(J, alpha, raw = FALSE)
  }, results$J, results$alpha)

  results$lin_bound <- mapply(function(J, alpha) {
    compute_linearization_bound(J, alpha, cJ_fun(J))
  }, results$J, results$alpha)

  results$total_tv <- mapply(function(J, alpha) {
    compute_total_tv_bound(J, alpha, cJ_fun(J))
  }, results$J, results$alpha)

  results
}
