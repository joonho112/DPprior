# =============================================================================
# Module 03: Conditional Moments of K_J | alpha
# =============================================================================
#
# This module provides numerically stable computation of the conditional mean
# and variance of K_J given alpha, where K_J is the number of occupied clusters
# induced by a Dirichlet process (DP) prior with concentration parameter alpha.
#
# Theory (Lee, 2026, Sections 2--3):
#   mu_J(alpha) = E[K_J | alpha] = alpha * (psi(alpha + J) - psi(alpha))
#   v_J(alpha)  = Var(K_J | alpha) =
#                   mu_J(alpha) - alpha^2 * (psi1(alpha) - psi1(alpha + J))
#
# where psi(·) is the digamma function and psi1(·) is the trigamma function.
#
# Numerical notes:
# - Differences of digamma/trigamma values lose accuracy at large alpha.
# - Hard-coded small-alpha limits create discontinuities and give incorrect
#   derivatives. All four quantities are therefore evaluated as finite sums of
#   stable positive/ratio terms over r = 1, ..., J - 1.
# - The supported package domain J <= 500 makes these O(J) sums inexpensive.
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Reference: Lee (2026), Sections 2--3
# =============================================================================


# =============================================================================
# Stable finite-sum primitives
# =============================================================================

# Evaluate one conditional-moment quantity without subtracting nearly equal
# special-function values. The ratio forms keep intermediate values in [0, 1]
# over the tested alpha domain and avoid squaring/cubing a large alpha.
.conditional_K_scalar <- function(J, alpha,
                                  quantity = c("mean", "var", "dmean", "dvar")) {
  quantity <- match.arg(quantity)

  if (J == 1L) {
    return(switch(quantity, mean = 1.0, var = 0.0,
                  dmean = 0.0, dvar = 0.0))
  }

  r <- seq_len(J - 1L)

  if (quantity == "mean") {
    # Sum the small side of each complement. The two branches are algebraically
    # identical: 1 + sum(alpha/(alpha+r)) = J - sum(r/(alpha+r)).
    if (alpha <= J) {
      return(1.0 + sum(alpha / (alpha + r)))
    }
    return(J - sum(r / (alpha + r)))
  }

  alpha_is_smaller <- alpha <= r
  ratio <- ifelse(alpha_is_smaller, alpha / r, r / alpha)

  if (quantity == "var") {
    # alpha*r/(alpha+r)^2 = x/(1+x)^2 for x=min/max.
    return(sum(ratio / (1.0 + ratio)^2))
  }

  if (quantity == "dmean") {
    # r/(alpha+r)^2, expressed without a large squared denominator.
    terms <- ifelse(
      alpha_is_smaller,
      1.0 / (r * (1.0 + ratio)^2),
      ratio / (alpha * (1.0 + ratio)^2)
    )
    return(sum(terms))
  }

  # r*(r-alpha)/(alpha+r)^3. This tends to 1/r as alpha -> 0+
  # and may be positive or negative away from the limit.
  terms <- ifelse(
    alpha_is_smaller,
    (1.0 - ratio) / (r * (1.0 + ratio)^3),
    ratio * (ratio - 1.0) / (alpha * (1.0 + ratio)^3)
  )
  sum(terms)
}

.conditional_K_vector <- function(J, alpha, quantity) {
  vapply(alpha, function(a) .conditional_K_scalar(J, a, quantity), numeric(1))
}


# =============================================================================
# Core Exported Functions
# =============================================================================

#' Expected number of occupied clusters at a fixed concentration
#'
#' Under a Dirichlet process prior, how many clusters do we expect
#' among `J` units if the concentration parameter is fixed at `alpha`?
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha One or more finite, positive concentration parameters.
#'
#' @return A numeric vector of conditional means, one for each value
#'   of `alpha` in the order supplied.
#'
#' @details
#' The first unit starts a cluster. Given \eqn{\alpha}{alpha}, unit \eqn{i}
#' starts a new cluster with probability \eqn{\alpha/(\alpha+i-1)}{alpha/(alpha+i-1)}.
#' Summing these probabilities gives the mean of the count \eqn{K_J},
#' \deqn{\mu_J(\alpha) = \sum_{i=1}^{J}\frac{\alpha}{\alpha+i-1}
#' = \alpha\{\psi(\alpha+J)-\psi(\alpha)\},}{mu_J(alpha) = sum(i=1,...,J) alpha/(alpha+i-1) = alpha * [psi(alpha+J)-psi(alpha)],}
#' where \eqn{\psi}{psi} is the digamma function.
#'
#' The mean approaches one as \eqn{\alpha}{alpha} approaches zero from above
#' and \eqn{J} as \eqn{\alpha}{alpha} increases without bound. When `J = 1`
#' the mean is always one.
#'
#' The function evaluates the sum directly. For `alpha <= J` it adds
#' the remaining probabilities to one. For larger values it subtracts
#' their complements from `J`. This avoids subtracting nearly equal
#' digamma values and does not require a cutoff near zero.
#'
#' @examples
#' # How does the expected number of clusters change for the same 50 sites?
#' alpha <- c(0.5, 1, 2, 5)
#' data.frame(alpha, mean = mean_K_given_alpha(50, alpha))
#' mean_K_given_alpha(50, c(1e-10, 1e6))
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
mean_K_given_alpha <- function(J, alpha) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")

  alpha <- as.numeric(alpha)
  out <- .conditional_K_vector(J, alpha, "mean")

  out
}


#' Variance of the number of occupied clusters at a fixed concentration
#'
#' Compute the variance of the cluster count \eqn{K_J} under a
#' Dirichlet process prior with concentration parameter `alpha`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha One or more finite, positive concentration parameters.
#'
#' @return A numeric vector of conditional variances, one for each
#'   value of `alpha` in the order supplied.
#'
#' @details
#' At fixed \eqn{\alpha}{alpha}, the indicators that successive units start
#' new clusters are independent. Summing their variances gives
#' \deqn{v_J(\alpha) = \sum_{i=1}^{J}\frac{\alpha(i-1)}{(\alpha+i-1)^2}
#' = \mu_J(\alpha)-\alpha^2\{\psi_1(\alpha)-\psi_1(\alpha+J)\},}{v_J(alpha) = sum(i=1,...,J) alpha*(i-1)/(alpha+i-1)^2 = mu_J(alpha) - alpha^2 * [psi_1(alpha)-psi_1(alpha+J)],}
#' where \eqn{\mu_J(\alpha)}{mu_J(alpha)} is the conditional mean and \eqn{\psi_1}{psi_1}
#' is the trigamma function. The calculation uses nonnegative ratios
#' in the sum to avoid losing precision at small or large `alpha`.
#'
#' The variance is less than the conditional mean. It is positive
#' for `J > 1` and zero for `J = 1`. It approaches zero both as
#' \eqn{\alpha}{alpha} approaches zero from above and as it increases without
#' bound. When \eqn{\alpha}{alpha} is random, the variation in the conditional
#' mean also contributes to the variance. See [exact_K_moments()].
#'
#' @examples
#' alpha <- c(0.5, 1, 2, 5)
#' v <- var_K_given_alpha(50, alpha)
#' v
#' v < mean_K_given_alpha(50, alpha)
#' var_K_given_alpha(1, alpha)
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
var_K_given_alpha <- function(J, alpha) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")

  alpha <- as.numeric(alpha)
  out <- .conditional_K_vector(J, alpha, "var")

  out
}


# =============================================================================
# Internal Functions (for Jacobian support)
# =============================================================================

#' Derivative of the mean cluster count with respect to concentration
#'
#' Differentiate the conditional mean \eqn{\mu_J(\alpha)=E(K_J\mid\alpha)}{mu_J(alpha)=E(K_J | alpha)}
#' with the number of units held fixed.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha One or more finite, positive concentrations.
#'
#' @return A numeric vector with one derivative per concentration.
#'   The derivative is zero for one unit and positive for larger designs.
#'
#' @details
#' Differentiating the mean gives
#' \deqn{\frac{d\mu_J}{d\alpha}=\psi(\alpha+J)-\psi(\alpha)
#' +\alpha\{\psi_1(\alpha+J)-\psi_1(\alpha)\},}{d mu_J/d alpha = psi(alpha+J) - psi(alpha) + alpha * [psi_1(alpha+J)-psi_1(alpha)],}
#' where \eqn{\psi}{psi} and \eqn{\psi_1}{psi_1} are the digamma and trigamma
#' functions. The calculation uses the equivalent sum
#' \eqn{\sum_{r=1}^{J-1}r/(\alpha+r)^2}{sum(r=1,...,J-1) r/(alpha+r)^2}. As \eqn{\alpha}{alpha} approaches
#' zero from above, the derivatives of both the conditional mean and
#' the conditional variance approach the harmonic sum \eqn{H_{J-1}}{H_(J-1)}.
#'
#' @examples
#' \dontrun{
#' J <- 50
#' alpha <- 2
#' eps <- 1e-6
#' fd <- (mean_K_given_alpha(J, alpha + eps) -
#'        mean_K_given_alpha(J, alpha - eps)) / (2 * eps)
#' abs(fd - DPprior:::dmean_dalpha(J, alpha)) < 1e-5
#' }
#' @keywords internal
dmean_dalpha <- function(J, alpha) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")

  alpha <- as.numeric(alpha)
  out <- .conditional_K_vector(J, alpha, "dmean")

  out
}


#' Derivative of the cluster count variance with respect to concentration
#'
#' Differentiate the conditional variance \eqn{v_J(\alpha)}{v_J(alpha)} with the
#' number of units held fixed.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha One or more finite, positive concentrations.
#'
#' @return A numeric vector with one derivative per concentration.
#'   For one unit the derivative is zero. For larger designs the sign
#'   depends on the concentration.
#'
#' @details
#' The function evaluates the derivative as a sum,
#' \deqn{\frac{dv_J}{d\alpha}=
#' \sum_{r=1}^{J-1}\frac{r(r-\alpha)}{(\alpha+r)^3}.}{d v_J/d alpha = sum(r=1,...,J-1) r*(r-alpha)/(alpha+r)^3.}
#'
#' @keywords internal
dvar_dalpha <- function(J, alpha) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")

  alpha <- as.numeric(alpha)
  out <- .conditional_K_vector(J, alpha, "dvar")

  out
}


# =============================================================================
# Convenience Functions
# =============================================================================

#' Mean and variance of the cluster count at a fixed concentration
#'
#' Compute both moments of the number of occupied clusters under a
#' Dirichlet process prior. Each value of `alpha` gives a separate
#' distribution for the same number of units.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha One or more finite, positive concentration parameters.
#'
#' @return For one value of `alpha`, a numeric vector with elements
#'   `mean` and `var`. For several values, a numeric matrix with these
#'   two column names and one row per value of `alpha` in input order.
#'
#' @examples
#' moments_K_given_alpha(50, 2)
#' alpha <- c(0.5, 1, 2, 5)
#' cbind(alpha, moments_K_given_alpha(50, alpha))
#'
#' @seealso [mean_K_given_alpha()] and [var_K_given_alpha()] give the
#'   formulas. Use [exact_K_moments()] for a Gamma prior on `alpha`.
#' @concept conditional_K
#' @family conditional counts
#' @export
moments_K_given_alpha <- function(J, alpha) {
  mu <- mean_K_given_alpha(J, alpha)
  v <- var_K_given_alpha(J, alpha)

  if (length(mu) == 1L) {
    return(c(mean = as.numeric(mu), var = as.numeric(v)))
  }

  out <- cbind(mean = as.numeric(mu), var = as.numeric(v))
  rownames(out) <- names(mu)
  out
}


#' Coefficient of variation of the conditional cluster count
#'
#' Divide the standard deviation of the number of occupied clusters
#' by its mean, holding the Dirichlet process concentration fixed.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha One or more finite, positive concentration parameters.
#'
#' @return A numeric vector of ratios, one per value of `alpha`.
#'   For `J = 1` each ratio is zero.
#'
#' @examples
#' alpha <- c(0.5, 1, 2)
#' cv_K_given_alpha(50, alpha)
#'
#' @seealso [dispersion_K_given_alpha()] uses the variance in the numerator.
#' @concept conditional_K
#' @family conditional counts
#' @export
cv_K_given_alpha <- function(J, alpha) {
  mu <- mean_K_given_alpha(J, alpha)
  v <- var_K_given_alpha(J, alpha)
  sqrt(v) / mu
}


#' Variance-to-mean ratio of the conditional cluster count
#'
#' Divide the variance of the number of occupied clusters by its
#' mean, holding the Dirichlet process concentration fixed. At any
#' fixed concentration the variance is smaller than the mean. This
#' inequality need not hold after averaging over a prior on `alpha`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha One or more finite, positive concentration parameters.
#'
#' @return A numeric vector of ratios in \eqn{[0,1)}, one per value
#'   of `alpha`. The ratio is zero for `J = 1`.
#'
#' @examples
#' dispersion_K_given_alpha(50, c(0.5, 1, 2))
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
dispersion_K_given_alpha <- function(J, alpha) {
  var_K_given_alpha(J, alpha) / mean_K_given_alpha(J, alpha)
}


#' Summarize the cluster count at one fixed concentration
#'
#' Compute the conditional count moments and the change in the
#' conditional mean per unit change in concentration.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#'
#' @return A list containing `J`, `alpha`, the conditional `mean`,
#'   variance `var`, standard deviation `sd` and the derivative
#'   `dmean_dalpha`. The ratios `cv` and `dispersion` divide the
#'   standard deviation and variance, respectively, by the mean.
#'
#' @examples
#' \dontrun{
#' s <- DPprior:::summary_K_given_alpha(50, 2)
#' s[c("mean", "var", "cv", "dispersion", "dmean_dalpha")]
#' }
#' @keywords internal
summary_K_given_alpha <- function(J, alpha) {
  if (length(alpha) != 1L) {
    stop("alpha must be a scalar for summary_K_given_alpha()", call. = FALSE)
  }

  mu <- mean_K_given_alpha(J, alpha)
  v <- var_K_given_alpha(J, alpha)

  list(
    J = J,
    alpha = alpha,
    mean = as.numeric(mu),
    var = as.numeric(v),
    sd = sqrt(as.numeric(v)),
    cv = sqrt(as.numeric(v)) / as.numeric(mu),
    dispersion = as.numeric(v) / as.numeric(mu),
    dmean_dalpha = as.numeric(dmean_dalpha(J, alpha))
  )
}


# =============================================================================
# Verification Functions (for development and testing)
# =============================================================================

#' Direct sum for the conditional mean of the cluster count
#'
#' Compute the mean from the individual terms to compare with
#' [mean_K_given_alpha()]. The first denominator can lose precision for small `alpha`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha Use one finite, positive concentration per call.
#'
#' @return A single sum, \eqn{\sum_{r=0}^{J-1}\alpha/(\alpha+r)}{sum(r=0,...,J-1) alpha/(alpha+r)}.
#'
#' @keywords internal
mean_K_given_alpha_sum <- function(J, alpha) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")
  sum(alpha / (alpha + seq_len(J) - 1))
}


#' Direct sum for the conditional variance of the cluster count
#'
#' Compute the variance from the individual terms to compare with
#' [var_K_given_alpha()]. Squaring the denominator can overflow for large `alpha`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha Use one finite, positive concentration per call.
#'
#' @return A single sum, \eqn{\sum_{r=0}^{J-1}\alpha r/(\alpha+r)^2}{sum(r=0,...,J-1) alpha*r/(alpha+r)^2}.
#'
#' @keywords internal
var_K_given_alpha_sum <- function(J, alpha) {
  assert_valid_J(J)
  assert_positive(alpha, "alpha")
  i_vals <- seq_len(J)
  sum(alpha * (i_vals - 1) / (alpha + i_vals - 1)^2)
}


#' Compare two evaluations of the conditional count moments
#'
#' Compare the stable finite sums in [mean_K_given_alpha()] and
#' [var_K_given_alpha()] with direct sums of the same terms. At
#' extreme concentrations the direct sums can lose precision.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha Use one finite, positive concentration per call.
#' @param tol Absolute tolerance for each moment. The default is `1e-10`.
#' @param verbose If `TRUE` (the default), print both absolute differences
#'   and the result of each comparison.
#'
#' @return A logical value, invisibly. Both absolute differences must
#'   be strictly less than `tol` for the check to return `TRUE`.
#'
#' @keywords internal
validate_moments_conditional <- function(J, alpha, tol = 1e-10, verbose = TRUE) {
  mean_poly <- mean_K_given_alpha(J, alpha)
  mean_sum <- mean_K_given_alpha_sum(J, alpha)
  var_poly <- var_K_given_alpha(J, alpha)
  var_sum <- var_K_given_alpha_sum(J, alpha)

  err_mean <- abs(mean_poly - mean_sum)
  err_var <- abs(var_poly - var_sum)

  pass_mean <- err_mean < tol
  pass_var <- err_var < tol
  all_pass <- pass_mean && pass_var

  if (verbose) {
    cat(sprintf("Validation (J=%d, alpha=%.2f):\n", J, alpha))
    cat(sprintf("  Mean error: %.2e [%s]\n", err_mean, if (pass_mean) "PASS" else "FAIL"))
    cat(sprintf("  Var error:  %.2e [%s]\n", err_var, if (pass_var) "PASS" else "FAIL"))
  }

  invisible(all_pass)
}


#' Check the conditional variance against the conditional mean
#'
#' For each specified Dirichlet process concentration, check that the
#' computed variance of the occupied cluster count is nonnegative and
#' less than its mean. With one unit the variance is zero.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha_values A vector of finite, positive concentrations to
#'   check. The default checks 0.1, 0.5, 1, 2, 5 and 10.
#' @param verbose If `TRUE` (the default), print the mean, variance,
#'   variance-to-mean ratio and result of each check.
#'
#' @return A single logical value, returned invisibly. It is `TRUE` if
#'   every comparison passes and `FALSE` otherwise. An empty vector
#'   runs no checks and returns `TRUE`.
#'
#' @examples
#' verify_underdispersion(50)
#' ok <- verify_underdispersion(1, c(0.1, 1, 10), verbose = FALSE)
#' ok
#'
#' @seealso [var_K_given_alpha()], [dispersion_K_given_alpha()]
#' @export
verify_underdispersion <- function(J, alpha_values = c(0.1, 0.5, 1, 2, 5, 10),
                                   verbose = TRUE) {
  all_pass <- TRUE

  if (verbose) {
    cat(sprintf("Underdispersion verification (J=%d):\n", J))
  }

  for (alpha in alpha_values) {
    mu <- mean_K_given_alpha(J, alpha)
    v <- var_K_given_alpha(J, alpha)
    ok <- (v >= 0) && (v < mu)
    all_pass <- all_pass && ok

    if (verbose) {
      status <- if (ok) "PASS" else "FAIL"
      cat(sprintf("  alpha=%5.2f: E[K]=%8.4f, Var(K)=%8.4f, D=%.4f [%s]\n",
                  alpha, mu, v, v / mu, status))
    }
  }

  invisible(all_pass)
}


#' Check the derivative of the conditional mean cluster count
#'
#' Compare the analytic derivative with the centered difference of
#' [mean_K_given_alpha()] at `alpha - eps` and `alpha + eps`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param eps Positive step size, by default `1e-6`. Choose it smaller
#'   than `alpha` so that both concentrations are positive.
#' @param tol Absolute tolerance for the difference. The default is `1e-5`.
#' @param verbose If `TRUE` (the default), print the derivatives, their
#'   absolute difference and the result.
#'
#' @return A logical value, invisibly. The check returns `TRUE` when
#'   the absolute difference is strictly less than `tol`.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_derivative(50, 2)
#' }
#' @keywords internal
verify_derivative <- function(J, alpha, eps = 1e-6, tol = 1e-5, verbose = TRUE) {
  deriv_analytic <- dmean_dalpha(J, alpha)
  deriv_fd <- (mean_K_given_alpha(J, alpha + eps) -
                 mean_K_given_alpha(J, alpha - eps)) / (2 * eps)

  err <- abs(deriv_analytic - deriv_fd)
  passed <- err < tol

  if (verbose) {
    cat(sprintf("Derivative verification (J=%d, alpha=%.2f):\n", J, alpha))
    cat(sprintf("  Analytic:    %.10f\n", deriv_analytic))
    cat(sprintf("  Finite diff: %.10f\n", deriv_fd))
    cat(sprintf("  Error:       %.2e [%s]\n", err, if (passed) "PASS" else "FAIL"))
  }

  invisible(passed)
}
