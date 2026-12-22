# =============================================================================
# Module 04: Conditional PMF of K_J | alpha (Antoniak Distribution)
# =============================================================================
#
# This module provides numerically stable computation of P(K_J = k | alpha)
# using the Antoniak distribution, which is derived from unsigned Stirling
# numbers of the first kind.
#
# Theory (Lee, 2026, Sections 2--3):
# ------------------------
# The exact PMF of K_J given alpha is:
#   P(K_J = k | alpha) = |s(J,k)| * alpha^k / (alpha)_J
#
# where:
#   - |s(J,k)| = unsigned Stirling number of first kind (count of permutations
#                of J elements with exactly k cycles)
#   - (alpha)_J = alpha * (alpha+1) * ... * (alpha+J-1) = Gamma(alpha+J)/Gamma(alpha)
#                 is the rising factorial (Pochhammer symbol)
#
# Log-Space Computation:
# ---------------------
# To avoid numerical overflow, we compute the Antoniak weights in log-space
# and normalize them with log-sum-exp over the mathematical support 1:J.
#
# Dependencies:
# -------------
# - Module 00: logsumexp, softmax functions
# - Module 01: compute_log_stirling for log|s(J,k)|
# - Module 03: mean_K_given_alpha, var_K_given_alpha for verification
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Reference: Lee (2026), Sections 2--3; Antoniak (1974)
# =============================================================================


# =============================================================================
# Internal Validation Helpers
# =============================================================================

#' Check the Stirling table for one cluster count distribution
#'
#' Check the table before using its row for `J` units. Entries in
#' row `J + 1` and columns 2 through `J + 1` must be finite. These
#' columns correspond to the possible counts 1 through `J`.
#'
#' @param J A previously validated number of units from 1 to 500.
#' @param logS A square numeric matrix from [compute_log_stirling()].
#'
#' @return `TRUE`, invisibly. A missing, nonsquare or undersized table
#'   or a nonfinite entry in the required part of the row raises an
#'   error. This check does not recompute the Stirling numbers.
#'
#' @keywords internal
.check_logS_size <- function(J, logS) {
  if (missing(logS)) {
    .dpprior_abort_invalid(
      "logS is required. Supply logS = compute_log_stirling(J).",
      c("dpprior_stirling_table_error", "dpprior_missing_error"),
      "logS", NULL, "compute_log_stirling(J)", "missing_logS"
    )
  }
  if (!is.matrix(logS) || !is.numeric(logS)) {
    .dpprior_abort_invalid(
      "logS must be a numeric matrix returned by compute_log_stirling()",
      c("dpprior_stirling_table_error", "dpprior_type_error"),
      "logS", logS, "numeric matrix", "type"
    )
  }
  if (nrow(logS) != ncol(logS)) {
    .dpprior_abort_invalid(
      "logS must be a square matrix returned by compute_log_stirling()",
      c("dpprior_stirling_table_error", "dpprior_dimension_error"),
      "logS", logS, "square matrix", "dimension"
    )
  }
  if (J + 1L > nrow(logS)) {
    .dpprior_abort_invalid(
      sprintf(
        "Stirling matrix too small: J=%d but matrix has J_max=%d",
        J, nrow(logS) - 1L
      ),
      c("dpprior_stirling_table_error", "dpprior_bounds_error"),
      "logS", logS, sprintf("table supporting J >= %d", J), "bounds"
    )
  }

  support_row <- logS[J + 1L, seq.int(2L, J + 1L)]
  if (anyNA(support_row) || any(!is.finite(support_row))) {
    .dpprior_abort_invalid(
      sprintf("logS row for J=%d must be finite on support k=1,...,J", J),
      c("dpprior_stirling_table_error", "dpprior_nonfinite_error"),
      "logS", logS, "finite support row", "nonfinite"
    )
  }
  invisible(TRUE)
}


# =============================================================================
# Rising Factorial (Pochhammer Symbol)
# =============================================================================

#' Logarithm of the rising factorial
#'
#' Compute the natural logarithm of the rising factorial (Pochhammer
#' symbol) \eqn{(\alpha)_J=\alpha(\alpha+1)\cdots(\alpha+J-1)}{(alpha)_J = alpha * (alpha+1) * ... * (alpha+J-1)}.
#'
#' @param alpha A single finite, positive concentration.
#' @param J Number of factors, an integer from 1 to 500.
#'
#' @return A single number, \eqn{\log\{(\alpha)_J\}}{log((alpha)_J)}.
#'
#' @details
#' The identity
#' \deqn{\log\{(\alpha)_J\}=\log\Gamma(\alpha+J)-\log\Gamma(\alpha)}{log((alpha)_J) = log Gamma(alpha+J) - log Gamma(alpha)}
#' can lose precision when evaluated by subtraction at large `alpha`.
#' Instead the calculation sums logarithms. For `alpha >= J` it
#' factors `alpha` out of each term and uses `log1p(r / alpha)` for
#' `r` from 1 to `J - 1`. Otherwise it factors out `r` and uses
#' `log1p(alpha / r)`. A single factor gives `log(alpha)`.
#'
#' @examples
#' \dontrun{
#' exp(DPprior:::log_rising_factorial(2, 3))  # 2 * 3 * 4
#' exp(DPprior:::log_rising_factorial(1, 5))
#' factorial(5)
#' }
#' @keywords internal
log_rising_factorial <- function(alpha, J) {
  assert_valid_J(J)
  alpha <- .dpprior_validate_scalar(
    alpha, "alpha", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_concentration_error"
  )
  J <- as.integer(J)

  if (J == 1L) {
    return(log(alpha))
  }

  r <- seq_len(J - 1L)
  if (alpha >= J) {
    return(J * log(alpha) + sum(log1p(r / alpha)))
  }

  log(alpha) + sum(log(r) + log1p(alpha / r))
}


# =============================================================================
# Log-PMF Computation
# =============================================================================

#' Log probabilities of the cluster count at a fixed concentration
#'
#' Compute the natural logarithm of the probability of each possible
#' number of occupied clusters. The log probabilities remain useful
#' when a probability is too small to represent on its original scale.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive Dirichlet process concentration.
#' @param logS The matrix returned by [compute_log_stirling()] for `J`
#'   or a larger number of units.
#'
#' @return A numeric vector of length `J + 1`. Element `k + 1` gives
#'   \eqn{\log P(K_J=k\mid\alpha)}{log P(K_J=k | alpha)}. At least one cluster is occupied,
#'   so the first element, for zero clusters, is `-Inf`.
#'
#' @details
#' For \eqn{k=1,\ldots,J}{k=1,...,J}, the Antoniak distribution gives
#' \deqn{\log P(K_J=k\mid\alpha) =
#' \log |s(J,k)| + k\log\alpha - \log\{(\alpha)_J\},}{log P(K_J=k | alpha) = log |s(J,k)| + k * log(alpha) - log((alpha)_J),}
#' where \eqn{|s(J,k)|} is an unsigned Stirling number of the first
#' kind and \eqn{(\alpha)_J}{(alpha)_J} is the rising factorial.
#'
#' The first two terms give the log weights. The function uses the
#' log-sum-exp formula to normalize them over counts from 1 to `J`.
#' This avoids overflow at large `J` and the loss of precision from
#' subtracting two log gamma values at large `alpha`.
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' lp <- log_pmf_K_given_alpha(50, 1e-8, logS)
#' # Zero clusters are impossible. Fifty are possible but very unlikely.
#' lp[c(1, 51)]
#' exp(lp[c(1, 51)])
#' sum(exp(lp))
#'
#' @seealso [compute_log_stirling()]
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
log_pmf_K_given_alpha <- function(J, alpha, logS) {
  # Input validation
  assert_valid_J(J)
  alpha <- .dpprior_validate_scalar(
    alpha, "alpha", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_concentration_error"
  )
  .check_logS_size(J, logS)

  J <- as.integer(J)
  log_alpha <- log(alpha)

  # The common Antoniak normalizer can be eliminated by normalizing the
  # finite log-weights directly. J <= .MAX_J_DEFAULT keeps k*log(alpha)
  # finite for every accepted finite double alpha.
  k <- seq_len(J)
  log_weight <- logS[J + 1L, k + 1L] + k * log_alpha
  if (any(!is.finite(log_weight))) {
    .dpprior_abort_invalid(
      "conditional log-PMF weights must be finite on support k=1,...,J",
      c("dpprior_conditional_pmf_error", "dpprior_nonfinite_error"),
      "alpha", alpha, "finite conditional log-PMF weights", "nonfinite"
    )
  }

  log_normalizer <- logsumexp_vec(log_weight)
  if (!is.finite(log_normalizer)) {
    .dpprior_abort_invalid(
      "conditional log-PMF normalizer must be finite",
      c("dpprior_conditional_pmf_error", "dpprior_nonfinite_error"),
      "alpha", alpha, "finite log normalizer", "nonfinite"
    )
  }

  c(-Inf, log_weight - log_normalizer)
}


# =============================================================================
# Normalized PMF
# =============================================================================

#' Probabilities of the cluster count at a fixed concentration
#'
#' Compute the probability of each number of occupied clusters among
#' `J` units under a Dirichlet process prior with fixed `alpha`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive Dirichlet process concentration.
#' @param logS The matrix returned by [compute_log_stirling()] for `J`
#'   or a larger number of units.
#' @param normalize If `TRUE` (the default), divide the probabilities
#'   by their sum after exponentiating the log probabilities. If `FALSE`,
#'   skip this final adjustment. In both cases the log probabilities
#'   have already been normalized.
#'
#' @return A numeric vector of length `J + 1` that sums to one up to
#'   rounding error. Element `k + 1` gives \eqn{P(K_J=k\mid\alpha)}{P(K_J=k | alpha)}.
#'   The first element is zero because at least one cluster is occupied.
#'
#' @details
#' The Antoniak distribution gives the probability of \eqn{k} clusters
#' for \eqn{k=1,\ldots,J}{k=1,...,J},
#' \deqn{P(K_J=k\mid\alpha) = |s(J,k)|\frac{\alpha^k}{(\alpha)_J},}{P(K_J=k | alpha) = |s(J,k)| * alpha^k / (alpha)_J,}
#' where \eqn{|s(J,k)|} is an unsigned Stirling number of the first
#' kind and \eqn{(\alpha)_J=\alpha(\alpha+1)\cdots(\alpha+J-1)}{(alpha)_J = alpha * (alpha+1) * ... * (alpha+J-1)} is
#' the rising factorial.
#'
#' As \eqn{\alpha}{alpha} approaches zero from above, the probability of a
#' single cluster approaches one. As \eqn{\alpha}{alpha} increases without
#' bound, the probability of `J` distinct clusters approaches one.
#' Every count from one to `J` has positive probability for finite
#' positive `alpha`. A very small probability may round to zero.
#' Use [log_pmf_K_given_alpha()] to examine such probabilities.
#'
#' @examples
#' J <- 50
#' logS <- compute_log_stirling(J)
#' mass <- pmf_K_given_alpha(J, alpha = 2, logS = logS)
#' mass[5 + 1]  # Probability of exactly five occupied clusters
#'
#' # Compare moments computed from the probabilities with the finite sums.
#' k <- 0:J
#' mu <- sum(k * mass)
#' c(mean = mu, var = sum((k - mu)^2 * mass))
#' moments_K_given_alpha(J, 2)
#'
#' @seealso [mode_K_given_alpha()], [cdf_K_given_alpha()],
#'   [quantile_K_given_alpha()]. Use [pmf_K_marginal()] for a Gamma
#'   prior on `alpha`.
#'
#' @references
#' Antoniak, C. E. (1974). Mixtures of Dirichlet Processes with Applications
#' to Bayesian Nonparametric Problems. \emph{The Annals of Statistics},
#' 2(6), 1152-1174.
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
pmf_K_given_alpha <- function(J, alpha, logS, normalize = TRUE) {
  normalize <- .dpprior_validate_control(
    normalize, "normalize", type = "logical"
  )
  log_pmf <- log_pmf_K_given_alpha(J, alpha, logS)
  probability <- exp(log_pmf)
  probability[1L] <- 0

  if (normalize) {
    support_total <- sum(probability[-1L])
    if (!is.finite(support_total) || support_total <= 0) {
      .dpprior_abort_invalid(
        "conditional PMF must have finite positive support mass",
        c("dpprior_conditional_pmf_error", "dpprior_pmf_mass_error"),
        "alpha", alpha, "finite positive support mass", "zero_mass"
      )
    }
    probability[-1L] <- probability[-1L] / support_total
  }

  .dpprior_validate_pmf(
    probability, "conditional_pmf", expected_length = length(log_pmf)
  )
}


# =============================================================================
# Distribution Summary Functions
# =============================================================================

#' Most probable cluster count at a fixed concentration
#'
#' Find the number of occupied clusters with the largest conditional
#' probability under a Dirichlet process prior.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive Dirichlet process concentration.
#' @param logS The matrix returned by [compute_log_stirling()] for `J`
#'   or a larger number of units.
#'
#' @return One integer between 1 and `J`. If several counts have the
#'   same largest computed probability, the function returns the
#'   smallest of them.
#'
#' @examples
#' # With two units and alpha = 1, one and two clusters are equally likely.
#' logS <- compute_log_stirling(2)
#' pmf_K_given_alpha(2, 1, logS)
#' mode_K_given_alpha(2, 1, logS)
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
mode_K_given_alpha <- function(J, alpha, logS) {
  pmf <- pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)
  as.integer(which.max(pmf) - 1L)
}


#' Cumulative probabilities of the cluster count at a fixed concentration
#'
#' Compute the probability of at most \eqn{k} occupied clusters under a
#' Dirichlet process prior for each count from zero through `J`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive Dirichlet process concentration.
#' @param logS The matrix returned by [compute_log_stirling()] for `J`
#'   or a larger number of units.
#'
#' @return A nondecreasing numeric vector of length `J + 1`. Element
#'   `k + 1` gives \eqn{P(K_J\leq k\mid\alpha)}{P(K_J <= k | alpha)}. The first element is
#'   zero and the last is one.
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' cdf <- cdf_K_given_alpha(50, 2, logS)
#' mass <- pmf_K_given_alpha(50, 2, logS)
#' # Two ways to find the probability of at most five clusters.
#' cdf[5 + 1]
#' sum(mass[1:6])
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
cdf_K_given_alpha <- function(J, alpha, logS) {
  pmf <- pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)
  support_cdf <- cumsum(pmf[-1L])
  total <- support_cdf[length(support_cdf)]
  support_cdf <- support_cdf / total
  support_cdf[length(support_cdf)] <- 1
  c(0, support_cdf)
}


#' Quantiles of the cluster count at a fixed concentration
#'
#' Find the smallest number of occupied clusters \eqn{k} from one
#' through `J` for which \eqn{P(K_J\leq k\mid\alpha)\geq p}{P(K_J <= k | alpha) >= p}. The
#' median corresponds to `p = 0.5`.
#'
#' @param p One or more probabilities between zero and one, inclusive.
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive Dirichlet process concentration.
#' @param logS The matrix returned by [compute_log_stirling()] for `J`
#'   or a larger number of units.
#'
#' @return An integer vector with one count for each probability, in
#'   the order supplied. For `p = 0` the answer is one, the smallest
#'   possible count. For `p = 1` it is `J`, even if a cumulative
#'   probability rounded to one at a smaller count.
#'
#' @examples
#' logS <- compute_log_stirling(50)
#' quantile_K_given_alpha(c(0, 0.25, 0.5, 0.75, 1), 50, 2, logS)
#' # The median is the first count with cumulative probability at least 0.5.
#' k <- quantile_K_given_alpha(0.5, 50, 2, logS)
#' cdf <- cdf_K_given_alpha(50, 2, logS)
#' c(below = cdf[k], through = cdf[k + 1])
#'
#' @concept conditional_K
#' @family conditional counts
#' @export
quantile_K_given_alpha <- function(p, J, alpha, logS) {
  p <- .dpprior_validate_probability(p, "p", scalar = FALSE)
  assert_valid_J(J)
  J <- as.integer(J)
  cdf <- cdf_K_given_alpha(J, alpha, logS)

  # Internal function to find quantile for a single p
  qfun <- function(pp) {
    if (pp == 0) {
      return(1L)
    }
    if (pp == 1) {
      return(J)
    }

    # cdf[-1] is indexed by the mathematical support k=1,...,J.
    idx <- which(cdf[-1L] >= pp)[1L]
    if (is.na(idx)) {
      .dpprior_abort_invalid(
        "conditional quantile inversion failed for a valid probability",
        c("dpprior_conditional_pmf_error", "dpprior_numerical_error"),
        "p", pp, "invertible conditional CDF", "inversion"
      )
    }
    as.integer(idx)
  }

  # Handle both scalar and vector inputs
  if (length(p) == 1L) {
    qfun(p)
  } else {
    vapply(p, qfun, integer(1))
  }
}


# =============================================================================
# Moments from PMF (for verification)
# =============================================================================

#' Conditional mean from the cluster count probabilities
#'
#' Weight each count by its conditional probability.
#' The probabilities from [pmf_K_given_alpha()] correspond to counts
#' `0:J`. The first probability is zero.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param logS The matrix from [compute_log_stirling()] for `J` or a
#'   larger number of units.
#'
#' @return One conditional mean, \eqn{E(K_J\mid\alpha)}{E(K_J | alpha)}.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' c(probabilities = DPprior:::mean_K_from_pmf(50, 2, logS),
#'   finite_sum = mean_K_given_alpha(50, 2))
#' }
#' @keywords internal
mean_K_from_pmf <- function(J, alpha, logS) {
  pmf <- pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)
  k_vals <- 0:J
  sum(k_vals * pmf)
}


#' Conditional variance from the cluster count probabilities
#'
#' Weight each squared deviation from the conditional mean by its
#' probability.
#' The probabilities from [pmf_K_given_alpha()] correspond to counts
#' `0:J`. The first probability is zero.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param logS The matrix from [compute_log_stirling()] for `J` or a
#'   larger number of units.
#'
#' @return One conditional variance, \eqn{\mathrm{Var}(K_J\mid\alpha)}{Var(K_J | alpha)}.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' c(probabilities = DPprior:::var_K_from_pmf(50, 2, logS),
#'   finite_sum = var_K_given_alpha(50, 2))
#' }
#' @keywords internal
var_K_from_pmf <- function(J, alpha, logS) {
  pmf <- pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)
  k_vals <- 0:J
  mean_k <- sum(k_vals * pmf)
  sum((k_vals - mean_k)^2 * pmf)
}


# =============================================================================
# Comprehensive Summary
# =============================================================================

#' Summarize the cluster count distribution at a fixed concentration
#'
#' Compute the moments and quantiles from the conditional probabilities
#' of the number of occupied clusters.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param logS The matrix from [compute_log_stirling()] for `J` or a
#'   larger number of units.
#'
#' @return A list with `J` and `alpha`, the conditional `mean`, `var`
#'   and `sd`, the `mode`, `median` and the three `quantiles` named
#'   `q25`, `q50` and `q75`. A tie for the mode gives the smaller count.
#'   Element `k + 1` of `pmf` gives the probability of exactly `k`
#'   clusters. The same element of `cdf` gives the probability of at
#'   most `k` clusters. Both vectors start with zero.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' s <- DPprior:::summary_pmf_K_given_alpha(50, 2, logS)
#' s[c("mean", "var", "mode", "quantiles")]
#' k <- s$median
#' c(below = s$cdf[k], through = s$cdf[k + 1])
#' }
#' @keywords internal
summary_pmf_K_given_alpha <- function(J, alpha, logS) {
  pmf <- pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)
  cdf <- cdf_K_given_alpha(J, alpha, logS)
  k_vals <- 0:J

  mean_k <- sum(k_vals * pmf)
  var_k <- sum((k_vals - mean_k)^2 * pmf)

  list(
    J = J,
    alpha = alpha,
    mean = mean_k,
    var = var_k,
    sd = sqrt(var_k),
    mode = as.integer(which.max(pmf) - 1L),
    median = quantile_K_given_alpha(0.5, J, alpha, logS),
    quantiles = c(
      q25 = quantile_K_given_alpha(0.25, J, alpha, logS),
      q50 = quantile_K_given_alpha(0.50, J, alpha, logS),
      q75 = quantile_K_given_alpha(0.75, J, alpha, logS)
    ),
    pmf = pmf,
    cdf = cdf
  )
}


# =============================================================================
# Verification Functions
# =============================================================================

#' Compare two calculations of the conditional count moments
#'
#' Compare the mean and variance from the count probabilities with
#' the finite sums in [mean_K_given_alpha()] and [var_K_given_alpha()].
#' The printed labels `digamma` and `trigamma` refer to equivalent
#' formulas for these sums.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param logS The matrix from [compute_log_stirling()] for `J` or a
#'   larger number of units.
#' @param tol Absolute tolerance for each moment. The default is `1e-8`.
#' @param verbose If `TRUE` (the default), print both comparisons.
#'
#' @return A logical value, invisibly. Both absolute differences must
#'   be strictly less than `tol` for the check to return `TRUE`.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(50)
#' DPprior:::verify_pmf_moments(50, 2, logS)
#' }
#' @keywords internal
verify_pmf_moments <- function(J, alpha, logS, tol = 1e-8, verbose = TRUE) {
  # Moments from PMF
  mean_pmf <- mean_K_from_pmf(J, alpha, logS)
  var_pmf <- var_K_from_pmf(J, alpha, logS)

  # Moments from closed-form (Module 03)
  mean_cf <- mean_K_given_alpha(J, alpha)
  var_cf <- var_K_given_alpha(J, alpha)

  # Errors
  err_mean <- abs(mean_pmf - mean_cf)
  err_var <- abs(var_pmf - var_cf)

  pass_mean <- err_mean < tol
  pass_var <- err_var < tol
  all_pass <- pass_mean && pass_var

  if (isTRUE(verbose)) {
    cat(sprintf("PMF-Moments Verification (J=%d, alpha=%.2f):\n", J, alpha))
    cat(sprintf("  Mean: PMF=%.8f, digamma=%.8f, error=%.2e [%s]\n",
                mean_pmf, mean_cf, err_mean,
                if (pass_mean) "PASS" else "FAIL"))
    cat(sprintf("  Var:  PMF=%.8f, trigamma=%.8f, error=%.2e [%s]\n",
                var_pmf, var_cf, err_var,
                if (pass_var) "PASS" else "FAIL"))
    cat(sprintf("  Overall: %s\n", if (all_pass) "PASS" else "FAIL"))
  }

  invisible(all_pass)
}


#' Check the sum of the conditional cluster count probabilities
#'
#' Sum the probabilities returned by [pmf_K_given_alpha()] after its
#' final normalization on the probability scale.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param logS The matrix from [compute_log_stirling()] for `J` or a
#'   larger number of units.
#' @param tol Absolute tolerance for the sum. The default is `1e-10`.
#' @param verbose If `TRUE` (the default), print the sum and result.
#'
#' @return A logical value, invisibly. The check returns `TRUE` if the
#'   absolute difference between the sum and one is less than `tol`.
#'
#' @keywords internal
verify_pmf_normalization <- function(J, alpha, logS, tol = 1e-10, verbose = TRUE) {
  pmf <- pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)
  total <- sum(pmf)

  passed <- abs(total - 1.0) < tol

  if (isTRUE(verbose)) {
    cat(sprintf("PMF Normalization (J=%d, alpha=%.2f):\n", J, alpha))
    cat(sprintf("  Sum = %.12f (expected 1.0) [%s]\n",
                total, if (passed) "PASS" else "FAIL"))
  }

  invisible(passed)
}


#' Check the probability assigned to zero occupied clusters
#'
#' With at least one unit, the count cannot be zero. Check the first
#' entry in the conditional probability vector, which represents this
#' impossible count.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param logS The matrix from [compute_log_stirling()] for `J` or a
#'   larger number of units.
#' @param tol Tolerance for the first entry. The default is `1e-15`.
#' @param verbose If `TRUE` (the default), print the entry and result.
#'
#' @return A logical value, invisibly. The check returns `TRUE` when
#'   the first probability is strictly less than `tol`.
#'
#' @keywords internal
verify_zero_probability <- function(J, alpha, logS, tol = 1e-15, verbose = TRUE) {
  pmf <- pmf_K_given_alpha(J, alpha, logS, normalize = TRUE)

  passed <- pmf[1] < tol

  if (isTRUE(verbose)) {
    cat(sprintf("Zero Probability (J=%d, alpha=%.2f):\n", J, alpha))
    cat(sprintf("  P(K=0) = %.2e (expected 0) [%s]\n",
                pmf[1], if (passed) "PASS" else "FAIL"))
  }

  invisible(passed)
}


#' Check consecutive cumulative probabilities and the final value
#'
#' Check that the conditional cumulative probabilities for `0:J` do
#' not decrease beyond the tolerance and that the final probability
#' is close to one. The printed label `CDF[J]` refers to the count
#' `J`, stored at position `J + 1`.
#'
#' @param J Number of units to cluster, an integer from 1 to 500.
#' @param alpha A single finite, positive concentration.
#' @param logS The matrix from [compute_log_stirling()] for `J` or a
#'   larger number of units.
#' @param tol Absolute tolerance for both tests. The default is `1e-10`.
#' @param verbose If `TRUE` (the default), print the smallest increment,
#'   the final probability and both test results.
#'
#' @return A logical value, invisibly. The check returns `TRUE` if
#'   every increment is at least `-tol` and the final value differs
#'   from one by strictly less than `tol`.
#'
#' @keywords internal
verify_cdf_properties <- function(J, alpha, logS, tol = 1e-10, verbose = TRUE) {
  cdf <- cdf_K_given_alpha(J, alpha, logS)

  # Check monotonicity (allow small negative due to numerical errors)
  diffs <- diff(cdf)
  monotone <- all(diffs >= -tol)

  # Check final value
  final_ok <- abs(cdf[length(cdf)] - 1.0) < tol

  all_pass <- monotone && final_ok

  if (isTRUE(verbose)) {
    cat(sprintf("CDF Properties (J=%d, alpha=%.2f):\n", J, alpha))
    cat(sprintf("  Monotonicity: min(diff) = %.2e [%s]\n",
                min(diffs), if (monotone) "PASS" else "FAIL"))
    cat(sprintf("  CDF[J] = %.12f (expected 1.0) [%s]\n",
                cdf[length(cdf)], if (final_ok) "PASS" else "FAIL"))
    cat(sprintf("  Overall: %s\n", if (all_pass) "PASS" else "FAIL"))
  }

  invisible(all_pass)
}


#' Check the conditional count distribution over a grid
#'
#' For each combination of design size and concentration, check the
#' sum of the probabilities, the probability of zero clusters, the
#' first two moments and the cumulative probabilities. A failed check
#' skips the remaining comparisons for that combination.
#'
#' @param J_values One or more integer design sizes from 1 to 500.
#'   The default checks 10, 50 and 100 units. A single Stirling table
#'   for the largest design serves all the comparisons.
#' @param alpha_values Finite, positive concentrations to check. The
#'   default checks 0.5, 1, 2 and 5.
#' @param verbose If `TRUE` (the default), print the results for each
#'   combination and the overall result.
#'
#' @return A single logical value, invisibly. If every combination
#'   passes, the result is `TRUE`. An empty concentration vector runs
#'   no comparisons and also gives `TRUE`.
#'
#' @examples
#' \dontrun{
#' DPprior:::verify_pmf_all()
#' }
#' @keywords internal
verify_pmf_all <- function(J_values = c(10, 50, 100),
                           alpha_values = c(0.5, 1.0, 2.0, 5.0),
                           verbose = TRUE) {
  # Pre-compute Stirling numbers
  J_max <- max(J_values)
  logS <- compute_log_stirling(J_max)

  all_pass <- TRUE

  for (J in J_values) {
    for (alpha in alpha_values) {
      if (isTRUE(verbose)) {
        cat(sprintf("\n%s\n", strrep("=", 60)))
        cat(sprintf("Test case: J=%d, alpha=%.2f\n", J, alpha))
        cat(sprintf("%s\n", strrep("=", 60)))
      }

      pass <- TRUE
      pass <- pass && verify_pmf_normalization(J, alpha, logS, verbose = verbose)
      pass <- pass && verify_zero_probability(J, alpha, logS, verbose = verbose)
      pass <- pass && verify_pmf_moments(J, alpha, logS, verbose = verbose)
      pass <- pass && verify_cdf_properties(J, alpha, logS, verbose = verbose)

      all_pass <- all_pass && pass
    }
  }

  if (isTRUE(verbose)) {
    cat(sprintf("\n%s\n", strrep("=", 60)))
    cat(sprintf("Overall: %s\n", if (all_pass) "ALL TESTS PASSED" else "SOME TESTS FAILED"))
    cat(sprintf("%s\n", strrep("=", 60)))
  }

  invisible(all_pass)
}
