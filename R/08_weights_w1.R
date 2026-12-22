# =============================================================================
# Module 08: First Size-Biased Weight and Largest-Weight Diagnostics
# =============================================================================
#
# This module implements the closed-form distribution of W_SB, the first
# stick-breaking weight in the size-biased GEM(α) representation, and a
# separate diagnostic for W_max, the largest ranked population weight.
#
# Key Results (Lee, 2026, Section 4; Vicentini & Jermyn, 2025):
#   Conditional: w₁ | α ~ Beta(1, α)
#   Unconditional CDF: F(x | a, b) = 1 - (b / (b - log(1-x)))^a
#   Quantile: Q(u | a, b) = 1 - exp(b × [1 - (1-u)^{-1/a}])
#   Density: p(x | a, b) = a × b^a / [(1-x) × (b - log(1-x))^{a+1}]
#
# Numerical Notes:
#   - Uses log1p/expm1 for stability near x ~ 0 and x ~ 1
#   - Boundary behavior handled explicitly:
#       CDF: x<=0 -> 0, x>=1 -> 1
#       Survival: t<=0 -> 1, t>=1 -> 0
#       Density: outside (0,1) -> 0 (or -Inf on log-scale)
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Dependencies: Module 00 (constants.R), Module 02 (quadrature.R)
# =============================================================================


# =============================================================================
# CDF Function
# =============================================================================

# Stable log(1 + numerator / denominator) for non-negative numerator and a
# positive denominator. Forming the ratio first can overflow for valid
# subnormal Gamma rates even though the logarithm and final probability are
# representable.
.w1_log1p_positive_ratio <- function(numerator, denominator) {
  log_ratio <- log(numerator) - log(denominator)
  out <- numeric(length(log_ratio))
  numerator_dominates <- log_ratio > 0
  out[numerator_dominates] <- log_ratio[numerator_dominates] +
    log1p(exp(-log_ratio[numerator_dominates]))
  out[!numerator_dominates] <- log1p(exp(log_ratio[!numerator_dominates]))
  out
}

#' Distribution function of the first size-biased weight
#'
#' Find the prior probability that a randomly drawn unit belongs to
#' a component with population weight at most `x`.
#'
#' @param x Numeric vector of weight cutoffs.
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter \eqn{\alpha}{alpha}.
#'
#' @details
#' Given the population weights, a random unit belongs to each component
#' with probability equal to that component's weight. The weight of its
#' component, \eqn{W_{\mathrm{SB}}}{W_SB}, has the same distribution as the
#' first stick-breaking weight in size-biased (GEM) order. The component
#' need not be the largest. Its population weight can also differ from
#' its observed share in a finite sample (Lee, in press, supplement E).
#'
#' Given \eqn{\alpha}{alpha}, the first weight has a
#' \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)} distribution. Averaging over the
#' Gamma prior gives, for \eqn{0 < x < 1},
#' \deqn{F(x) = 1 - \left(\frac{b}{b-\log(1-x)}\right)^a.}{F(x) = 1 - (b/(b-log(1-x)))^a.}
#' The calculation uses `log1p` and `expm1` to retain precision near zero.
#'
#' @return A numeric vector of the same length as `x`. The probability
#'   is zero at and below zero and one at and above one. Missing
#'   cutoffs give `NA`.
#'
#' @examples
#' cdf_w1(c(0.3, 0.5, 0.9), a = 2, b = 1)
#' cdf_w1(c(0.3, 0.5, 0.9), a = 1.6, b = 1.22)
#'
#' @seealso [quantile_w1()], [density_w1()], [prob_w1_exceeds()],
#'   [prob_wmax_exceeds()] for the largest population weight.
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' Vicentini, C. and Jermyn, I. H. (2025). Prior selection for the precision
#' parameter of Dirichlet process mixtures.
#' \href{https://arxiv.org/abs/2502.00864}{Preprint, arXiv:2502.00864}.
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
cdf_w1 <- function(x, a, b) {
  # Input validation
  .dpprior_validate_plain_vector(x, "x", "dpprior_weight_input_error")
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )

  # Initialize output with NA
  out <- rep(NA_real_, length(x))

  # Handle boundaries explicitly
  out[x <= 0] <- 0
  out[x >= 1] <- 1

  # Identify valid interior points

  idx <- which(is.finite(x) & x > 0 & x < 1)
  if (length(idx) == 0L) {
    return(out)
  }

  xx <- x[idx]

  # Numerically stable computation using log1p and expm1
  # log(1-x) via log1p for stability when x is small
  log1m <- log1p(-xx)        # log(1-x) <= 0
  # Stable log survival without subtracting nearly equal logarithms.
  log_surv <- -a * .w1_log1p_positive_ratio(-log1m, b)

  # CDF = 1 - exp(log_surv) via expm1 for stability when CDF is near 0
  out[idx] <- -expm1(log_surv)

  out
}


# =============================================================================
# Quantile Function
# =============================================================================

#' Quantiles of the first size-biased weight
#'
#' Find the population weight below which the component of a randomly
#' drawn unit falls with probability `u`. The calculation averages over
#' the Gamma prior for the concentration parameter.
#'
#' @param u One or more finite probabilities from zero to one, inclusive.
#' @param a,b Positive, finite Gamma shape and rate, respectively.
#'
#' @details
#' Inverting [cdf_w1()] for \eqn{0 < u < 1} gives
#' \deqn{Q(u) = 1 - \exp\left(b\left[1-(1-u)^{-1/a}\right]\right).}{Q(u) = 1 - exp(b * [1-(1-u)^(-1/a)]).}
#' The calculation uses logarithms to avoid overflow. At high
#' probabilities, especially for `a < 1`, a quantile can round to one
#' even when `u` is below one.
#'
#' @return A numeric vector of the same length as `u`. The endpoints
#'   zero and one give zero and one, respectively. Probabilities outside
#'   this range raise an error.
#'
#' @examples
#' p <- c(0.5, 0.9)
#' q <- quantile_w1(p, a = 2, b = 1)
#' round(q, 3)                   # 0.339 and 0.885
#' cdf_w1(q, a = 2, b = 1)      # Recover the two probabilities
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
quantile_w1 <- function(u, a, b) {
  # Input validation
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  assert_probability(u, "u")

  # Initialize output with NA
  out <- rep(NA_real_, length(u))

  # Handle boundaries explicitly
  out[u <= 0] <- 0
  out[u >= 1] <- 1

  # Identify valid interior points
  idx <- which(is.finite(u) & u > 0 & u < 1)
  if (length(idx) == 0L) {
    return(out)
  }

  uu <- u[idx]

  # Let L = -log(1-u)/a.  Evaluate log{b[exp(L)-1]} without first
  # forming exp(L): exp(L) can overflow even when multiplication by a tiny b
  # brings the final exponent back into the representable range.
  log_L <- log(-log1p(-uu)) - log(a)
  L <- exp(log_L)
  log_pow_minus_one <- numeric(length(L))
  small <- is.finite(L) & L <= log(2)
  log_pow_minus_one[small] <- ifelse(
    L[small] == 0,
    log_L[small],
    log(expm1(L[small]))
  )
  large <- is.finite(L) & !small
  log_pow_minus_one[large] <-
    L[large] + log1p(-exp(-L[large]))
  log_pow_minus_one[!is.finite(L)] <- Inf

  positive_exponent <- exp(log(b) + log_pow_minus_one)
  out[idx] <- -expm1(-positive_exponent)

  out
}


# =============================================================================
# Survival Function
# =============================================================================

#' Probability that a randomly chosen unit belongs to a large component
#'
#' Draw a unit from the population. What is the probability that its
#' component accounts for more than a fraction `t` of the population?
#' Larger components are more likely to be selected. The first weight
#' in the stick-breaking construction has this size-biased distribution.
#'
#' @param t Numeric vector of thresholds. The probability is one for
#'   thresholds at or below zero and zero for thresholds at or above one.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter.
#'
#' @details
#' At fixed concentration \eqn{\alpha}{alpha}, the probability for a threshold
#' between zero and one is \eqn{(1-t)^\alpha}{(1-t)^alpha}. Averaging over the Gamma
#' prior gives
#' \deqn{\Pr(W_{\mathrm{SB}}>t) =
#'   \left(\frac{b}{b-\log(1-t)}\right)^a.}{Pr(W_SB > t) = (b/(b-log(1-t)))^a.}
#' For the probability that *any* component is that large, see
#' [prob_wmax_exceeds()]. Neither probability concerns the size of
#' the largest observed cluster in a sample.
#'
#' @return A numeric vector of probabilities, one for each threshold.
#'   Missing thresholds give missing probabilities.
#'
#' @examples
#' t <- c(0.25, 0.50, 0.75)
#' data.frame(threshold = t, probability = prob_w1_exceeds(t, a = 2, b = 1))
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
prob_w1_exceeds <- function(t, a, b) {
  # Input validation
  .dpprior_validate_plain_vector(t, "t", "dpprior_weight_input_error")
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )

  # Initialize output with NA
  out <- rep(NA_real_, length(t))

  # Handle boundaries explicitly
  out[t <= 0] <- 1
  out[t >= 1] <- 0

  # Identify valid interior points
  idx <- which(is.finite(t) & t > 0 & t < 1)
  if (length(idx) == 0L) {
    return(out)
  }

  tt <- t[idx]

  # Numerically stable computation
  c_t <- -log1p(-tt)
  log_surv <- -a * .w1_log1p_positive_ratio(c_t, b)
  out[idx] <- exp(log_surv)

  out
}


#' Upper tail of the size-biased component weight
#'
#' Calculate the probability that a randomly chosen unit belongs to
#' a component with more than the specified share of the population.
#' This is [prob_w1_exceeds()] with the argument `threshold` in place
#' of `t`.
#'
#' @param threshold Numeric vector of population shares. The probability
#'   is one at or below zero and zero at or above one.
#' @param a,b Positive shape and rate of the Gamma prior for the
#'   concentration parameter.
#'
#' @return A numeric vector with one probability per threshold.
#'   Missing thresholds give missing probabilities.
#'
#' @examples
#' # A component can account for over half the population even if
#' # the randomly chosen unit belongs to a different component.
#' any_large <- prob_wmax_exceeds(0.5, a = 2, b = 1)
#' c(random_unit = prob_wsb_exceeds(0.5, a = 2, b = 1),
#'   any_component = any_large$estimate)
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
prob_wsb_exceeds <- function(threshold, a, b) {
  prob_w1_exceeds(threshold, a, b)
}


# =============================================================================
# Density Function
# =============================================================================

#' Density of the first size-biased weight
#'
#' Evaluate the prior density of the population weight of a randomly
#' drawn unit's component. For the probability of a range of weights,
#' take the difference of two values of [cdf_w1()].
#'
#' @param x Numeric vector of weights at which to evaluate the density.
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter.
#' @param log If `TRUE`, return the natural logarithm of the density.
#'   The default is `FALSE`.
#'
#' @details
#' Differentiating the distribution function gives
#' \deqn{f(x) = \frac{a b^a}{(1-x)[b-\log(1-x)]^{a+1}},
#'   \quad 0 < x < 1.}{f(x) = a*b^a / ((1-x) * [b-log(1-x)]^(a+1)), 0 < x < 1.}
#' The density grows without bound as `x` approaches one from below.
#' For a small shape and a fixed rate, considerable probability can
#' lie very close to one.
#'
#' @return One density or log density per element of `x`. At both
#'   endpoints and outside the unit interval the function returns zero,
#'   or `-Inf` on the log scale. These endpoint values are a convention.
#'   Missing inputs in `x` give `NA`.
#'
#' @examples
#' x <- c(0.3, 0.5, 0.9)
#' density_w1(x, a = 2, b = 1)
#' density_w1(x, a = 2, b = 1, log = TRUE)
#' diff(cdf_w1(c(0.3, 0.5), a = 2, b = 1))
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
density_w1 <- function(x, a, b, log = FALSE) {
  # Input validation
  .dpprior_validate_plain_vector(x, "x", "dpprior_weight_input_error")
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  log <- .dpprior_validate_control(log, "log", type = "logical")

  # Initialize output with NA
  out <- rep(NA_real_, length(x))

  # Handle boundaries explicitly
  if (log) {
    out[x <= 0] <- -Inf
    out[x >= 1] <- -Inf
  } else {
    out[x <= 0] <- 0
    out[x >= 1] <- 0
  }

  # Identify valid interior points
  idx <- which(is.finite(x) & x > 0 & x < 1)
  if (length(idx) == 0L) {
    return(out)
  }

  xx <- x[idx]

  # Numerically stable log-density computation
  log1m <- log1p(-xx)         # log(1-x)
  log_term <- -log1m          # -log(1-x)
  log_density <- log(a) - log(b) - log1m -
    (a + 1) * .w1_log1p_positive_ratio(log_term, b)

  if (log) {
    out[idx] <- log_density
  } else {
    out[idx] <- exp(log_density)
  }

  out
}


# =============================================================================
# Moment Functions
# =============================================================================

#' Mean of the first size-biased weight
#'
#' Calculate the expected population weight of the component containing
#' a randomly drawn unit. This also gives the prior probability that
#' two independent draws from the same population share a component.
#'
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter \eqn{\alpha}{alpha}.
#' @param M Number of quadrature nodes, an integer from 1 to 512
#'   (default 80).
#'
#' @details
#' The first size-biased weight has conditional mean \eqn{1/(1+\alpha)}{1/(1+alpha)}.
#' Given the population weights \eqn{w_h}, the probability of drawing
#' two units from the same component is \eqn{\rho = \sum_h w_h^2}{rho = sum over h of w_h^2}.
#' Averaging over the prior gives
#' \deqn{E[W_{\mathrm{SB}}] = E[1/(1+\alpha)] = E[\rho].}{E[W_SB] = E[1/(1+alpha)] = E[rho].}
#'
#' The function checks Gauss-Laguerre quadrature against an integral
#' based on the Gamma Laplace transform. A replacement value must also
#' agree with a separate integral on the log concentration scale.
#'
#' @return The prior mean as a single number. If the checks cannot
#'   establish agreement, the function raises a numerical error.
#'
#' @examples
#' mean_w1(a = 2, b = 1)       # About 0.404
#' mean_w1(a = 1.6, b = 1.22)  # About 0.508
#'
#' @seealso [mean_rho()]
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
mean_w1 <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  .dp_weight_scalar(a, b, M, "mean")
}


#' Variance of the first size-biased weight
#'
#' Calculate the prior variance of the population weight of a randomly
#' drawn unit's component. The variance includes variation in the
#' concentration parameter as well as variation at a given concentration.
#'
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter \eqn{\alpha}{alpha}.
#' @param M Number of quadrature nodes, an integer from 1 to 512
#'   (default 80).
#'
#' @details
#' Given \eqn{\alpha}{alpha}, the weight has a \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}
#' distribution. Its mean is \eqn{1/(1+\alpha)}{1/(1+alpha)} and its variance is
#' \eqn{\alpha/[(1+\alpha)^2(2+\alpha)]}{alpha/[(1+alpha)^2(2+alpha)]}. By the law of total variance,
#' \deqn{\mathrm{Var}(W_{\mathrm{SB}}) =
#'  E\left[\frac{\alpha}{(1+\alpha)^2(2+\alpha)}\right] +
#'  \mathrm{Var}\left(\frac{1}{1+\alpha}\right).}{Var(W_SB) = E[alpha/((1+alpha)^2*(2+alpha))] + Var[1/(1+alpha)].}
#' The weight and the probability of two draws sharing a component
#' have the same prior mean but can have different variances.
#'
#' @return The prior variance as a single number. The function checks
#'   the moments as described in [mean_w1()] and raises a numerical
#'   error if they cannot be verified.
#'
#' @examples
#' var_w1(a = 2, b = 1)       # About 0.090
#' var_w1(a = 1.6, b = 1.22)  # About 0.105
#'
#' @seealso [var_rho()]
#'
#' @references
#' Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
#' Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
#' \emph{Journal of Educational and Behavioral Statistics}.
#' \href{https://arxiv.org/abs/2602.06301v3}{Preprint, arXiv:2602.06301v3}.
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
var_w1 <- function(a, b, M = .QUAD_NODES_DEFAULT) {
  .dp_weight_scalar(a, b, M, "var_w")
}


# =============================================================================
# Summary Function
# =============================================================================

#' Summarize the distribution of the first size-biased weight
#'
#' For a randomly drawn unit, how much population weight might its
#' component have? The summary includes the prior probabilities that
#' this weight exceeds one half and nine tenths.
#'
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter.
#' @param probs One or more quantile probabilities from zero to one.
#'   Defaults to `c(0.05, 0.25, 0.5, 0.75, 0.95)`. Include 0.5 to
#'   obtain the median.
#' @param M Number of quadrature nodes for the moments, an integer
#'   from 1 to 512 (default 80).
#'
#' @return A list of class `w1_summary`.
#'
#'   * `mean`, `var`, and `sd` give the prior mean, variance, and standard
#'     deviation. `quantiles` is a named vector in the order of `probs`.
#'     `median` is `NA` when the requested quantiles omit `q50`.
#'   * `prob_gt_50` and `prob_gt_90` give the probabilities that the
#'     size-biased weight exceeds 0.5 and 0.9. For the probability that
#'     any component exceeds a cutoff, use [prob_wmax_exceeds()].
#'   * `params` records the shape and rate. `estimand`, `label`, and
#'     `conditioning` identify the weight and the Gamma mixture.
#'     `provenance$verification` records the independent checks on the
#'     moments and any replacement calculation. Unverified moments
#'     raise an error.
#'
#' @examples
#' s <- summary_w1(a = 2, b = 1, probs = c(0.1, 0.5, 0.9))
#' s$quantiles
#' s$prob_gt_50
#' summary_w1(a = 1.6, b = 1.22)$prob_gt_50
#'
#' @seealso [print.w1_summary()]
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
summary_w1 <- function(a, b, probs = c(0.05, 0.25, 0.5, 0.75, 0.95),
                       M = .QUAD_NODES_DEFAULT) {
  # Input validation
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  assert_probability(probs, "probs")

  # Compute quantiles
  quantiles <- quantile_w1(probs, a, b)
  names(quantiles) <- paste0("q", 100 * probs)

  # Compute moments
  moments <- .dp_weight_moments(a, b, M, components = "var_w")
  .dp_weight_require(moments)
  m <- moments$value[["mean"]]
  v <- moments$value[["var_w"]]

  result <- list(
    mean = m,
    var = v,
    sd = sqrt(v),
    median = unname(quantiles["q50"]),
    quantiles = quantiles,
    prob_gt_50 = prob_w1_exceeds(0.5, a, b),
    prob_gt_90 = prob_w1_exceeds(0.9, a, b),
    params = list(a = a, b = b),
    estimand = "W_SB",
    label = "First size-biased DP weight",
    conditioning = "gamma_mixed",
    provenance = list(
      schema_version = 1L,
      gamma_parameterization = "shape_rate",
      distribution_method = "closed_form_beta_gamma_mixture",
      moment_method = moments$method,
      is_fallback = moments$is_fallback,
      verification = moments$evidence,
      M = as.integer(M)
    )
  )

  class(result) <- "w1_summary"
  result
}


#' Print a summary of the first size-biased weight
#'
#' Display the Gamma prior, weight summaries, and two probabilities
#' for the population weight of a random unit's component.
#'
#' @param x A result from [summary_w1()].
#' @param digits Decimal places for the weight summaries and
#'   probabilities (default four). The Gamma parameters and mean
#'   always use four decimal places. The coefficient of variation of
#'   the concentration parameter is shown as a percentage with two.
#' @param ... Unused.
#'
#' @return `x`, invisibly. Use its stored values for calculations.
#'
#' @examples
#' s <- summary_w1(a = 2, b = 1)
#' print(s, digits = 2)
#' s$prob_gt_50
#'
#' @export
print.w1_summary <- function(x, digits = 4, ...) {
  cat("First size-biased DP weight (W_SB) summary\n")
  cat(strrep("=", 45), "\n\n")

  cat(sprintf("Gamma prior: alpha ~ Gamma(%.4f, %.4f)\n",
              x$params$a, x$params$b))
  cat(sprintf("E[alpha] = %.4f, CV(alpha) = %.2f%%\n\n",
              x$params$a / x$params$b, 100 / sqrt(x$params$a)))

  cat("Location and Scale:\n")
  cat(strrep("-", 30), "\n")
  cat(sprintf("  Mean:   %.*f\n", digits, x$mean))
  cat(sprintf("  Median: %.*f\n", digits, x$median))
  cat(sprintf("  SD:     %.*f\n", digits, x$sd))

  cat("\nQuantiles:\n")
  cat(strrep("-", 30), "\n")
  q_str <- paste(sprintf("  %s: %.*f", names(x$quantiles), digits, x$quantiles),
                 collapse = "\n")
  cat(q_str, "\n")

  cat("\nSize-biased cluster-mass tails:\n")
  cat(strrep("-", 30), "\n")
  cat(sprintf("  P(W_SB > 0.5): %.*f\n", digits, x$prob_gt_50))
  cat(sprintf("  P(W_SB > 0.9): %.*f\n", digits, x$prob_gt_90))

  invisible(x)
}


# =============================================================================
# Utility: Random Generation (for Monte Carlo validation)
# =============================================================================

#' Simulate the first size-biased weight
#'
#' Generate independent draws from the prior distribution of the
#' population weight of a randomly drawn unit's component. Each draw
#' uses a new concentration parameter. The draws represent separate
#' populations and need not sum to one.
#'
#' @param n Number of draws, a positive integer.
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter \eqn{\alpha}{alpha}.
#'
#' @details
#' For each draw, sample \eqn{\alpha}{alpha} from the Gamma prior and then
#' sample a weight from \eqn{\mathrm{Beta}(1,\alpha)}{Beta(1,alpha)}. Set the random
#' seed before calling `rw1()` to reproduce a simulation.
#'
#' @return A numeric vector of `n` weights between zero and one. An
#'   error is raised for a nonpositive or nonfinite concentration
#'   draw, or for a nonfinite weight or one outside this range.
#'
#' @examples
#' set.seed(42)
#' w <- rw1(10000, a = 2, b = 1)
#' c(simulated = mean(w), prior = mean_w1(a = 2, b = 1))
#'
#' @seealso [cdf_w1()], [summary_w1()].
#'
#' @export
rw1 <- function(n, a, b) {
  # Input validation
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  n <- .dpprior_validate_count(
    n, "n", minimum = 1L,
    .subclass = "dpprior_weight_random_error"
  )

  # Hierarchical sampling: α ~ Gamma(a, b), then w₁ | α ~ Beta(1, α)
  alpha <- stats::rgamma(n, shape = a, rate = b)
  if (any(!is.finite(alpha)) || any(alpha <= 0)) {
    stop(.dpprior_new_condition(
      "rw1 generated a non-finite or non-positive alpha draw",
      classes = c(
        "dpprior_weight_rng_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      alpha = alpha,
      gamma_shape = a,
      gamma_rate = b,
      code = "invalid_alpha_draw"
    ))
  }
  draws <- stats::rbeta(n, shape1 = 1, shape2 = alpha)
  if (any(!is.finite(draws)) || any(draws < 0) || any(draws > 1)) {
    stop(.dpprior_new_condition(
      "rw1 generated an invalid Beta draw",
      classes = c(
        "dpprior_weight_rng_error", "dpprior_numerical_error",
        "dpprior_error", "error"
      ),
      alpha = alpha,
      draws = draws,
      code = "invalid_beta_draw"
    ))
  }
  draws
}


# =============================================================================
# Utility: Grid Computation for Plotting
# =============================================================================

#' Tabulate the size-biased weight distribution on a grid
#'
#' Evaluate the distribution function, density, and upper tail for
#' the population weight of a random unit's component. Use a common
#' grid to compare priors.
#'
#' @param a,b Positive, finite shape and rate of the Gamma prior for
#'   the concentration parameter.
#' @param x_grid Numeric vector of evaluation points. The default gives
#'   100 equally spaced points from 0.01 to 0.99.
#'
#' @return A data frame with one row per input point in the supplied
#'   order. At each `x`, `cdf` gives the probability of a weight at
#'   most `x`, `pdf` the density, and `survival` the probability of a
#'   weight greater than `x`. The upper tail is evaluated directly.
#'   See [cdf_w1()] and [density_w1()] for their endpoint conventions.
#'   The `estimand` and `label` attributes identify the size-biased weight.
#'
#' @examples
#' w1_grid(a = 2, b = 1, x_grid = c(0.3, 0.5, 0.9))
#' g <- w1_grid(a = 2, b = 1)
#' plot(g$x, g$survival, type = "l",
#'      xlab = "Population weight", ylab = "Probability of exceeding the cutoff")
#'
#' @seealso [prob_wsb_exceeds()], [plot_w1_prior()].
#'
#' @export
w1_grid <- function(a, b, x_grid = seq(0.01, 0.99, length.out = 100)) {
  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )

  result <- data.frame(
    x = x_grid,
    cdf = cdf_w1(x_grid, a, b),
    pdf = density_w1(x_grid, a, b),
    survival = prob_w1_exceeds(x_grid, a, b)
  )
  attr(result, "estimand") <- "W_SB"
  attr(result, "label") <- "First size-biased DP weight"
  result
}


# =============================================================================
# Largest Population Weight (W_max)
# =============================================================================

.wmax_validate_specification <- function(alpha, a, b) {
  fixed <- !is.null(alpha)
  mixed_any <- !is.null(a) || !is.null(b)

  if (fixed && mixed_any) {
    .dpprior_abort_invalid(
      paste(
        "specify either fixed alpha or Gamma shape-rate parameters a and b,",
        "not both"
      ),
      "dpprior_weight_specification_error", "alpha/a/b",
      list(alpha = alpha, a = a, b = b),
      "exactly one of alpha or the pair (a,b)", "ambiguous_specification"
    )
  }
  if (!fixed && (is.null(a) || is.null(b))) {
    .dpprior_abort_invalid(
      "provide fixed alpha or both Gamma shape a and rate b",
      "dpprior_weight_specification_error", "alpha/a/b",
      list(alpha = alpha, a = a, b = b),
      "fixed alpha or complete pair (a,b)", "incomplete_specification"
    )
  }

  if (fixed) {
    alpha <- .dpprior_validate_scalar(
      alpha, "alpha", lower = 0, lower_open = TRUE,
      .subclass = "dpprior_weight_parameter_error"
    )
    return(list(
      conditioning = "fixed_alpha",
      alpha = alpha,
      a = NULL,
      b = NULL,
      params = list(alpha = alpha)
    ))
  }

  a <- .dpprior_validate_scalar(
    a, "a", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  b <- .dpprior_validate_scalar(
    b, "b", lower = 0, lower_open = TRUE,
    .subclass = "dpprior_gamma_parameter_error"
  )
  list(
    conditioning = "gamma_mixed",
    alpha = NULL,
    a = a,
    b = b,
    params = list(a = a, b = b)
  )
}


.wmax_validate_method <- function(method) {
  choices <- c("auto", "deterministic", "bounds", "monte_carlo")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !(method %in% choices)) {
    .dpprior_abort_invalid(
      sprintf("method must be one of: %s", paste(choices, collapse = ", ")),
      c("dpprior_weight_method_error", "dpprior_type_error"),
      "method", method, paste(choices, collapse = ", "), "unsupported_method"
    )
  }
  method
}


.wmax_log_size_biased_tail <- function(threshold, specification) {
  if (threshold == 0) {
    return(0)
  }
  if (threshold == 1) {
    return(-Inf)
  }
  if (identical(specification$conditioning, "fixed_alpha")) {
    return(specification$alpha * log1p(-threshold))
  }
  c_t <- -log1p(-threshold)
  -specification$a * .w1_log1p_positive_ratio(c_t, specification$b)
}

.wmax_probability_next_down <- function(value) {
  if (!is.finite(value) || value <= 0) return(0)
  min_positive <- .Machine$double.xmin * .Machine$double.eps
  decrement <- max(abs(value) * .Machine$double.eps, min_positive)
  candidate <- value - decrement
  if (identical(candidate, value)) {
    candidate <- value * (1 - 2 * .Machine$double.eps)
  }
  max(0, candidate)
}

.wmax_probability_next_up <- function(value) {
  if (!is.finite(value) || value >= 1) return(1)
  min_positive <- .Machine$double.xmin * .Machine$double.eps
  increment <- max(abs(value) * .Machine$double.eps, min_positive)
  candidate <- value + increment
  if (identical(candidate, value)) {
    candidate <- value * (1 + 2 * .Machine$double.eps)
  }
  min(1, candidate)
}


#' Bound the probability that any component exceeds a given share
#'
#' Use the tail probability for a randomly selected unit to bound the
#' probability that the largest population weight exceeds `threshold`.
#' The bounds apply at a fixed concentration and under a Gamma prior.
#'
#' @param threshold One population share between zero and one, inclusive.
#' @param alpha Fixed positive concentration. Omit this argument when
#'   specifying a Gamma prior.
#' @param a,b Positive Gamma shape and rate. Supply both by name in
#'   place of `alpha` to average over the concentration.
#'
#' @details
#' Let \eqn{q_t} be the probability that a randomly chosen unit belongs
#' to a component of weight greater than \eqn{t}. Whenever at least one
#' component exceeds \eqn{t}, the combined weight of such components
#' is between \eqn{t} and one. Otherwise it is zero. Thus, for
#' \eqn{0<t<1},
#' \deqn{q_t \leq \Pr(W_{\max}>t) \leq \min(1,q_t/t).}{q_t <= Pr(W_max > t) <= min(1,q_t/t).}
#' At zero and one the bounds coincide.
#'
#' @return A `wmax_tail_bounds` object. Read `lower_bound` and
#'   `upper_bound` as limits on the probability. The field
#'   `size_biased_tail` gives \eqn{q_t}. Printing displays both the
#'   interval and the size-biased probability.
#'
#'   At interior thresholds, the calculation rounds the limits outward
#'   to allow for floating-point error. The log fields give the formulas
#'   before this adjustment. The label `exact_log_bounds` refers to
#'   the formulas. Rounding can still vary across systems.
#'
#' @examples
#' b <- wmax_tail_bounds(0.4, alpha = 1)
#' b[c("lower_bound", "upper_bound", "size_biased_tail")]
#' wmax_tail_bounds(0.5, a = 2, b = 1)
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
wmax_tail_bounds <- function(threshold, alpha = NULL, a = NULL, b = NULL) {
  threshold <- .dpprior_validate_probability(
    threshold, "threshold", scalar = TRUE, open = FALSE,
    .subclass = "dpprior_weight_threshold_error"
  )
  specification <- .wmax_validate_specification(alpha, a, b)
  log_q_t <- .wmax_log_size_biased_tail(threshold, specification)
  q_t <- exp(log_q_t)
  # A single outward step after exp() can miss rounding in the log tail.
  # Enclose both calculations, using log1p(c / b) when the ratio is normal.
  # The log-scale allowances cover intermediate operations, with additional
  # slack for extreme ratios. They are practical floating-point safeguards.
  interior <- threshold > 0 && threshold < 1
  log_lo <- log_hi <- log_q_t
  if (interior && is.finite(log_q_t)) {
    correction <- log_q_t
    multiplier <- 3
    if (identical(specification$conditioning, "gamma_mixed")) {
      c_t <- -log1p(-threshold)
      a <- specification$a
      b <- specification$b
      ratio <- c_t / b
      if (is.finite(ratio) && ratio >= .Machine$double.xmin) {
        correction <- -a * log1p(ratio)
      } else if (!is.finite(ratio)) {
        multiplier <- 16
      } else {
        # In this regime log1p(ratio) agrees with ratio to machine precision.
        correction <- -exp(log(a) + log(c_t) - log(b))
        multiplier <- 8 * (1 + abs(log(a)) + abs(log(c_t)) + abs(log(b)))
      }
    }
    pad <- multiplier * .Machine$double.eps * abs(correction)
    log_lo <- min(log_q_t, correction) - pad
    log_hi <- max(log_q_t, correction) + pad
  }
  lower <- q_t
  lower_outward_rounded <- threshold > 0 && threshold < 1 && q_t > 0
  if (lower_outward_rounded) {
    lower <- .wmax_probability_next_down(exp(log_lo))
  }

  log_upper <- if (threshold == 0) {
    0
  } else {
    min(log_q_t - log(threshold), 0)
  }
  upper <- if (interior) {
    magnitude <- if (is.finite(log_upper)) abs(log_upper) else 0
    slack <- 2 * .Machine$double.eps * (abs(log(threshold)) + magnitude)
    exp(min(0, log_hi - log(threshold) + slack))
  } else exp(log_upper)
  min_positive <- .Machine$double.xmin * .Machine$double.eps
  probability_scale_underflow <- interior && q_t == 0
  upper_scale_underflow <- interior && upper == 0
  # Likewise, give every non-boundary finite upper endpoint upward slack.
  upper_outward_rounded <- threshold > 0 && threshold < 1 &&
    upper > 0 && upper < 1
  if (upper_scale_underflow) {
    # The exact upper bound is strictly positive but below ordinary double
    # precision. Retain the log calculation and a smallest-positive ceiling.
    upper <- min_positive
  } else if (upper_outward_rounded) {
    upper <- .wmax_probability_next_up(upper)
  }

  result <- list(
    estimand = "W_max",
    label = "Largest DP population weight tail",
    threshold = threshold,
    conditioning = specification$conditioning,
    size_biased_tail = q_t,
    log_size_biased_tail = log_q_t,
    lower_bound = lower,
    upper_bound = upper,
    log_lower_bound = log_q_t,
    log_upper_bound = log_upper,
    probability_scale_underflow = probability_scale_underflow,
    upper_scale_underflow = upper_scale_underflow,
    lower_outward_rounded = lower_outward_rounded,
    upper_outward_rounded = upper_outward_rounded,
    certified = TRUE,
    method = "size_biased_mass_identity",
    units = "probability",
    params = specification$params,
    provenance = list(
      schema_version = 1L,
      bounds_identity = "q_t <= P(W_max > t) <= min(q_t/t, 1)",
      size_biased_estimand = "W_SB",
      probability_representation = if (
        probability_scale_underflow || upper_scale_underflow
      ) {
        "log_bounds_with_conservative_smallest_positive_real_ceiling"
      } else if (lower_outward_rounded || upper_outward_rounded) {
        "outward_rounded_ordinary_bounds_with_exact_log_bounds"
      } else {
        "ordinary_double_and_log"
      },
      gamma_parameterization = if (
        identical(specification$conditioning, "gamma_mixed")
      ) "shape_rate" else NULL
    )
  )
  class(result) <- "wmax_tail_bounds"
  result
}


#' @export
print.wmax_tail_bounds <- function(x, digits = 6, ...) {
  conditioning <- if (identical(x$conditioning, "fixed_alpha")) {
    sprintf("fixed alpha = %.*g", digits, x$params$alpha)
  } else {
    sprintf(
      "Gamma(shape = %.*g, rate = %.*g)",
      digits, x$params$a, digits, x$params$b
    )
  }
  cat("Certified bounds for P(W_max > threshold)\n")
  cat(sprintf("  Conditioning: %s\n", conditioning))
  cat(sprintf("  Threshold: %.*g\n", digits, x$threshold))
  cat(sprintf(
    "  Rounded P(W_SB > threshold): %.*g\n",
    digits, x$size_biased_tail
  ))
  cat(sprintf(
    "  Certified bounds: [%.*g, %.*g]\n",
    digits, x$lower_bound, digits, x$upper_bound
  ))
  if (isTRUE(x$probability_scale_underflow) ||
      isTRUE(x$upper_scale_underflow)) {
    cat("  Note: ordinary-scale underflow; the log-scale calculations are retained.\n")
  }
  invisible(x)
}


.wmax_fixed_series_enclosure <- function(alpha, threshold,
                                          abs_tol = 1e-14,
                                          max_terms = 10000L, relative = FALSE) {
  z <- 1 - threshold
  log_z <- log1p(-threshold)
  lead <- exp(alpha * log_z)
  if (lead == 0 || z == 0) {
    return(list(
      lower = 0, upper = 0, midpoint = 0,
      remainder_bound = 0, terms = 1L, passed = TRUE
    ))
  }

  partial <- 1
  remainder <- Inf
  j <- 0L
  # For a fixed alpha the series checks the tail itself, including very
  # small values. For mixtures it is an integrand in an absolute error test.
  # For subnormal q, sum relative to q and round only the final product.
  # Otherwise rounding the leading term can be amplified by up to 1 / t.
  tiny <- relative && lead < .Machine$double.xmin
  weight <- if (tiny) 1 else lead
  if (relative) abs_tol <- abs_tol * weight
  while (j < max_terms && remainder > abs_tol) {
    j <- j + 1L
    partial <- partial + alpha * exp(j * log_z) / (alpha + j)
    remainder <- weight * alpha * exp((j + 1) * log_z) /
      ((alpha + j + 1) * (1 - z))
  }

  reached <- is.finite(remainder) && remainder <= abs_tol
  lower <- if (tiny) {
    half <- exp((alpha * log_z) / 2)
    remainder <- lead * remainder
    half * (half * partial)
  } else lead * partial
  roundoff <- if (relative) {
    .Machine$double.eps * (j + 4 + 3 * abs(alpha * log_z)) * abs(lower)
  } else .Machine$double.eps * max(1, abs(lower)) * (j + 4)
  if (tiny) roundoff <- roundoff + .Machine$double.xmin * .Machine$double.eps
  lower_safe <- max(0, lower - roundoff)
  upper_safe <- min(1, lower + remainder + roundoff)
  list(
    lower = lower_safe,
    upper = upper_safe,
    # Take the fixed-alpha centre before rounding and clipping near one.
    midpoint = if (relative) lower + remainder / 2 else (lower_safe + upper_safe) / 2,
    remainder_bound = remainder,
    roundoff_allowance = roundoff,
    terms = as.integer(j + 1L),
    passed = reached
  )
}


.wmax_integrate_fixed <- function(alpha, threshold, rel_tol, abs_tol,
                                  subdivisions) {
  # Divide by q = (1-t)^alpha, integrate the constant term analytically,
  # and change variables to x = (1+alpha)*(c-c_t) in the remainder.
  # For t >= 1/2 this integrand lies between exp(-x) and 2*exp(-x).
  z <- 1 - threshold
  log_q <- alpha * log1p(-threshold)
  q <- exp(log_q)
  scale <- z * (alpha / (alpha + 1))
  integrand <- function(x) exp(-x) / (1 - z * exp(-x / (1 + alpha)))
  tryCatch({
    result <- stats::integrate(
      integrand, lower = 0, upper = Inf,
      rel.tol = rel_tol, abs.tol = abs_tol,
      subdivisions = subdivisions, stop.on.error = FALSE
    )
    factor <- 1 + scale * result$value
    result$value <- if (q > 0 && q < .Machine$double.xmin) {
      # Delay subnormal rounding until the final multiplication.
      half <- exp(log_q / 2)
      half * (half * factor)
    } else q * factor
    result$abs.error <- if (q == 0) 0 else {
      q * scale * result$abs.error +
        .Machine$double.eps * (8 + 3 * abs(log_q)) * result$value +
        .Machine$double.xmin * .Machine$double.eps
    }
    result
  }, error = identity)
}


.wmax_integrate_gamma <- function(a, b, threshold, rel_tol, abs_tol,
                                  subdivisions) {
  c_t <- -log1p(-threshold)
  integrand <- function(c_value) {
    log_value <- log(a) - log(b + c_value) -
      a * .w1_log1p_positive_ratio(c_value, b) -
      log(-expm1(-c_value))
    exp(log_value)
  }
  tryCatch(
    stats::integrate(
      integrand, lower = c_t, upper = Inf,
      rel.tol = rel_tol, abs.tol = abs_tol,
      subdivisions = subdivisions, stop.on.error = FALSE
    ),
    error = function(error) error
  )
}


.wmax_result_template <- function(bounds) {
  list(
    estimand = "W_max",
    label = "Largest DP population weight tail",
    threshold = bounds$threshold,
    conditioning = bounds$conditioning,
    estimate = NA_real_,
    lower = NA_real_,
    upper = NA_real_,
    abs_error_bound = NA_real_,
    lower_bound = bounds$lower_bound,
    upper_bound = bounds$upper_bound,
    size_biased_tail = bounds$size_biased_tail,
    log_size_biased_tail = bounds$log_size_biased_tail,
    verified = FALSE,
    estimate_usable = FALSE,
    status = "failed",
    usable = FALSE,
    bounds_usable = TRUE,
    method = NA_character_,
    reason = NA_character_,
    units = "probability",
    numerical = NULL,
    sampling = NULL,
    provenance = list(
      schema_version = 1L,
      bounds_method = bounds$method,
      bounds_certified = TRUE,
      probability_scale_underflow = bounds$probability_scale_underflow,
      general_threshold_exact_method_deferred = FALSE,
      gamma_parameterization = bounds$provenance$gamma_parameterization
    ),
    params = bounds$params
  )
}


.wmax_bounds_only_result <- function(bounds, reason) {
  result <- .wmax_result_template(bounds)
  result$status <- "approximate"
  # No direct tail estimate is present. Keep result-level usability false even
  # for an explicit bounds request; the certified bounds remain independently
  # available through `bounds_usable` and `wmax_tail_bounds()`.
  result$usable <- FALSE
  result$method <- "certified_bounds_only"
  result$reason <- reason
  result$provenance$general_threshold_exact_method_deferred <-
    bounds$threshold > 0 && bounds$threshold < 0.5
  class(result) <- "wmax_tail_result"
  result
}


.wmax_boundary_result <- function(bounds, requested_method = "auto") {
  result <- .wmax_result_template(bounds)
  value <- if (bounds$threshold == 0) 1 else 0
  result$estimate <- value
  result$lower <- value
  result$upper <- value
  result$abs_error_bound <- 0
  result$verified <- TRUE
  result$estimate_usable <- TRUE
  result$status <- "converged"
  result$usable <- TRUE
  result$method <- "probability_boundary_identity"
  result$reason <- "exact_boundary"
  result$numerical <- list(reported_abs_error = 0)
  result$provenance$requested_method <- requested_method
  result$provenance$method_short_circuit <-
    !identical(requested_method, "auto")
  class(result) <- "wmax_tail_result"
  result
}


.wmax_deterministic_result <- function(bounds, specification, rel_tol,
                                       abs_tol, subdivisions) {
  result <- .wmax_result_template(bounds)
  verification_epsilon <- NA_real_

  if (identical(specification$conditioning, "fixed_alpha")) {
    primary <- .wmax_integrate_fixed(
      specification$alpha, bounds$threshold,
      rel_tol, abs_tol, subdivisions
    )
    series <- .wmax_fixed_series_enclosure(
      specification$alpha, bounds$threshold,
      abs_tol = max(.Machine$double.eps, min(abs_tol / 10, 1e-14)),
      relative = TRUE
    )
    result$method <-
      "one_dimensional_quadrature_verified_by_positive_series"

    if (inherits(primary, "error")) {
      result$reason <- "quadrature_error"
      result$numerical <- list(error = conditionMessage(primary))
      class(result) <- "wmax_tail_result"
      return(result)
    }

    reported_error <- if (is.finite(primary$abs.error)) {
      primary$abs.error
    } else {
      Inf
    }
    verification_epsilon <- max(1e-10, 10 * reported_error)
    agreement <- is.finite(primary$value) && is.finite(reported_error) &&
      series$passed &&
      primary$value >= series$lower - verification_epsilon &&
      primary$value <= series$upper + verification_epsilon
    abs_error_bound <- max(
      reported_error,
      abs(primary$value - series$lower),
      abs(series$upper - primary$value)
    )
    independent_pass <- agreement
    independent_difference <- abs(primary$value - series$midpoint)
    numerical <- list(
      primary_method = "scaled_fixed_alpha_excess_integral",
      reported_abs_error = reported_error,
      error_statement_type = paste(
        "reported_quadrature_error_plus_distance_to",
        "positive_series_enclosure",
        sep = "_"
      ),
      subdivisions_used = as.integer(primary$subdivisions),
      integration_message = primary$message,
      independent_method = "conditional_positive_series_enclosure",
      independent_lower = series$lower,
      independent_upper = series$upper,
      independent_difference = independent_difference,
      independent_tolerance = verification_epsilon,
      independent_passed = independent_pass,
      series_terms = series$terms,
      series_remainder_bound = series$remainder_bound
    )
  } else {
    primary <- .wmax_integrate_gamma(
      specification$a, specification$b, bounds$threshold,
      rel_tol, abs_tol, subdivisions
    )
    result$method <- paste(
      "one_dimensional_quadrature",
      "verified_by_gamma_quadrature_of_conditional_series",
      sep = "_"
    )
    if (inherits(primary, "error")) {
      result$reason <- "quadrature_error"
      result$numerical <- list(error = conditionMessage(primary))
      class(result) <- "wmax_tail_result"
      return(result)
    }

    conditional_series <- function(alpha_value) {
      vapply(
        alpha_value,
        function(one_alpha) .wmax_fixed_series_enclosure(
          one_alpha, bounds$threshold, abs_tol = 1e-14
        )$midpoint,
        numeric(1)
      )
    }
    independent <- tryCatch(
      c(
        selected = integrate_gamma(
          conditional_series, specification$a, specification$b, M = 256L
        ),
        verification = integrate_gamma(
          conditional_series, specification$a, specification$b, M = 512L
        )
      ),
      error = function(error) error
    )
    if (inherits(independent, "error")) {
      result$reason <- "independent_verification_error"
      result$numerical <- list(
        candidate = primary$value,
        reported_abs_error = primary$abs.error,
        integration_message = primary$message,
        independent_error = conditionMessage(independent)
      )
      class(result) <- "wmax_tail_result"
      return(result)
    }

    reported_error <- if (is.finite(primary$abs.error)) {
      primary$abs.error
    } else {
      Inf
    }
    order_difference <- abs(independent[["selected"]] -
                              independent[["verification"]])
    order_tolerance <- abs_tol + rel_tol * max(abs(independent))
    verification_epsilon <- max(1e-10, 10 * reported_error)
    independent_difference <- abs(
      primary$value - independent[["verification"]]
    )
    independent_pass <- all(is.finite(independent)) &&
      is.finite(reported_error) && is.finite(order_difference) &&
      is.finite(order_tolerance) && is.finite(independent_difference) &&
      order_difference <= order_tolerance &&
      independent_difference <= verification_epsilon
    abs_error_bound <- max(
      reported_error, order_difference, independent_difference
    )
    numerical <- list(
      primary_method = "gamma_mixed_transformed_one_dimensional_integral",
      reported_abs_error = reported_error,
      error_statement_type = paste(
        "reported_quadrature_error_plus_independent",
        "selected_refined_discrepancy",
        sep = "_"
      ),
      subdivisions_used = as.integer(primary$subdivisions),
      integration_message = primary$message,
      independent_method =
        "gamma_quadrature_of_conditional_positive_series",
      M_selected = 256L,
      M_verification = 512L,
      M_verification_required = 512L,
      independent_selected = unname(independent[["selected"]]),
      independent_verification = unname(independent[["verification"]]),
      independent_order_difference = order_difference,
      independent_order_tolerance = order_tolerance,
      independent_difference = independent_difference,
      independent_tolerance = verification_epsilon,
      independent_passed = independent_pass
    )
  }

  value_finite <- is.finite(primary$value) && is.finite(abs_error_bound)
  within_probability <- value_finite && primary$value >= 0 && primary$value <= 1
  within_certified_bounds <- value_finite &&
    primary$value >= bounds$lower_bound - verification_epsilon &&
    primary$value <= bounds$upper_bound + verification_epsilon
  # Two zero estimates may agree to absolute tolerance even when the
  # analytic lower bound is positive. Check each independent calculation.
  representation_pass <- !isTRUE(bounds$probability_scale_underflow) &&
    !isTRUE(bounds$upper_scale_underflow)
  if (representation_pass) {
    check <- if (identical(specification$conditioning, "fixed_alpha")) {
      series$midpoint
    } else independent
    check_bounds <- all(is.finite(check)) && all(check > 0) &&
      all(check >= bounds$lower_bound & check <= bounds$upper_bound)
    # Divide by the candidate rather than forming a subnormal tolerance.
    numerical$relative_limit <- 1e-7
    check_scale <- value_finite && primary$value > 0 &&
      abs_error_bound / primary$value <= numerical$relative_limit &&
      all(abs(primary$value - check) / primary$value <= numerical$relative_limit)
    independent_pass <- isTRUE(independent_pass && check_bounds && check_scale)
    numerical$independent_passed <- independent_pass
    numerical$check_in_bounds <- check_bounds
    numerical$check_scale <- check_scale
  }
  error_pass <- value_finite && abs_error_bound <= 1e-8
  integration_pass <- identical(primary$message, "OK")
  verified <- integration_pass && independent_pass && within_probability &&
    within_certified_bounds && error_pass && representation_pass

  candidate_lower <- if (value_finite) {
    max(bounds$lower_bound, 0, primary$value - abs_error_bound)
  } else {
    NA_real_
  }
  candidate_upper <- if (value_finite) {
    min(bounds$upper_bound, 1, primary$value + abs_error_bound)
  } else {
    NA_real_
  }
  interval_contains_estimate <- value_finite &&
    candidate_lower <= primary$value && primary$value <= candidate_upper
  verified <- verified && interval_contains_estimate
  if (verified) {
    result$estimate <- primary$value
    result$abs_error_bound <- abs_error_bound
    result$lower <- candidate_lower
    result$upper <- candidate_upper
  }
  result$verified <- verified
  result$estimate_usable <- verified
  result$status <- if (value_finite) {
    if (verified) "converged" else "approximate"
  } else {
    "failed"
  }
  result$usable <- verified
  result$reason <- if (verified) {
    "independently_verified"
  } else if (!integration_pass) {
    "quadrature_message_not_ok"
  } else if (!independent_pass) {
    "independent_verification_disagreement"
  } else if (!within_certified_bounds) {
    "certified_bounds_violation"
  } else if (!error_pass) {
    "numerical_error_budget_exceeded"
  } else if (!representation_pass) {
    "probability_scale_underflow"
  } else if (!interval_contains_estimate) {
    "direct_interval_not_nested_in_certified_bounds"
  } else {
    "nonfinite_or_out_of_probability_range"
  }
  numerical$verification_epsilon <- verification_epsilon
  numerical$within_certified_bounds <- within_certified_bounds
  numerical$direct_interval_contains_estimate <- interval_contains_estimate
  numerical$error_budget <- 1e-8
  numerical$error_budget_passed <- error_pass
  numerical$probability_representation_passed <- representation_pass
  numerical$candidate <- primary$value
  numerical$candidate_abs_error_bound <- abs_error_bound
  numerical$candidate_lower <- candidate_lower
  numerical$candidate_upper <- candidate_upper
  numerical$candidate_published <- verified
  result$numerical <- numerical
  class(result) <- "wmax_tail_result"
  result
}


.wmax_simulate_exact <- function(alpha, max_sticks) {
  n <- length(alpha)
  remainder <- rep.int(1, n)
  maximum <- numeric(n)
  active <- seq_len(n)
  iterations <- 0L

  while (length(active) > 0L && iterations < max_sticks) {
    iterations <- iterations + 1L
    breaks <- stats::rbeta(
      length(active), shape1 = 1, shape2 = alpha[active]
    )
    if (any(!is.finite(breaks)) || any(breaks < 0) || any(breaks > 1)) {
      return(list(
        maximum = maximum,
        unresolved = active,
        max_iterations = iterations,
        remainder = remainder,
        numerical_failure = TRUE
      ))
    }
    weights <- remainder[active] * breaks
    maximum[active] <- pmax(maximum[active], weights)
    remainder[active] <- remainder[active] * (1 - breaks)
    active <- which(remainder > maximum)
  }

  list(
    maximum = maximum,
    unresolved = active,
    max_iterations = iterations,
    remainder = remainder,
    numerical_failure = FALSE
  )
}


.wmax_wilson_interval <- function(successes, n, conf_level) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  estimate <- successes / n
  denominator <- 1 + z^2 / n
  center <- (estimate + z^2 / (2 * n)) / denominator
  half_width <- z * sqrt(
    estimate * (1 - estimate) / n + z^2 / (4 * n^2)
  ) / denominator
  c(lower = max(0, center - half_width),
    upper = min(1, center + half_width))
}


.wmax_monte_carlo_result <- function(bounds, specification, n, seed,
                                     conf_level, max_sticks,
                                     warn_low_successes) {
  result <- .wmax_result_template(bounds)
  result$method <- "seeded_gem_monte_carlo_exact_stopping"
  result$status <- "approximate"
  result$reason <- "monte_carlo_sampling_error"

  if (is.null(seed)) {
    .dpprior_abort_invalid(
      "seed is required for the Monte Carlo W_max method",
      "dpprior_weight_mc_error", "seed", seed,
      "one non-negative integer", "missing_seed"
    )
  }
  n <- .dpprior_validate_count(
    n, "n", minimum = 1L,
    .subclass = "dpprior_weight_mc_error"
  )
  seed <- .dpprior_validate_count(
    seed, "seed", minimum = 0L,
    .subclass = "dpprior_weight_mc_error"
  )
  conf_level <- .dpprior_validate_probability(
    conf_level, "conf_level", scalar = TRUE, open = TRUE,
    .subclass = "dpprior_weight_mc_error"
  )
  max_sticks <- .dpprior_validate_count(
    max_sticks, "max_sticks", minimum = 1L,
    .subclass = "dpprior_weight_mc_error"
  )
  warn_low_successes <- .dpprior_validate_control(
    warn_low_successes, "warn_low_successes", type = "logical"
  )

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) {
    previous_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)

  alpha <- if (identical(specification$conditioning, "fixed_alpha")) {
    rep.int(specification$alpha, n)
  } else {
    stats::rgamma(n, shape = specification$a, rate = specification$b)
  }
  if (any(!is.finite(alpha)) || any(alpha <= 0)) {
    result$status <- "failed"
    result$usable <- FALSE
    result$reason <- "nonpositive_or_nonfinite_simulated_alpha"
    result$sampling <- list(
      seed = seed, n = n,
      invalid_alpha_draws = sum(!is.finite(alpha) | alpha <= 0)
    )
    class(result) <- "wmax_tail_result"
    return(result)
  }

  draws <- .wmax_simulate_exact(alpha, max_sticks)
  if (isTRUE(draws$numerical_failure)) {
    result$status <- "failed"
    result$usable <- FALSE
    result$reason <- "invalid_beta_random_draw"
    result$sampling <- list(
      seed = seed, n = n, unresolved = as.integer(length(draws$unresolved)),
      max_sticks = max_sticks,
      max_iterations = as.integer(draws$max_iterations),
      stopping_rule = "remainder_not_greater_than_current_maximum"
    )
    class(result) <- "wmax_tail_result"
    return(result)
  }
  unresolved <- length(draws$unresolved)
  if (unresolved > 0L) {
    result$status <- "failed"
    result$usable <- FALSE
    result$reason <- "exact_stopping_limit_reached"
    result$sampling <- list(
      seed = seed, n = n, unresolved = as.integer(unresolved),
      max_sticks = max_sticks,
      max_iterations = as.integer(draws$max_iterations),
      stopping_rule = "remainder_not_greater_than_current_maximum"
    )
    class(result) <- "wmax_tail_result"
    return(result)
  }

  successes <- sum(draws$maximum > bounds$threshold)
  estimate <- successes / n
  wilson <- .wmax_wilson_interval(successes, n, conf_level)
  hoeffding <- sqrt(log(2 / (1 - conf_level)) / (2 * n))
  raw_hoeffding <- c(
    lower = max(0, estimate - hoeffding),
    upper = min(1, estimate + hoeffding)
  )
  nested_hoeffding <- c(
    lower = max(bounds$lower_bound, raw_hoeffding[["lower"]]),
    upper = min(bounds$upper_bound, raw_hoeffding[["upper"]])
  )
  interval_nonempty <-
    nested_hoeffding[["lower"]] <= nested_hoeffding[["upper"]]
  interval_contains_estimate <- interval_nonempty &&
    nested_hoeffding[["lower"]] <= estimate &&
    estimate <= nested_hoeffding[["upper"]]

  if (interval_contains_estimate) {
    result$estimate <- estimate
    result$lower <- unname(nested_hoeffding[["lower"]])
    result$upper <- unname(nested_hoeffding[["upper"]])
    result$abs_error_bound <- hoeffding
  }
  result$verified <- interval_contains_estimate
  result$estimate_usable <- FALSE
  # The interval check does not turn a Monte Carlo estimate into an exact value.
  result$usable <- FALSE
  if (!interval_contains_estimate) {
    result$reason <- "sampling_estimate_outside_certified_interval"
  }
  result$sampling <- list(
    seed = seed,
    n = n,
    raw_estimate = estimate,
    successes = as.integer(successes),
    failures = as.integer(n - successes),
    conf_level = conf_level,
    wilson_interval = wilson,
    hoeffding_interval_unintersected = raw_hoeffding,
    hoeffding_interval_nested = nested_hoeffding,
    hoeffding_half_width = hoeffding,
    error_statement_type = "distribution_free_sampling_probability_bound",
    interval_intersection_nonempty = interval_nonempty,
    interval_contains_estimate = interval_contains_estimate,
    unresolved = 0L,
    max_sticks = max_sticks,
    max_iterations = as.integer(draws$max_iterations),
    stopping_rule = "remainder_not_greater_than_current_maximum",
    stick_truncation_error = 0,
    low_success_count = successes < 25L
  )
  result$provenance$random_generation <- "GEM(1, alpha) sticks"
  result$provenance$sampling_error <-
    "binomial Wilson interval and distribution-free Hoeffding bound"

  if (warn_low_successes && successes < 25L) {
    .dpprior_warn(
      sprintf(
        paste(
          "W_max Monte Carlo observed only %d exceedances in %d draws;",
          "relative precision is poor. Increase n or use the deterministic",
          "method when threshold >= 0.5"
        ),
        successes, n
      ),
      "dpprior_mc_precision_warning", "n", n,
      "enough draws for at least 25 exceedances", "low_success_count"
    )
  }

  class(result) <- "wmax_tail_result"
  result
}


#' Probability that any component exceeds a given population share
#'
#' Estimate or bound the probability that the largest population weight
#' exceeds `threshold`. For example, at a fixed concentration of one, the
#' probability that some component has more than half the population
#' weight is \eqn{\log 2}{log 2}. The probability that a randomly chosen unit
#' belongs to such a component is only one half.
#'
#' @param threshold One population share between zero and one, inclusive.
#' @param alpha Fixed positive concentration. Omit this argument when
#'   specifying a Gamma prior.
#' @param a,b Positive Gamma shape and rate. Supply both by name in
#'   place of `alpha` to average over the concentration.
#' @param method Use `"auto"` (the default) or `"deterministic"` for
#'   integration at thresholds of at least 0.5. Both return bounds alone
#'   below 0.5. Use `"bounds"` to request only the bounds, or
#'   `"monte_carlo"` to simulate the largest weight.
#' @param rel_tol,abs_tol Positive relative and absolute integration
#'   tolerances, at most `1e-10` and `1e-12`, respectively.
#' @param subdivisions Maximum number of integration subintervals,
#'   an integer of at least 100.
#' @param n Positive integer number of Monte Carlo draws, by default
#'   250,000.
#' @param seed Nonnegative integer required for simulation at an interior
#'   threshold. The function restores the previous random number state.
#' @param conf_level Confidence level for Monte Carlo sampling error,
#'   strictly between zero and one.
#' @param max_sticks Positive integer limit on the number of weights
#'   generated for each draw.
#' @param warn_low_successes If `TRUE`, warn when fewer than 25 draws
#'   exceed the threshold.
#'
#' @details
#' At most one component can exceed half the population weight. At or
#' above that threshold, the function evaluates a one-dimensional
#' integral. For fixed `alpha` it scales the integral by the size-biased
#' probability and checks it against a positive series. For a Gamma prior,
#' it averages the conditional series at two quadrature orders. The
#' independent values must be positive and within the analytic bounds.
#' The estimated absolute error cannot exceed `1e-8`. Both that error
#' and the discrepancies must be at most `1e-7` times the estimate.
#' If the checks fail, use the bounds.
#'
#' Simulation generates successive weights until the remaining mass
#' cannot exceed the largest weight seen. If any draw remains unresolved
#' at `max_sticks`, the calculation fails. At thresholds zero and one
#' all methods return the probability (one and zero, respectively)
#' without checking simulation controls or drawing random numbers.
#'
#' @return A `wmax_tail_result` object. Check `status`, `verified` and
#'   `estimate_usable` before reporting `estimate`. For a checked
#'   numerical estimate, `lower` and `upper` give its numerical interval.
#'   The analytic limits `lower_bound` and `upper_bound` remain available
#'   when `bounds_usable` is true. With bounds alone, `estimate` is `NA`.
#'   See [wmax_tail_bounds()] for their interpretation.
#'
#'   For an interior Monte Carlo calculation, `verified` indicates
#'   whether the Hoeffding interval intersected with the analytic bounds
#'   contains the simulated proportion. The result remains approximate.
#'   Both `usable` and `estimate_usable` are false. The printed line
#'   `Verified: no` concerns the numerical estimate. Printing withholds
#'   that estimate even when the sampling check passes.
#'   Inspect `sampling` for the raw proportion, the Wilson interval and
#'   the Hoeffding interval. These describe simulation error.
#'
#' @examples
#' direct <- prob_wmax_exceeds(0.5, alpha = 1)
#' direct[c("estimate", "size_biased_tail", "estimate_usable")]
#' limits <- prob_wmax_exceeds(0.4, alpha = 1)
#' limits[c("estimate", "lower_bound", "upper_bound", "bounds_usable")]
#'
#' sim <- prob_wmax_exceeds(0.4, alpha = 1, method = "monte_carlo",
#'                          seed = 414, n = 5000)
#' sim[c("status", "verified", "estimate_usable")]
#' sim$sampling[c("raw_estimate", "hoeffding_interval_nested")]
#'
#' @concept weights_w1
#' @family functions for component weights
#' @export
prob_wmax_exceeds <- function(
    threshold, alpha = NULL, a = NULL, b = NULL,
    method = c("auto", "deterministic", "bounds", "monte_carlo"),
    rel_tol = 1e-10, abs_tol = 1e-12, subdivisions = 1000L,
    n = 250000L, seed = NULL, conf_level = 0.95,
    max_sticks = 100000L, warn_low_successes = TRUE) {
  if (length(method) > 1L && identical(
    method, c("auto", "deterministic", "bounds", "monte_carlo")
  )) {
    method <- "auto"
  }
  method <- .wmax_validate_method(method)
  specification <- .wmax_validate_specification(alpha, a, b)
  bounds <- wmax_tail_bounds(
    threshold,
    alpha = specification$alpha,
    a = specification$a,
    b = specification$b
  )

  if (bounds$threshold %in% c(0, 1)) {
    return(.wmax_boundary_result(bounds, requested_method = method))
  }
  if (identical(method, "bounds")) {
    return(.wmax_bounds_only_result(bounds, "bounds_requested"))
  }
  if (identical(method, "monte_carlo")) {
    return(.wmax_monte_carlo_result(
      bounds, specification, n, seed, conf_level, max_sticks,
      warn_low_successes
    ))
  }
  if (bounds$threshold < 0.5) {
    return(.wmax_bounds_only_result(
      bounds, "deterministic_method_unsupported_below_half"
    ))
  }

  rel_tol <- .dpprior_validate_scalar(
    rel_tol, "rel_tol", lower = 0, upper = 1e-10,
    lower_open = TRUE, .subclass = "dpprior_weight_control_error"
  )
  abs_tol <- .dpprior_validate_scalar(
    abs_tol, "abs_tol", lower = 0, upper = 1e-12,
    lower_open = TRUE, .subclass = "dpprior_weight_control_error"
  )
  subdivisions <- .dpprior_validate_count(
    subdivisions, "subdivisions", minimum = 100L,
    .subclass = "dpprior_weight_control_error"
  )

  .wmax_deterministic_result(
    bounds, specification, rel_tol, abs_tol, subdivisions
  )
}


# Rebuild only the analytic bounds. A valid-looking interval need not
# refer to the threshold and parameters in the printed heading.
.wmax_saved_bounds <- function(x) {
  params <- x[["params"]]
  if (!is.list(params) || anyDuplicated(names(params))) return(FALSE)
  ref <- tryCatch(wmax_tail_bounds(x[["threshold"]], alpha = params[["alpha"]],
                                  a = params[["a"]], b = params[["b"]]),
                  error = function(e) NULL)
  if (is.null(ref) || !identical(x[["conditioning"]], ref$conditioning)) return(FALSE)
  all(vapply(c("lower_bound", "upper_bound", "size_biased_tail"), function(key) {
    a <- x[[key]]
    b <- ref[[key]]
    .dpprior_schema_is_finite_scalar(a) && (a == b ||
      (b > 0 && b < 1 && abs(a - b) <= 16 * .Machine$double.eps * b))
  }, logical(1)))
}


# Check the claimed radius against the independent evidence already stored
# with the estimate. Printing must not rerun quadrature or consume the RNG.
.wmax_saved_check <- function(x, n) {
  threshold <- x[["threshold"]]
  point <- x[["estimate"]]
  radius <- x[["abs_error_bound"]]
  scalar <- .dpprior_schema_is_finite_scalar
  if (threshold < .5 || point <= 0 || radius > 1e-8 ||
      radius / point > 1e-7 || !isTRUE(n[["independent_passed"]])) return(FALSE)
  if (identical(x[["conditioning"]], "fixed_alpha")) {
    lo <- n[["independent_lower"]]
    hi <- n[["independent_upper"]]
    # A positive series always has nonzero rounding allowance, even when
    # the returned tail is subnormal.
    return(identical(x[["method"]],
                     "one_dimensional_quadrature_verified_by_positive_series") &&
      scalar(lo) && scalar(hi) && 0 <= lo && lo < hi && hi <= 1 &&
      max(abs(point - lo), abs(hi - point)) <= radius)
  }
  first <- n[["independent_selected"]]
  second <- n[["independent_verification"]]
  identical(x[["conditioning"]], "gamma_mixed") &&
    identical(x[["method"]], paste0("one_dimensional_quadrature_verified_by_",
                                    "gamma_quadrature_of_conditional_series")) &&
    scalar(first) && scalar(second) && first > 0 && second > 0 &&
    max(abs(first - second), abs(point - second)) <= radius
}


#' @export
print.wmax_tail_result <- function(x, digits = 6, ...) {
  conditioning <- if (identical(x$conditioning, "fixed_alpha")) {
    sprintf("fixed alpha = %.*g", digits, x$params$alpha)
  } else {
    sprintf(
      "Gamma(shape = %.*g, rate = %.*g)",
      digits, x$params$a, digits, x$params$b
    )
  }
  cat("Largest DP population weight tail (W_max)\n")
  cat(sprintf("  Status: %s\n", x$status))
  fields <- function(keys) {
    all(vapply(keys, function(k) {
      .dpprior_schema_is_finite_scalar(x[[k]]) && x[[k]] >= 0 && x[[k]] <= 1
    }, logical(1)))
  }
  bounds_ok <- !anyDuplicated(names(x)) && isTRUE(x[["bounds_usable"]]) &&
    fields(c("threshold", "lower_bound", "upper_bound")) &&
    x[["lower_bound"]] <= x[["upper_bound"]] && .wmax_saved_bounds(x)
  nested <- bounds_ok && fields(c("lower", "upper", "estimate", "abs_error_bound")) &&
    x[["lower_bound"]] <= x[["lower"]] && x[["lower"]] <= x[["estimate"]] &&
    x[["estimate"]] <= x[["upper"]] && x[["upper"]] <= x[["upper_bound"]] &&
    x[["lower"]] == max(x[["lower_bound"]], x[["estimate"]] - x[["abs_error_bound"]]) &&
    x[["upper"]] == min(x[["upper_bound"]], x[["estimate"]] + x[["abs_error_bound"]])
  valid <- nested && identical(x[["status"]], "converged") &&
    isTRUE(x[["verified"]]) && isTRUE(x[["usable"]]) && isTRUE(x[["estimate_usable"]])
  # Clipping can hide a changed error radius. Check the saved publication
  # record without recomputing the integral or drawing any samples.
  if (valid) {
    n <- x[["numerical"]]
    valid <- is.list(n) && !anyDuplicated(names(n)) &&
      if (x[["threshold"]] %in% c(0, 1)) {
        identical(x[["method"]], "probability_boundary_identity") &&
          x[["estimate"]] == 1 - x[["threshold"]] && x[["abs_error_bound"]] == 0
      } else {
        isTRUE(n[["candidate_published"]]) && .wmax_saved_check(x, n) &&
          identical(x[["estimate"]], n[["candidate"]]) &&
          identical(x[["abs_error_bound"]], n[["candidate_abs_error_bound"]]) &&
          identical(x[["lower"]], n[["candidate_lower"]]) &&
          identical(x[["upper"]], n[["candidate_upper"]])
      }
  }
  cat(sprintf("  Verified: %s\n", if (valid) "yes" else "no"))
  cat(sprintf("  Method used: %s\n", x$method))
  cat(sprintf("  Conditioning: %s\n", conditioning))
  cat(sprintf("  Threshold: %.*g\n", digits, x$threshold))
  if (valid) {
    cat(sprintf("  Estimate: %.*g\n", digits, x$estimate))
    cat(sprintf(
      "  Reported interval: [%.*g, %.*g]\n",
      digits, x$lower, digits, x$upper
    ))
  } else {
    cat("  Estimate: unavailable\n")
    if (isTRUE(x[["estimate_usable"]]) || !bounds_ok) {
      cat("  Reason: invalid_result_structure\n")
    } else if (!is.null(x$reason) && length(x$reason) == 1L &&
        !is.na(x$reason)) {
      cat(sprintf("  Reason: %s\n", x$reason))
    }
  }
  if (bounds_ok) {
    cat(sprintf(
      "  Certified W_max bounds: [%.*g, %.*g]\n",
      digits, x$lower_bound, digits, x$upper_bound
    ))
    cat(sprintf(
      "  First size-biased tail P(W_SB > threshold): %.*g\n",
      digits, x$size_biased_tail
    ))
  }
  invisible(x)
}
