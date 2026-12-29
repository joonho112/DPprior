# A second look for the soft method. Its optimizers are local. They can stop on
# a flat part of the loss, for example where a quantile is one to rounding or
# close to a fixed concentration, although another prior has a much smaller
# loss. The local checks at the solution cannot see this.
#
# The scan calculates the loss on a wide grid of Gamma parameters with one fast
# rule for the integrals and improves the best grid points. Its values only
# suggest a starting point. A fit is never returned from here.

.DP_SOFT_SCAN_STEP <- 0.02
.DP_SOFT_SCAN_MARGIN <- 1e-7

# The loss as a function of log(a) and log(b).
.dp_soft_scan_loss <- function(J, target_K, target, lambda, scales) {
  x <- seq(-25, 16, by = .DP_SOFT_SCAN_STEP)
  alpha <- exp(x)
  mean_K <- mean_K_given_alpha(J, alpha)
  var_K <- var_K_given_alpha(J, alpha)
  edge <- exp(range(x) + c(-0.5, 0.5) * .DP_SOFT_SCAN_STEP)

  average <- function(a, b) {
    if (a > 1000) {
      # The rule on the grid is too coarse for a narrow distribution. Three
      # points match its first two moments.
      at <- a / b * (1 + c(-1, 0, 1) * sqrt(3 / a))
      w <- c(1, 4, 1) / 6
      m <- mean_K_given_alpha(J, at)
      v <- var_K_given_alpha(J, at)
      share <- 1 / (1 + at)
    } else {
      # Beyond the grid the units form one cluster or all differ.
      w <- c(exp(a * (log(b) + x) - b * alpha - lgamma(a)) * .DP_SOFT_SCAN_STEP,
             stats::pgamma(edge[1L], a, b),
             stats::pgamma(edge[2L], a, b, lower.tail = FALSE))
      m <- c(mean_K, 1, J)
      v <- c(var_K, 0, 0)
      share <- c(1 / (1 + alpha), 1, 0)
      w <- w / sum(w)
    }
    center <- sum(w * m)
    c(center, sum(w * (v + (m - center)^2)), sum(w * share))
  }
  tail <- function(a, b) exp(-a * log1p(-log1p(-target$threshold) / b))
  function(eta) {
    a <- exp(eta[1L])
    b <- exp(eta[2L])
    value <- average(a, b)
    weight <- switch(target$metric,
      wsb_tail = tail(a, b),
      wsb_mean = value[3L],
      wsb_quantile = -expm1(-b * expm1(-log1p(-target$probability) / a)),
      wmax_tail_upper = min(1, tail(a, b) / target$threshold)
    )
    loss <- lambda * (((value[1L] - target_K$mu_K) / scales[["mean"]])^2 +
                        ((value[2L] - target_K$var_K) / scales[["variance"]])^2) +
      (1 - lambda) * .dpprior_soft_weight_loss(weight, target)$value
    if (is.finite(loss)) loss else Inf
  }
}

.dp_soft_scan <- function(J, target_K, target, lambda, scales, log_bounds) {
  loss <- .dp_soft_scan_loss(J, target_K, target, lambda, scales)
  inside <- function(eta) pmin(pmax(eta, log_bounds[1L]), log_bounds[2L])
  log_shape <- log(10) * c(seq(-2, 3, by = 0.5), 4, 6)
  log_alpha <- seq(-7, 13, by = 0.125)
  value <- outer(log_shape, log_alpha, Vectorize(
    function(s, m) loss(inside(c(s, s - m)))
  ))
  # Grid points no worse than their neighbours, the best ones first.
  n <- dim(value)
  wide <- matrix(Inf, n[1L] + 2L, n[2L] + 2L)
  wide[seq_len(n[1L]) + 1L, seq_len(n[2L]) + 1L] <- value
  low <- is.finite(value)
  for (i in -1:1) for (j in -1:1) {
    low <- low & value <= wide[seq_len(n[1L]) + 1L + i, seq_len(n[2L]) + 1L + j]
  }
  best <- which(low, arr.ind = TRUE)
  best <- best[order(value[low]), , drop = FALSE]
  found <- list(eta = NULL, loss = Inf)
  for (k in seq_len(min(4L, nrow(best)))) {
    start <- inside(c(log_shape[best[k, 1L]],
                      log_shape[best[k, 1L]] - log_alpha[best[k, 2L]]))
    end <- stats::optim(start, function(eta) loss(inside(eta)),
                        control = list(maxit = 200, reltol = 1e-10))
    if (end$value < found$loss) found <- list(eta = inside(end$par), loss = end$value)
  }
  found
}

# Starting values of a prior with a clearly smaller loss than `result`, or NULL.
# An approximate result of a search with too few iterations is left as it is.
.dp_soft_better_start <- function(result, fit_info, target, lambda, scales,
                                  log_bounds) {
  raw <- unclass(result)
  attempts <- raw$computation$attempts
  if (!length(attempts)) return(NULL)
  limited <- identical(raw$status, "approximate") &&
    identical(as.integer(attempts[[1L]]$exit_code), 1L)
  if (!raw$status %in% c("converged", "boundary", "approximate") || limited) {
    return(NULL)
  }
  scan <- .dp_soft_scan(fit_info$J, fit_info$target_K, target, lambda, scales,
                        log_bounds)
  if (scan$loss < raw$tradeoff$total_loss - .DP_SOFT_SCAN_MARGIN) scan
}
