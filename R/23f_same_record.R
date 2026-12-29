# Two computers can differ in the last digits of the same calculation, because
# of the processor, the compiler and the mathematical library. A saved record is
# therefore compared with a new calculation up to rounding error. Everything
# that is not a double (status, counts, names, structure) must be the same.
.DP_RECORD_TOL <- 1e-11

# `spread` is the variance of K. Residuals and error estimates are small
# differences of moments, so their rounding error grows with the variance.
.dp_same_record <- function(recorded, fresh, spread = 1) {
  if (identical(recorded, fresh)) return(TRUE)
  if (typeof(recorded) != typeof(fresh) || length(recorded) != length(fresh)) return(FALSE)
  if (!is.list(recorded) && !is.double(recorded)) return(FALSE)
  if (!identical(attributes(recorded), attributes(fresh))) return(FALSE)
  if (is.double(recorded)) return(.dp_same_numbers(recorded, fresh, spread))
  recorded <- unclass(recorded)
  fresh <- unclass(fresh)
  # The number of quadrature weights that are too small for a double can also
  # change by one or two.
  near <- function(i) {
    if (.dp_same_record(recorded[[i]], fresh[[i]], spread)) return(TRUE)
    identical(names(fresh)[i], "zero_normalized_weights") && is.integer(recorded[[i]]) &&
      is.integer(fresh[[i]]) && isTRUE(abs(recorded[[i]] - fresh[[i]]) <= 2L)
  }
  for (i in seq_along(recorded)) if (!near(i)) return(FALSE)
  TRUE
}

.dp_same_numbers <- function(recorded, fresh, spread = 1) {
  x <- as.vector(unclass(recorded))
  y <- as.vector(unclass(fresh))
  finite <- is.finite(x) & is.finite(y)
  if (!identical(x[!finite], y[!finite])) return(FALSE)
  all(.dp_near(x[finite], y[finite], spread))
}

.dp_near <- function(x, y, spread = 1) {
  if (is.null(spread) || !isTRUE(is.finite(spread))) spread <- 1
  abs(x - y) <= .DP_RECORD_TOL * (max(1, spread / 50) + pmax(abs(x), abs(y)))
}

# When a cumulative probability equals a quantile's level, or two counts share
# the largest probability, rounding decides which count a calculation reports.
# The evidence marks such a summary as unresolved. Another computer may then
# have recorded any count that is possible within rounding error.
.dp_same_diagnostic_evidence <- function(recorded, truth) {
  fresh <- truth$evidence
  old <- if (is.list(recorded) && is.list(recorded[["K"]])) recorded[["K"]][["discrete"]]
  new <- fresh$K$discrete
  p <- truth$selected$K$pmf
  if (is.list(old) && is.list(new) && length(new$reference_error) == 1L) {
    slack <- 2 * new$reference_error + .DP_RECORD_TOL
    cdf <- cumsum(p)
    unresolved <- function(key) identical(old[[key]], FALSE) && identical(new[[key]], FALSE)
    count <- function(x, like) {
      is.integer(x) && identical(attributes(x), attributes(like)) &&
        length(x) == length(like) && all(x %in% seq_along(p))
    }
    for (side in c("selected", "verification")) {
      x <- old[[side]]
      y <- new[[side]]
      if (!is.list(x) || !is.list(y)) next
      if (unresolved("mode_resolved") && count(x$mode, y$mode) &&
          max(p) - p[[x$mode]] <= slack) x$mode <- y$mode
      q <- x$quantiles
      if (unresolved("quantiles_resolved") && count(q, y$quantiles) &&
          identical(x$median, q[["q50"]]) &&
          all(c(0, cdf)[q] <= new$probabilities + slack) &&
          all(cdf[q] >= new$probabilities - slack)) {
        x$quantiles <- y$quantiles
        x$median <- y$median
      }
      recorded[["K"]][["discrete"]][[side]] <- x
    }
  }
  .dp_same_record(recorded, fresh, truth$selected$K[["variance"]])
}
