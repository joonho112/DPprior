# =============================================================================
# Module 01: Log-Stirling Numbers of the First Kind
# =============================================================================
#
# This module provides numerically stable computation of unsigned Stirling
# numbers of the first kind |s(J,k)| in log-space.
#
# Theory Background:
# -----------------
# The unsigned Stirling numbers of the first kind |s(J,k)| count the number
# of permutations of J elements with exactly k disjoint cycles.
#
# They satisfy the recurrence:
#   |s(J,k)| = |s(J-1,k-1)| + (J-1) * |s(J-1,k)|
#
# with boundary conditions:
#   |s(0,0)| = 1
#   |s(J,0)| = 0  for J >= 1
#   |s(J,J)| = 1  for all J
#
# For the Antoniak distribution (exact PMF of K_J | alpha in a DP):
#   P(K_J = k | alpha) = |s(J,k)| * alpha^k / (alpha)_J
#
# where (alpha)_J = alpha * (alpha+1) * ... * (alpha+J-1) is the rising factorial.
#
# Author: JoonHo Lee (jlee296@ua.edu)
# Date: December 2025
# Part of: DPprior R Package
# Reference: Lee (2026), Sections 2--3
# =============================================================================


# Keep one session-local table: a table computed to J_max contains every
# smaller table.  The cache is deliberately bounded to one matrix so repeated
# PMF calls do not repeatedly allocate O(J^2) memory or grow memory without a
# deterministic limit.
.dpprior_stirling_cache <- local({
  cache <- new.env(parent = emptyenv())
  cache$logS <- NULL
  cache$max_J <- -1L
  cache$hits <- 0L
  cache$misses <- 0L
  cache
})


#' Inspect the Stirling table retained in this session
#'
#' [compute_log_stirling()] keeps the largest table computed so far.
#' A request for the same or a smaller size uses its leading rows
#' and columns. A larger request replaces the table.
#'
#' @return A list with the storage rule (`policy`), largest size
#'   (`max_J`), counts of requests served from the table (`hits`)
#'   or requiring a new table (`misses`), and the number of tables
#'   (`entries`) and their size in `bytes`. An empty cache has
#'   `entries = 0` and `max_J = -1`.
#'
#' @keywords internal
.stirling_cache_info <- function() {
  list(
    policy = "single-largest-table",
    max_J = .dpprior_stirling_cache$max_J,
    hits = .dpprior_stirling_cache$hits,
    misses = .dpprior_stirling_cache$misses,
    entries = if (is.null(.dpprior_stirling_cache$logS)) 0L else 1L,
    bytes = if (is.null(.dpprior_stirling_cache$logS)) {
      0
    } else {
      as.numeric(utils::object.size(.dpprior_stirling_cache$logS))
    }
  )
}


#' Discard the Stirling table for this session
#'
#' Reset the stored table and both request counters before timing a
#' fresh call to [compute_log_stirling()]. Previously returned matrices
#' remain available to their callers.
#'
#' @return `TRUE`, invisibly.
#'
#' @keywords internal
.clear_stirling_cache <- function() {
  .dpprior_stirling_cache$logS <- NULL
  .dpprior_stirling_cache$max_J <- -1L
  .dpprior_stirling_cache$hits <- 0L
  .dpprior_stirling_cache$misses <- 0L
  invisible(TRUE)
}


#' Tabulate unsigned Stirling numbers of the first kind on the log scale
#'
#' The number \eqn{|s(J,k)|} counts permutations of \eqn{J} elements
#' with exactly \eqn{k} disjoint cycles. These numbers enter the
#' distribution of the number of occupied clusters at a fixed
#' concentration parameter. The table includes all sizes from zero
#' through `J_max`.
#'
#' @param J_max Largest size to include, an integer from 0 to 500.
#'
#' @details
#' Write \eqn{L_{J,k} = \log |s(J,k)|}{L_(J,k) = log |s(J,k)|}. For \eqn{1 \le k < J}{1 <= k < J}, the
#' recursion adds two counts on the log scale using [logsumexp()].
#' \deqn{L_{J,k} = \mathrm{logsumexp}\left(
#'   L_{J-1,k-1}, \log(J-1) + L_{J-1,k}\right).}{L_(J,k) = logsumexp(L_(J-1,k-1), log(J-1) + L_(J-1,k)).}
#'
#' Computing a new table takes time and space proportional to the
#' square of `J_max`. Each session keeps only the largest table
#' computed so far and reuses it for smaller requests.
#'
#' @return A numeric matrix with `J_max + 1` rows and as many columns.
#'   Entry `[J + 1, k + 1]` gives the natural logarithm of the count.
#'   The first row represents `J = 0` and the first column represents
#'   `k = 0`. The diagonal, including `[1, 1]`, is zero because each
#'   count is one. Counts above the diagonal and below the first
#'   entry of the first column are zero, represented by `-Inf`.
#'
#' @examples
#' logS <- compute_log_stirling(5)
#' exp(logS[5, 3])                # 11 permutations of 4 elements with 2 cycles
#' exp(logS[6, 4])                # 35 permutations of 5 elements with 3 cycles
#' sum(exp(logS[5, ]))            # All 4! permutations
#'
#' @references
#' Antoniak, C. E. (1974). Mixtures of Dirichlet Processes with Applications
#' to Bayesian Nonparametric Problems. \emph{The Annals of Statistics},
#' 2(6), 1152-1174.
#'
#' @seealso [validate_stirling()], [pmf_K_given_alpha()].
#'
#' @export
compute_log_stirling <- function(J_max) {
  # Input validation
  if (!.dpprior_is_plain_numeric(J_max) || length(J_max) != 1L || !is.finite(J_max) ||
      J_max != floor(J_max) || J_max < 0L) {
    .dpprior_abort_legacy_numeric(
      "J_max must be a non-negative integer", J_max, "J_max",
      "non-negative integer", "dpprior_count_error",
      scalar = TRUE, integer = TRUE
    )
  }
  if (J_max > .MAX_J_DEFAULT) {
    .dpprior_abort_invalid(
      sprintf("J_max exceeds maximum supported value (%d)", .MAX_J_DEFAULT),
      c("dpprior_count_error", "dpprior_bounds_error"), "J_max", J_max,
      sprintf("<= %d", .MAX_J_DEFAULT), "bounds"
    )
  }
  
  J_max <- as.integer(J_max)

  # A cached table for a larger J contains the requested leading submatrix.
  # Subsetting returns an ordinary matrix and preserves the public API.
  if (!is.null(.dpprior_stirling_cache$logS) &&
      .dpprior_stirling_cache$max_J >= J_max) {
    .dpprior_stirling_cache$hits <- .dpprior_stirling_cache$hits + 1L
    idx <- seq_len(J_max + 1L)
    return(.dpprior_stirling_cache$logS[idx, idx, drop = FALSE])
  }

  .dpprior_stirling_cache$misses <- .dpprior_stirling_cache$misses + 1L
  
  # Initialize matrix with -Inf (log(0))
  logS <- matrix(-Inf, nrow = J_max + 1L, ncol = J_max + 1L)
  
  # Boundary: s(0,0) = 1 -> log = 0
  logS[1L, 1L] <- 0
  
  # Handle J_max = 0 case
  if (J_max == 0L) {
    .dpprior_stirling_cache$logS <- logS
    .dpprior_stirling_cache$max_J <- J_max
    return(logS)
  }
  
  # Fill recursively using log-space operations
  for (J in seq_len(J_max)) {
    # s(J, J) = 1 -> log = 0
    logS[J + 1L, J + 1L] <- 0
    
    # s(J, k) for 1 <= k < J using recurrence:
    # |s(J,k)| = |s(J-1,k-1)| + (J-1)|s(J-1,k)|
    # In log-space: logsumexp(L[J-1,k-1], log(J-1) + L[J-1,k])
    if (J >= 2L) {
      log_Jm1 <- log(J - 1L)
      for (k in seq_len(J - 1L)) {
        # term1: log|s(J-1, k-1)| = logS[J, k]
        # term2: log((J-1) * |s(J-1, k)|) = log(J-1) + logS[J, k+1]
        term1 <- logS[J, k]
        term2 <- log_Jm1 + logS[J, k + 1L]
        logS[J + 1L, k + 1L] <- logsumexp(term1, term2)
      }
    }
    
    # s(J, 0) = 0 (already -Inf)
  }
  
  .dpprior_stirling_cache$logS <- logS
  .dpprior_stirling_cache$max_J <- J_max

  logS
}


#' Look up a log Stirling number for a cluster count
#'
#' Use row `J + 1` and column `k + 1` in the table of unsigned Stirling
#' numbers of the first kind.
#'
#' @param J Number of units, a nonnegative integer.
#' @param k Integer count of occupied clusters.
#' @param logS Square matrix from [compute_log_stirling()].
#'
#' @return The natural logarithm \eqn{\log |s(J,k)|}{log |s(J,k)|} for `1 <= k <= J`.
#'   A missing row for such a count raises an error. Other integer
#'   counts give `-Inf`, including `k = 0` when `J = 0`. The table itself
#'   stores zero in its first cell.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(10)
#' exp(DPprior:::get_log_stirling(4, 2, logS))  # 11
#' DPprior:::get_log_stirling(4, 5, logS)
#' DPprior:::get_log_stirling(4, 0, logS)
#' }
#' @seealso [compute_log_stirling()].
#'
#' @keywords internal
get_log_stirling <- function(J, k, logS) {
  # Validate logS
  if (!is.matrix(logS) || nrow(logS) != ncol(logS)) {
    stop("logS must be a square matrix returned by compute_log_stirling()",
         call. = FALSE)
  }
  
  # Validate J
  if (!is.numeric(J) || length(J) != 1L || !is.finite(J) ||
      J != floor(J) || J < 0L) {
    stop("J must be a non-negative integer", call. = FALSE)
  }
  
  # Validate k
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k != floor(k)) {
    stop("k must be an integer", call. = FALSE)
  }
  
  # Per package convention, k must be in {1,...,J} for valid Stirling numbers
  if (k < 1L || k > J) {
    return(-Inf)
  }
  
  # Check matrix bounds
  if (J + 1L > nrow(logS)) {
    stop(sprintf("J=%d exceeds precomputed matrix size (J_max=%d)", 
                 J, nrow(logS) - 1L), call. = FALSE)
  }
  
  # Return the value (R is 1-indexed)
  logS[J + 1L, k + 1L]
}


#' Check selected entries in a log Stirling table
#'
#' Compare up to four unsigned Stirling numbers of the first kind
#' with their known values. A table through `J = 10` includes all
#' four checks.
#'
#' @param logS A matrix returned by [compute_log_stirling()].
#' @param verbose If `TRUE` (the default), report which checks passed,
#'   failed, or were skipped.
#'
#' @details
#' After exponentiating and rounding each available entry, the function
#' checks \eqn{|s(4,2)| = 11}, \eqn{|s(5,3)| = 35},
#' \eqn{|s(6,3)| = 225}, and \eqn{|s(10,5)| = 269325}.
#'
#' @return `TRUE` if all entries checked agree. The function skips
#'   entries beyond the size of the table. For `J_max < 4` it returns
#'   `TRUE` without checking any entries. An input that is not a square
#'   matrix returns `FALSE`.
#'
#' @examples
#' logS <- compute_log_stirling(10)
#' validate_stirling(logS)
#' validate_stirling(compute_log_stirling(4))  # Only the first check applies
#'
#' @export
validate_stirling <- function(logS, verbose = TRUE) {
  if (!is.matrix(logS) || nrow(logS) != ncol(logS)) {
    if (verbose) message("FAIL: logS is not a valid square matrix")
    return(FALSE)
  }
  
  # Known reference values
  known_values <- data.frame(
    J = c(4L, 5L, 6L, 10L),
    k = c(2L, 3L, 3L, 5L),
    expected = c(11, 35, 225, 269325)
  )
  
  J_max <- nrow(logS) - 1L
  all_passed <- TRUE
  
  for (i in seq_len(nrow(known_values))) {
    J <- known_values$J[i]
    k <- known_values$k[i]
    expected <- known_values$expected[i]
    
    # Skip if matrix is too small
    if (J > J_max) {
      if (verbose) {
        message(sprintf("SKIP: |s(%d,%d)| - matrix too small", J, k))
      }
      next
    }
    
    computed <- round(exp(logS[J + 1L, k + 1L]))
    passed <- (abs(computed - expected) < 0.5)
    all_passed <- all_passed && passed
    
    if (verbose) {
      status <- if (passed) "PASS" else "FAIL"
      message(sprintf("%s: |s(%d,%d)| = %d (expected %d)", 
                      status, J, k, computed, expected))
    }
  }
  
  all_passed
}


#' Check row sums of unsigned Stirling numbers
#'
#' Each permutation of \eqn{J} elements has a unique number of cycles.
#' Adding the counts over all possible cycle counts therefore gives
#' \deqn{\sum_{k=1}^{J} |s(J,k)| = J!.}{sum(k=1,...,J) |s(J,k)| = J!.}
#' The comparison uses [logsumexp_vec()] for the log of the sum and
#' adds the logarithms of the integers from one to `J` for the log
#' factorial.
#'
#' @param logS Square matrix from [compute_log_stirling()].
#' @param J_values Positive integer sizes to check, by default `2:10`.
#' @param tolerance Absolute tolerance on the log scale (default `1e-10`).
#' @param verbose If `TRUE`, report each comparison and any skipped row.
#'
#' @return `TRUE` if each absolute difference is strictly less than
#'   `tolerance`. Sizes beyond the table are skipped. The result is
#'   also `TRUE` when no rows were checked.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(15)
#' DPprior:::verify_stirling_row_sum(logS, J_values = 2:10)
#' }
#' @keywords internal
verify_stirling_row_sum <- function(logS, J_values = 2:10,
                                     tolerance = 1e-10, verbose = TRUE) {
  if (!is.matrix(logS) || nrow(logS) != ncol(logS)) {
    stop("logS must be a square matrix returned by compute_log_stirling()",
         call. = FALSE)
  }
  
  all_passed <- TRUE
  J_max <- nrow(logS) - 1L
  
  for (J in J_values) {
    if (J > J_max) {
      if (verbose) {
        message(sprintf("SKIP: J=%d exceeds matrix dimensions", J))
      }
      next
    }
    
    # log(sum_{k=1}^{J} |s(J,k)|)
    log_row_sum <- logsumexp_vec(logS[J + 1L, 2L:(J + 1L)])
    
    # log(J!)
    log_factorial <- sum(log(seq_len(J)))
    
    error <- abs(log_row_sum - log_factorial)
    passed <- error < tolerance
    all_passed <- all_passed && passed
    
    if (verbose) {
      status <- if (passed) "PASS" else "FAIL"
      message(sprintf("%s: sum_k |s(%d,k)| = %d! [error = %.2e]",
                      status, J, J, error))
    }
  }
  
  all_passed
}


#' Extract the log Stirling numbers for one sample size
#'
#' Read row `J + 1` of the table, omitting the first column for
#' zero cycles and any columns beyond `J` cycles.
#'
#' @param J Positive integer size covered by the table.
#' @param logS Square matrix from [compute_log_stirling()].
#'
#' @return A numeric vector of length `J`. Element `k` contains
#'   \eqn{\log |s(J,k)|}{log |s(J,k)|} for \eqn{k = 1,\ldots,J}{k = 1,...,J}. An unavailable
#'   row raises an error.
#'
#' @examples
#' \dontrun{
#' logS <- compute_log_stirling(10)
#' log_s_row <- DPprior:::get_stirling_row(5, logS)
#' exp(log_s_row)  # Counts for one through five cycles
#' }
#' @keywords internal
get_stirling_row <- function(J, logS) {
  if (!is.matrix(logS) || nrow(logS) != ncol(logS)) {
    stop("logS must be a square matrix returned by compute_log_stirling()",
         call. = FALSE)
  }
  if (!is.numeric(J) || length(J) != 1L || !is.finite(J) ||
      J != floor(J) || J < 1L) {
    stop("J must be a positive integer", call. = FALSE)
  }
  if (J + 1L > nrow(logS)) {
    stop(sprintf("J=%d exceeds precomputed matrix size (J_max=%d)",
                 J, nrow(logS) - 1L), call. = FALSE)
  }
  
  logS[J + 1L, 2L:(J + 1L)]
}
