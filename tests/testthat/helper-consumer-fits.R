# Reuse only fixed, deterministic inputs. Mutation tests get their own copies.
.consumer_fixture <- function(make) {
  force(make)
  saved <- NULL
  function() {
    if (is.null(saved)) saved <<- serialize(make(), NULL, version = 3L)
    unserialize(saved)
  }
}

.consumer_a1 <- .consumer_fixture(function() {
  DPprior_fit(
    20L, mu_K = 4, confidence = "medium", method = "A1",
    check_diagnostics = FALSE
  )
})

.consumer_a2 <- .consumer_fixture(function() {
  DPprior_fit(
    20L, 4, 8, method = "A2-MN", M = 80L,
    check_diagnostics = FALSE
  )
})

.consumer_hard <- .consumer_fixture(function() {
  fit <- DPprior_fit(
    50L, 3, 10, method = "A2-MN", M = 80L,
    check_diagnostics = FALSE
  )
  DPprior_dual_hard(
    fit,
    list(
      metric = "wsb_tail", threshold = 0.5,
      relation = "<=", bound = 0.25
    ),
    M = 20L, M_verify = 60L,
    control = list(
      scan_points = 9L, scan_keep = 5L,
      profile_starts = 2L, maxit = 100L
    )
  )
})

.consumer_soft <- .consumer_fixture(function() {
  DPprior_dual_soft(
    .consumer_a2(),
    list(
      metric = "wsb_tail", relation = "target",
      threshold = 0.5, value = 0.3
    ),
    lambda = 1, M_fit = 80L, M_verify = 160L
  )
})

.consumer_legacy <- .consumer_fixture(function() {
  suppressWarnings(DPprior_dual(
    .consumer_a2(),
    list(prob = list(threshold = 0.5, value = 0.3)),
    lambda = 1, M = 80L
  ))
})

.consumer_kl50 <- .consumer_fixture(function() {
  DPprior_fit(
    50L, 5, 8, method = "A2-KL", M = 80L,
    check_diagnostics = TRUE
  )
})
