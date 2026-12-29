test_that("adding a request to a 2.0.0 wrapper cannot approve a J=2 calibration", {
  # Saved with saveRDS(..., version = 3) in an isolated 2.0.0 session:
  # DPprior_fit(2L, target_pmf = c(.6, .4)) and DPprior_fit(2L, 1.4, .24).
  fixtures <- c("A2-KL" = "v20-wrapper-j2.rds", "A2-MN" = "v20-wrapper-j2-mn.rds")
  for (method in names(fixtures)) {
    old <- readRDS(test_path("fixtures", fixtures[[method]]))
    expect_identical(old$computation$resources$wrapper$selected_dispatch, method)
    original <- serialize(old, NULL)
    expect_identical(as.data.frame(old)$scope, "history_only")
    expect_error(.dp_tag_request(old, FALSE, 80L, NULL), class = "dpprior_schema_error")
    # Independently write the three extra fields. A fresh reader must reject
    # this combination even if no current constructor has been called.
    x <- unclass(old)
    w <- x$computation$resources$wrapper
    x$request_state <- list(
      api = "DPprior_fit", M_explicit = FALSE, M_requested = 80L,
      wrapper = w, target_request = unclass(x$target$K)[["request"]],
      diagnostics = "completed", components = .dp_diagnostic_components(x$diagnostics),
      complete = TRUE, calibration_verified = TRUE, effective_verified = TRUE,
      effective_usable = TRUE, error = NULL, original_schema = x$schema,
      calibration = .dp_request_core(x), previous = NULL)
    x$computation$resources$request_contract <- list(
      M_explicit = FALSE, initial_order = 80L, complete = TRUE, error = NULL, retry = FALSE)
    x$schema$version <- 2L
    class(x) <- class(old)
    y <- unserialize(serialize(x, NULL))
    expect_error(as.data.frame(y), class = "dpprior_schema_error")
    expect_error(DPprior_diagnostics(y), class = "dpprior_schema_error")
    anchor <- list(metric = "wsb_tail", threshold = .5, relation = "target", value = .25)
    expect_error(DPprior_dual_soft(y, anchor, lambda = .3), class = "dpprior_schema_error")
    expect_false(.dpprior_validate_object(y, collect = TRUE)$valid)
    expect_identical(serialize(old, NULL), original)
  }
})

test_that("a result/2 producer must support the extension on every route", {
  skip_on_cran()
  f <- DPprior_fit(50L, 5, 8, method = "A2-KL")
  expect_identical(as.data.frame(f)$scope, "verified")
  f$provenance$backend$package_version <- "2.0.0"
  f$computation$resources$kl_request <- NULL
  expect_error(as.data.frame(f), class = "dpprior_schema_error")

  x <- DPprior_a2_newton(50L, 5, 90)
  expect_true(x$verified && x$usable)
  expect_identical(x$schema$version, 2L)
  for (v in list(NULL, "bad", "", "2.0", "2.0.0", "2-0-0", "2.0.0.0",
                 c("2.0.0", "3.0.0"), c(v = "3.0.0"), 3L)) {
    corrupted <- x
    corrupted$inverse$backend$package_version <- v
    corrupted$provenance$backend$package_version <- v
    expect_error(as.data.frame(corrupted), class = "dpprior_schema_error")
  }
  t <- pmf_K_marginal(20L, .318588035521155, .0551473079505973,
                       compute_log_stirling(20L), M = 80L, M_verify = 160L, strict = TRUE)
  k <- DPprior_a2_kl(20L, t[-1L], method = "pmf", M = 80L)
  expect_identical(k$schema$version, 2L)
  k$provenance$backend$package_version <- "2.0.0"
  k$computation$resources$kl_request <- NULL
  expect_error(.dpprior_validate_object(k), class = "dpprior_schema_error")
})

# 2.0.0 had no independent diagnostic evidence or result/2 request.
# Replay may preserve an old record. It can never authorize a new fit.
test_that("archival diagnostic reads preserve bytes and never authorize parents", {
  skip_on_cran()
  soft <- list(metric = "wsb_tail", threshold = .5, relation = "target", value = .25)
  hard <- list(metric = "wsb_tail", threshold = .5, relation = "<=", bound = .9)
  for (file in c("v20-wrapper-j2.rds", "v20-wrapper-j2-mn.rds")) {
    old <- readRDS(test_path("fixtures", file))
    original <- serialize(old, NULL, version = 3L)
    restored <- upgrade_DPprior_object(unserialize(original))
    expect_identical(serialize(restored, NULL, version = 3L), original)
    nearby <- restored
    delta <- restored$diagnostics$weights$mean * (1 + .Machine$double.eps)
    nearby$diagnostics$weights$mean <- nearby$diagnostics$coclustering$mean <- delta
    expect_false(identical(nearby, restored))
    expect_identical(as.data.frame(nearby)$scope, "history_only")
    expect_false(.dp_parent_ready(nearby))
    row <- as.data.frame(restored)
    expect_identical(row$scope, "history_only")
    expect_identical(row$recorded_usable, old$usable)
    expect_identical(row$recorded_verified, old$verified)
    expect_identical(row$a, old$parameters$a)
    expect_identical(row$b, old$parameters$b)
    expect_identical(c(row$complete, row$usable, row$verified), rep(FALSE, 3L))
    expect_false(.dp_parent_ready(restored))
    child <- DPprior_diagnostics(restored)
    expect_identical(as.data.frame(child)$scope, "conditional_only")
    expect_identical(c(child$usable, child$verified), c(FALSE, FALSE))
    expect_error(DPprior_dual_soft(restored, soft, .3),
                 class = "dpprior_dual_soft_invalid_input")
    expect_error(DPprior_dual_hard(restored, hard), class = "dpprior_dual_fit_error")
    expect_error(.dp_tag_request(restored, FALSE, 80L, NULL),
                 class = "dpprior_schema_error")
    expect_identical(serialize(restored, NULL, version = 3L), original)
  }
})

test_that("historical diagnostics still bind values, structure and status", {
  skip_on_cran()
  for (file in c("v20-wrapper-j2.rds", "v20-wrapper-j2-mn.rds")) {
    old <- readRDS(test_path("fixtures", file))
    original <- serialize(old, NULL)
    d <- old$diagnostics
    reject <- function(change) {
      x <- old
      x$diagnostics <- change
      y <- unserialize(serialize(x, NULL))
      expect_error(as.data.frame(y), class = "dpprior_schema_error")
    }
    for (part in c("alpha", "K", "weights", "coclustering")) {
      for (key in intersect(names(d[[part]]), c("mean", "variance", "CV"))) {
        changed <- d
        changed[[part]][[key]] <- d[[part]][[key]] + 1e-9
        reject(changed)
      }
      # Still a coherent status triple, but inconsistent with recomputation.
      changed <- d
      changed[[part]]$status <- "approximate"
      changed[[part]]$usable <- changed[[part]]$verified <- FALSE
      reject(changed)
    }
    for (prob in list(d$K$pmf + c(1e-9, -1e-9), rev(d$K$pmf),
                      c(d$K$pmf, 0), matrix(d$K$pmf, 1L),
                      structure(d$K$pmf, units = "mass"), c(NA_real_, 1))) {
      changed <- d
      changed$K$pmf <- prob
      reject(changed)
    }
    changed <- d
    changed$K$M <- as.double(d$K$M)
    reject(changed)
    changed <- d
    changed$authority$absolute_tolerance <- 1e-6
    reject(changed)
    changed <- d
    changed$weights <- c(d$weights, list(mean = d$weights$mean))
    reject(changed)
    expect_identical(serialize(old, NULL), original)
  }
})

test_that("current diagnostics must agree with a new calculation", {
  skip_on_cran()
  x <- DPprior_fit(50L, 5, 8)
  expect_identical(as.data.frame(x)$scope, "verified")
  expect_true(.dp_parent_ready(x))
  expect_true("evidence" %in% names(x$diagnostics$authority))
  original <- serialize(x, NULL)
  for (field in c("mean", "variance")) {
    y <- x
    # Another computer may give a different last digit.
    y$diagnostics$K[[field]] <- x$diagnostics$K[[field]] * (1 + .Machine$double.eps)
    expect_false(identical(y$diagnostics, x$diagnostics))
    expect_identical(as.data.frame(y)$scope, "verified")
    y$diagnostics$K[[field]] <- x$diagnostics$K[[field]] * (1 + 1e-10)
    expect_error(as.data.frame(y), class = "dpprior_schema_error")
  }
  y <- x
  y$diagnostics$authority$evidence <- NULL
  expect_error(as.data.frame(y), class = "dpprior_schema_error")
  expect_identical(serialize(x, NULL), original)
})

# Controlled rounding in the result/1 comparison. No dependence
# on the reader's BLAS: compare controlled copies of the same diagnostic.
test_that("legacy rounding is componentwise and cannot hide a lost PMF tail", {
  x <- readRDS(test_path("fixtures", "v20-wrapper-j2-mn.rds"))
  raw <- unclass(x)
  ref <- raw$diagnostics[c("alpha", "K", "weights", "coclustering")]
  eps <- .Machine$double.eps
  observed <- ref
  observed$coclustering$variance <- ref$coclustering$variance * (1 + 32 * eps)
  original <- serialize(observed, NULL)
  expect_true(.dp_v20_diagnostics_match(raw, observed, ref))
  expect_identical(serialize(observed, NULL), original)
  changed <- observed
  changed$coclustering$variance <- ref$coclustering$variance * (1 + 512 * eps)
  expect_false(.dp_v20_diagnostics_match(raw, changed, ref))
  changed <- observed
  changed$weights$mean <- ref$weights$mean * (1 + eps)
  expect_false(.dp_v20_diagnostics_match(raw, changed, ref))
  changed <- observed
  changed$alpha$CV <- ref$alpha$CV * (1 + eps)
  expect_false(.dp_v20_diagnostics_match(raw, changed, ref))
  changed <- observed
  changed$K$M <- as.double(ref$K$M)
  expect_false(.dp_v20_diagnostics_match(raw, changed, ref))
  for (key in c("request_state", "integration", "origin")) {
    altered <- raw
    altered[[key]] <- list()
    expect_false(.dp_v20_diagnostics_match(altered, observed, ref))
  }
  for (key in c("request_contract", "calibration_request", "capped_requests", "kl_request")) {
    altered <- raw
    altered$computation$resources[[key]] <- list()
    expect_false(.dp_v20_diagnostics_match(altered, observed, ref))
  }
  # Challenge the comparator with a tail smaller than epsilon. At this
  # magnitude an absolute error bound would admit a missing or doubled cell.
  ref$K$pmf <- c(1, 1e-24)
  for (bad in c(0, 2e-24, 1e-24 * (1 + 512 * eps))) {
    changed <- ref
    changed$K$pmf[2L] <- bad
    expect_false(.dp_v20_diagnostics_match(raw, changed, ref))
  }
})
