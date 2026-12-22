test_that("published maximum-tail intervals agree with the saved calculation", {
  for (z in list(prob_wmax_exceeds(.5, alpha = 1), prob_wmax_exceeds(.5, a = 1, b = 1))) {
    expect_output(print(z), "Verified: yes")
    bad <- z
    bad$abs_error_bound <- .5
    expect_output(print(bad), "Verified: no")
    bad <- z
    bad$lower <- bad$upper <- bad$estimate
    expect_output(print(bad), "Verified: no")
    bad$abs_error_bound <- 0
    expect_output(print(bad), "Verified: no")
    bad <- z
    bad$numerical$candidate_lower <- NULL
    expect_output(print(bad), "Verified: no")
  }
  for (t in 0:1) {
    z <- prob_wmax_exceeds(t, alpha = 1)
    expect_output(print(z), "Verified: yes")
    z$abs_error_bound <- .5
    expect_output(print(z), "Verified: no")
  }
})

test_that("a collapsed independent fixed-alpha series cannot verify a saved result", {
  z <- prob_wmax_exceeds(.5, alpha = 1)
  z$numerical$independent_upper <- z$numerical$independent_lower
  expect_output(print(z), "Verified: no")
})

test_that("a saved largest-weight tail agrees with its method and independent error", {
  rejected <- function(x, show_bounds = TRUE) {
    view <- trimws(capture.output(print(x)))
    expect_true(all(c("Verified: no", "Estimate: unavailable",
                      "Reason: invalid_result_structure") %in% view))
    expect_identical(any(startsWith(view, "Certified W_max bounds:")), show_bounds)
  }
  for (z in list(prob_wmax_exceeds(.5, alpha = 1), prob_wmax_exceeds(.5, a = 1, b = 1))) {
    bad <- z
    bad$threshold <- .3
    rejected(bad, show_bounds = FALSE)
    bad$threshold <- .7
    rejected(bad, show_bounds = FALSE)
    bad <- z
    bad$method <- "seeded_gem_monte_carlo_exact_stopping"
    rejected(bad)
    bad <- z
    if (z$conditioning == "fixed_alpha") {
      bad$numerical$independent_lower <- .01
      bad$numerical$independent_upper <- .02
    } else {
      bad$numerical$independent_verification <- .01
    }
    rejected(bad)
  }
  for (t in 0:1) {
    bad <- prob_wmax_exceeds(t, alpha = 1)
    if (t == 0) bad$lower_bound <- .5 else bad$upper_bound <- .5
    rejected(bad, show_bounds = FALSE)
  }
  # Valid absolute budget, invalid relative budget, with a matching interval.
  z <- prob_wmax_exceeds(.5, alpha = 20)
  expect_true(z$estimate_usable)
  z$abs_error_bound <- z$numerical$candidate_abs_error_bound <- 1e-9
  z$lower <- z$numerical$candidate_lower <- max(z$lower_bound, z$estimate - 1e-9)
  z$upper <- z$numerical$candidate_upper <- min(z$upper_bound, z$estimate + 1e-9)
  rejected(z)
})
