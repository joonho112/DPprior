test_that("named scalar values preserve the numeric Newton and profile requests", {
  skip_on_cran()
  for (extra in list(list(a0 = c(a=1e5), b0 = c(b=1e5)),
                     list(M_verify = c(m=160)),
                     list(tol_F = c(t=1e-8), damping = c(d=TRUE),
                          use_fallback = c(f=TRUE)))) {
    call <- c(list(J=c(n=50), mu_K=c(mu=5), var_K=c(v=3.2225)), extra)
    fit <- do.call(DPprior_a2_newton, call)
    ref <- do.call(DPprior_a2_newton, lapply(call, unname))
    expect_identical(fit$parameters, ref$parameters)
    expect_true(fit$verified)
    expect_identical(fit$inverse$original, ref$inverse$original)
    bad <- fit
    bad$inverse$original$tol_F <- c(t=1e-8)
    expect_error(.dpprior_validate_object(bad), class="dpprior_schema_error")
  }
  expect_error(DPprior_a2_newton(50,5,3.2225,a0=matrix(1),b0=2),
               class="dpprior_initialization_error")
})

test_that("retained requests agree with the actual start, target, cap and orders", {
  skip_on_cran()
  for (fit in list(DPprior_a2_newton(50,5,10, tol_step=1),
                   DPprior_a2_newton(50,5,10, a0=1,b0=2, tol_F=1e-4),
                   DPprior_fit(50,5,16))) {
    expect_invisible(.dpprior_validate_object(fit))
    for (key in c("delete","mu_K","a0","tol_F","M","M_verify","damping","use_fallback")) {
      bad <- fit
      q <- bad$computation$resources$calibration_request
      if (key=="delete") q <- NULL else q[[key]] <- switch(key,
        mu_K=6, a0=999, tol_F=1e-3, M=81L, M_verify=200L, damping=FALSE, use_fallback=FALSE)
      bad$computation$resources$calibration_request <- q
      expect_error(.dpprior_validate_object(bad), class="dpprior_schema_error")
    }
  }
})

test_that("deleting wrapper or changing a producer does not erase diagnostic evidence", {
  skip_on_cran()
  for (fit in list(DPprior_fit(50,5,10),DPprior_fit(50,5,15),DPprior_fit(50,5,16))) {
    x <- fit
    x$computation$resources$wrapper <- NULL
    x$diagnostics$authority$evidence <- NULL
    expect_error(.dpprior_validate_object(x), class="dpprior_schema_error")
    d <- DPprior_diagnostics(fit)
    expect_invisible(.dpprior_validate_object(d))
    for (field in c("implementation","package_version")) {
      broken <- d
      broken$computation$resources$diagnostic_evidence <- NULL
      broken$provenance$backend[[field]] <- if (field=="implementation") "external" else "2.0.0"
      expect_error(.dpprior_validate_object(broken), class="dpprior_schema_error")
    }
  }
})

test_that("a current Newton reader checks identifiability independently of the producer", {
  skip_on_cran()
  # Simulate a defective producer in this scope only. The ordinary reader
  # must still reject K_2 as insufficient to identify two parameters.
  make_unchecked <- function() {
    local_mocked_bindings(.dp_assert_inverse = function(J, mu_K, var_K, request = NULL) {
      domain <- .dp_inverse_domain(J, mu_K, var_K)
      domain$status <- domain$code <- "interior"
      domain
    }, .package = "DPprior")
    list(DPprior_a2_newton(2L, 1.4, .24), DPprior_fit(2L, 1.4, .24))
  }
  records <- unserialize(serialize(make_unchecked(), NULL))
  for (x in records) {
    expect_error(as.data.frame(x), class = "dpprior_schema_error")
    expect_error(DPprior_diagnostics(x), class = "dpprior_schema_error")
  }
  expect_identical(as.data.frame(DPprior_fit(50L, 5, 10))$scope, "verified")
})
