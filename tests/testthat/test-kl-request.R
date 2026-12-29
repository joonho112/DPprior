test_that("direct KL requires an admissible request independently of version labels", {
  skip_on_cran()
  m <- DPprior_a2_kl(50L, list(mu_K = 5, var_K = 8), method = "chisq")
  expect_identical(as.data.frame(m)$scope, "verified")
  expect_identical(m$computation$resources$kl_request$domain, "interior")
  for (v in c("2.0", "2.0.1", m$provenance$backend$package_version)) {
    x <- m
    x$provenance$backend$package_version <- v
    x$target$K$provenance$backend$package_version <- v
    x$computation$resources$kl_request <- NULL
    expect_error(as.data.frame(x), class = "dpprior_schema_error")
    expect_error(DPprior_diagnostics(x), class = "dpprior_schema_error")
  }
  x <- m
  x$computation$resources$kl_request$var_K <- 8.01
  expect_error(as.data.frame(x), class = "dpprior_schema_error")
  x <- m
  x$computation$resources$target_route <- "pmf"
  expect_error(as.data.frame(x), class = "dpprior_schema_error")
  expect_error(.dp_kl_request(2L, DPprior_target_K(2L, target_pmf = c(.6, .4)), "v"),
               class = "dpprior_nonidentifiable_error")
  expect_error(.dp_kl_request(5L, DPprior_target_K(5L, 2, .6), "v"),
               class = "dpprior_infeasible_error")
  pmf <- m$achieved$K$pmf
  x <- DPprior_a2_kl(50L, pmf, method = "pmf")
  expect_identical(x$computation$resources$kl_request$pmf, as.numeric(pmf))
  x$computation$resources$kl_request$pmf <- rev(pmf)
  expect_error(.dpprior_validate_object(x), class = "dpprior_schema_error")
})
