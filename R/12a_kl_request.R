# Reconstruct the same domain decision used before KL discretization. The
# implied moments of a pure PMF projection are not moment-matching requests.
.dp_kl_request <- function(J, target, producer) {
  target <- unclass(target)
  pmf <- target[["pmf"]]
  request <- list(producer = producer, J = J)
  if (!is.null(pmf)) {
    .dp_assert_inverse_pmf(J, pmf, request = target$request)
    return(c(request, list(route = "pmf", pmf = as.numeric(pmf))))
  }
  moments <- .dpprior_result_target_moments(target)
  d <- .dp_assert_inverse(J, moments[["mean"]], moments[["variance"]])
  c(request, list(route = "chisq", mu_K = d$mu_K, var_K = d$var_K,
                  domain = d$status))
}

.dp_validate_kl_request <- function(raw) {
  if (is.null(raw$parameters) ||
      identical(raw$provenance$migration$adapter, "upgrade_DPprior_object"))
    return(invisible(NULL))
  resources <- raw$computation$resources
  record <- resources[["kl_request"]]
  # Genuine 2.0.0 results can be replayed as historical evidence. The absence
  # of a current request can never turn into approval after a version edit.
  if (.dp_v20_backend(raw) && !"kl_request" %in% names(resources))
    return(invisible(NULL))
  backend <- raw$provenance$backend
  rebuilt <- tryCatch(
    .dp_kl_request(raw$J, raw$target$K, backend$package_version),
    dpprior_inverse_domain_error = function(e) NULL
  )
  .dpprior_schema_require(
    !.dp_v20_backend(raw) && !is.null(rebuilt) &&
      identical(backend$implementation, "R/12_a2_kl.R:DPprior_a2_kl") &&
      identical(record, rebuilt) && identical(resources[["target_route"]], rebuilt$route),
    "kl_request", "result.computation.resources.kl_request",
    "the original admissible KL request, input route and producing version")
  invisible(NULL)
}
