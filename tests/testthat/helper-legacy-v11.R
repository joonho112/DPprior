# Real 1.1.0 diagnostics for the J = 20 migration test parameters.
# Captured at full precision so package tests need no historical install.
.legacy_v11_diagnostics <- function() {
  structure(list(J = 20L, a = 0x1.45b12b5c0fc8p+0, b = 0x1.29588f284bec4p-1,
      alpha = list(mean = 0x1.186794366762fp+1, sd = 0x1.f13351ef961a8p+0,
          cv = 0x1.c5ed66f659a88p-1, median = 0x1.a69e139504aaap+0,
          quantiles = c(q5 = 0x1.878c95904fef8p-3, q25 = 0x1.91346ec65d3b8p-1,
          q50 = 0x1.a69e139504aaap+0, q75 = 0x1.82b9d88b52907p+1,
          q95 = 0x1.822f69dbda03ap+2)), K = list(mean = 0x1.4000000003bd9p+2,
          var = 0x1.ffffffffde044p+2, sd = 0x1.6a09e667e7b8fp+1,
          mode = 4L, median = 5L, quantiles = c(q5 = 1L, q25 = 3L,
          q50 = 5L, q75 = 7L, q95 = 10L), pmf = c(0x1.7d1c19eecf34bp-4,
          0x1.f46e7468156ep-4, 0x1.139359314a5fbp-3, 0x1.13b09f3851585p-3,
          0x1.004617e7c02eep-3, 0x1.be7180848118cp-4, 0x1.6d4328fcfa046p-4,
          0x1.18733509daf3p-4, 0x1.92d74a2be395fp-5, 0x1.0d3701d802808p-5,
          0x1.4c68d83b731efp-6, 0x1.779a8b82437efp-7, 0x1.7fb3fce33e70cp-8,
          0x1.5cda7ce742794p-9, 0x1.1478362958e9bp-10, 0x1.7340760b35deep-12,
          0x1.9549b7dde89a9p-14, 0x1.510a81b621fdp-16, 0x1.7b5cea186713p-19,
          0x1.b12f7cd3db387p-23)), weights = list(mean = 0x1.ae3ee1ec6fd4ap-2,
          median = 0x1.5f9e3be4c13aap-2, quantiles = c(q5 = 0x1.82d28aa8d4d8p-6,
          q25 = 0x1.1899ee2fd9d1p-3, q50 = 0x1.5f9e3be4c13aap-2,
          q75 = 0x1.5d3a1bb8ac3abp-1, q95 = 0x1.fdfc0a8dc7d13p-1
          ), prob_exceeds = c(prob_gt_0.5 = 0x1.78f3873fa1e34p-2,
          prob_gt_0.9 = 0x1.0aac00aea4ce3p-3), dominance_risk = "moderate"),
      coclustering = list(mean = 0x1.ae3ee1ec6fd4ap-2, var = 0x1.29504bc9963cdp-4,
          sd = 0x1.13e2733068b27p-2, interpretation = "Moderate prior co-clustering"),
      warnings = character(0)), class = "DPprior_diagnostics")
}

# Reader-only regression fixture. Recreate the *already serialized* result/1
# layout that 2.x formerly wrote for a synthetic 13-field dual input. The
# current public upgrade path must reject both 9- and 13-field dual inputs.
.legacy_v11_old_dual_result <- function(source, verify, allow_legacy) {
  raw <- unclass(source)
  schema <- "DPprior/1.1/fit"
  method <- "dual-anchor"
  mode <- "dual_legacy"
  contract <- "v1.1_path_scaled_soft_equality_loss"
  target <- list(metric = "wsb_tail", relation = "target", value = 0.3,
                 threshold = 0.5, probability = NULL)
  weight <- .dpprior_new_weight_target(
    request = target, normalized = target, used = target, metric = "wsb_tail",
    relation = "target", operator = "target", value = 0.3, threshold = 0.5,
    estimand = "P(W_SB > threshold)", units = "probability", certification = list(),
    provenance = list(source_schema = schema, transformation = NULL,
                      selection = NULL, legacy_request = raw$dual_anchor$w1_target,
                      legacy_semantics = "soft_equality_target_not_a_hard_certificate")
  )
  src <- .dpprior_upgrade_source_summary(source, schema)
  src$public_candidate_quarantined <- FALSE
  src$required_action <- "refit_with_current_API"
  audit <- if (verify) .dpprior_upgrade_fixed_candidate_audit(raw, mode, NULL)
  stored <- .dpprior_upgrade_stored_achieved(raw, mode, schema)
  stored$achieved$weight <- list(metric = "wsb_tail", value = 0.368,
                                 source = "legacy_serialized_selected_values")
  params <- .dpprior_new_parameters(raw$a, raw$b, "Gamma(shape=a, rate=b)")
  truth <- .dpprior_upgrade_fit_truth(mode)
  .dpprior_new_fit(
    mode = mode, method = method, J = as.integer(raw$J), status = "approximate",
    usable = allow_legacy, verified = FALSE,
    message = paste(
      "Migrated v1.1 candidate is approximate and unverified because optimizer",
      "selection and independent verification lineage were not serialized;",
      "refit is required for decision readiness."
    ),
    parameters = params,
    target = list(K = .dpprior_upgrade_target(raw, mode, schema), weight = weight),
    achieved = stored$achieved, residuals = stored$residuals,
    tolerances = truth$tolerances,
    computation = .dpprior_upgrade_computation(method, truth$controls, mode = mode),
    verification = .dpprior_upgrade_fit_verification(
      params, stored$achieved, stored$residuals, truth$tolerances
    ),
    provenance = .dpprior_upgrade_provenance(
      method, schema, .dpprior_upgrade_missing_evidence(mode),
      approximation_opt_in = allow_legacy, legacy_active = TRUE,
      legacy_contract = contract
    ),
    compatibility = .dpprior_upgrade_compatibility(src, audit),
    extension = list(legacy = list(
      contract = contract, lambda = 1, losses = list(K_loss = 0, loss_type = "relative"),
      approximation_opt_in = allow_legacy, warning_code = "legacy_object_upgraded"
    ))
  )
}
