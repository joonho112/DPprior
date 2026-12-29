# Archived 1.1.0 values in exact hexadecimal floating point. These portable
# fixtures were checked against the original RDS, not produced by the reader.
.v11_archived_wrapper_dominance <- function() {
  structure(list(a = 0x1.68806f5b881e9p+0, b = 0x1.13b5813fece01p+0,
      J = 0x1.9p+5, target = list(mu_K = 0x1.4p+2, var_K = 0x1.4p+3,
          var_K_used = 0x1.4p+3, confidence = NULL, type = "moments"),
      method = "A2-MN", status = "success", converged = TRUE, iterations = 7L,
      termination = "residual", fit = list(mu_K = 0x1.3ffffffff41dep+2,
          var_K = 0x1.4000000035da6p+3, residual = 0x1.b1703ffdfcf96p-32),
      solver_diagnostics = list(a0 = 0x1.5555555555555p+1, b0 = 0x1.4dd37251d67cap+1,
          tol_F = 0x1.5798ee2308c3ap-27, tol_step = 0x1.b7cdfd9d7bdbbp-34,
          M = 80L, fallback_used = FALSE), trace = structure(list(
          iter = 1:7, a = c(0x1.5555555555555p+1, 0x1.ae71a615f016cp-1,
          0x1.4a58ba7273352p+0, 0x1.6799c32ca6c0ep+0, 0x1.687f9062d1581p+0,
          0x1.68806eafc787cp+0, 0x1.68806f5b881e9p+0), b = c(0x1.4dd37251d67cap+1,
          0x1.413a0c51f6c04p-1, 0x1.fa47a5c632bfp-1, 0x1.1309406b43a26p+0,
          0x1.13b4e07dc4d88p+0, 0x1.13b580c57011bp+0, 0x1.13b5813fece01p+0
          ), M1 = c(0x1.1a87eb4c30ad6p+2, 0x1.38e3917a14c4p+2,
          0x1.3dea5eebaa688p+2, 0x1.3ff0e4675fde1p+2, 0x1.3fffed532794cp+2,
          0x1.3ffffff09c06bp+2, 0x1.3ffffffff41dep+2), V = c(0x1.6792aecef706p+2,
          0x1.b18f40d12eab4p+3, 0x1.4e830a6999ae8p+3, 0x1.4067877d5ffdcp+3,
          0x1.40005c871d79p+3, 0x1.40000045c3618p+3, 0x1.4000000035da6p+3
          ), residual = c(0x1.1aeb4d4eeb9c4p+2, 0x1.c675ff0752cb2p+1,
          0x1.d19382789caabp-2, 0x1.9f37c78157fb8p-7, 0x1.73fdb475c211cp-15,
          0x1.18becf5cd00c4p-23, 0x1.b1703ffdfcf96p-32), step = c(0x1p+0,
          0x1p+0, 0x1p+0, 0x1p+0, 0x1p+0, 0x1p+0, NA), det_Jlog = c(-0x1.dcb1fa9ab47fdp+2,
          -0x1.c329d264db3c8p+4, -0x1.4ba8d86472d24p+4, -0x1.3adb6cad35516p+4,
          -0x1.3a5efcf4f93ebp+4, -0x1.3a5e918674c68p+4, -0x1.3a5e913672397p+4
          )), row.names = c(NA, -7L), class = "data.frame"), diagnostics = structure(list(
          J = 50L, a = 0x1.68806f5b881e9p+0, b = 0x1.13b5813fece01p+0,
          alpha = list(mean = 0x1.4ebb36ea629dp+0, sd = 0x1.1a12e0a6f8dd4p+0,
              cv = 0x1.af74ad9f06f78p-1, median = 0x1.03ad6c70e9b2fp+0,
              quantiles = c(q5 = 0x1.1a0384dca9c7fp-3, q25 = 0x1.02c81df9ea916p-1,
              q50 = 0x1.03ad6c70e9b2fp+0, q75 = 0x1.cbc57b358cd4fp+0,
              q95 = 0x1.bd544025523f3p+1)), K = list(mean = 0x1.3ffffffff41dep+2,
              var = 0x1.4000000035da6p+3, sd = 0x1.94c583adc7c47p+1,
              mode = 3L, median = 4L, quantiles = c(q5 = 1L, q25 = 3L,
              q50 = 4L, q75 = 7L, q95 = 11L), pmf = c(0x1.b7ad325ff5ffcp-4,
              0x1.15b4657faa45ap-3, 0x1.1e842f71ae5e4p-3, 0x1.0c4714fdec9c2p-3,
              0x1.d6e325d0f1a6ap-4, 0x1.890e0902a30fcp-4, 0x1.3a8f7de090113p-4,
              0x1.e51217a2bf295p-5, 0x1.6971df78221cbp-5, 0x1.04d042e2d4975p-5,
              0x1.6cfda60bf2292p-6, 0x1.efb96010b125cp-7, 0x1.46e24c41a25d7p-7,
              0x1.a2b3abda3d67ap-8, 0x1.047302f2b6b05p-8, 0x1.3aa8e850d32dep-9,
              0x1.710f4e97bbb4dp-10, 0x1.a40c63dbb366ap-11, 0x1.cfaabdd2ff331p-12,
              0x1.f00c993c7ed29p-13, 0x1.00f8b30e865ddp-13, 0x1.019b97c8a4e4cp-14,
              0x1.f33dff4401787p-16, 0x1.d315ee201e66fp-17, 0x1.a569993d69985p-18,
              0x1.6e24a244379afp-19, 0x1.31e55a8cee203p-20, 0x1.eaaab920cb8b1p-22,
              0x1.79157bed8fba8p-23, 0x1.152150f1c668cp-24, 0x1.84ad229e932c3p-26,
              0x1.036e066b03c31p-27, 0x1.48bc52a5a86bap-29, 0x1.8a30aa76fa05fp-31,
              0x1.bdc1adb16ecbfp-33, 0x1.d981f9125aad5p-35, 0x1.d6649edb280e1p-37,
              0x1.b2c9bb92503c1p-39, 0x1.73b44f6c84d8cp-41, 0x1.23defd4812138p-43,
              0x1.a185729c0d602p-46, 0x1.0d4bafc096da5p-48, 0x1.3562d62093c35p-51,
              0x1.379cd80b53276p-54, 0x1.0d87dcd24b194p-57, 0x1.854883c06e493p-61,
              0x1.c2a0bb5cf0ccep-65, 0x1.87f1ecbcdd871p-69, 0x1.c75b93869333p-74,
              0x1.08fbe8bc5c587p-79)), weights = list(mean = 0x1.0900a53a31b76p-1,
              median = 0x1.fbc2cffe97cf4p-2, quantiles = c(q5 = 0x1.40d5a2c810bcp-5,
              q25 = 0x1.bb94ef10aa2fp-3, q50 = 0x1.fbc2cffe97cf4p-2,
              q75 = 0x1.abd1ccd90a91bp-1, q95 = 0x1.ffd24f073b319p-1
              ), prob_exceeds = c(prob_gt_0.5 = 0x1.fca51088d1a1fp-2,
              prob_gt_0.9 = 0x1.9934922839641p-3), dominance_risk = "high"),
          coclustering = list(mean = 0x1.0900a53a31b76p-1, var = 0x1.31bd7fa06513p-4,
              sd = 0x1.17c4513d6dc12p-2, interpretation = "High prior co-clustering: most unit pairs expected in same cluster"),
          warnings = c("HIGH DOMINANCE RISK: P(w1 > 0.5) = 49.7% exceeds 40%",
          "NEAR-DEGENERATE RISK: P(w1 > 0.9) = 20.0% exceeds 15%"
          )), class = "DPprior_diagnostics"), dominance_warning = TRUE), class = "DPprior_fit")
}

.v11_archived_wrapper_no_dom <- function() {
  structure(list(a = 0x1.964f0c9ab89b8p+1, b = 0x1.ab6f0eb36f87dp-2,
      J = 0x1.9p+5, target = list(mu_K = 0x1.ep+3, var_K = 0x1.ep+4,
          var_K_used = 0x1.ep+4, confidence = NULL, type = "moments"),
      method = "A2-MN", status = "success", converged = TRUE, iterations = 6L,
      termination = "residual", fit = list(mu_K = 0x1.dfffffffff9e9p+3,
          var_K = 0x1.e00000000579p+4, residual = 0x1.5e76325b428cp-34),
      solver_diagnostics = list(a0 = 0x1.88p+3, b0 = 0x1.b625860b69839p+1,
          tol_F = 0x1.5798ee2308c3ap-27, tol_step = 0x1.b7cdfd9d7bdbbp-34,
          M = 80L, fallback_used = FALSE), trace = structure(list(
          iter = 1:6, a = c(0x1.8800000000001p+3, 0x1.f60319cbcbf25p-1,
          0x1.7bc1ec8469fe8p+1, 0x1.95b3dcc2610cdp+1, 0x1.964ef54d5e29fp+1,
          0x1.964f0c9ab89b8p+1), b = c(0x1.b625860b69839p+1, 0x1.65d4f386c16a2p-3,
          0x1.9197db1a8830ap-2, 0x1.aacd4c2a93c19p-2, 0x1.ab6ef66818a53p-2,
          0x1.ab6f0eb36f87dp-2), M1 = c(0x1.41a15406cebbcp+3, 0x1.6ee8723230b8cp+3,
          0x1.dce57fbf7ae72p+3, 0x1.dff56de3ee963p+3, 0x1.dffffe6b070a5p+3,
          0x1.dfffffffff9e9p+3), V = c(0x1.2a855713c18b8p+3, 0x1.96dc9b21fe338p+5,
          0x1.f3a9c5c8f638p+4, 0x1.e07461acedb7p+4, 0x1.e0001174b8ddp+4,
          0x1.e00000000579p+4), residual = c(0x1.54162d0dfdd9bp+4,
          0x1.527aeb5b912f5p+4, 0x1.3b96c55f755cap+0, 0x1.d20188cf23f4ep-6,
          0x1.1794eaa615c27p-16, 0x1.5e76325b428cp-34), step = c(0x1p-1,
          0x1p+0, 0x1p+0, 0x1p+0, 0x1p+0, NA), det_Jlog = c(-0x1.30d70723a3a75p+4,
          -0x1.ee27612b89ea9p+7, -0x1.650b206b2a27p+7, -0x1.54da57e58258cp+7,
          -0x1.5474387b267aap+7, -0x1.5474292683813p+7)), row.names = c(NA,
      -6L), class = "data.frame"), diagnostics = structure(list(
          J = 50L, a = 0x1.964f0c9ab89b8p+1, b = 0x1.ab6f0eb36f87dp-2,
          alpha = list(mean = 0x1.e6b209a182c74p+2, sd = 0x1.112bb5589ca67p+2,
              cv = 0x1.1f5fa2f7b34ccp-1, median = 0x1.b4a70078aaed1p+2,
              quantiles = c(q5 = 0x1.168598d49cab1p+1, q25 = 0x1.1e113bd89910ap+2,
              q50 = 0x1.b4a70078aaed1p+2, q75 = 0x1.3c9a76af6bd83p+3,
              q95 = 0x1.f68a09ba92f5cp+3)), K = list(mean = 0x1.dfffffffff9e9p+3,
              var = 0x1.e00000000579p+4, sd = 0x1.5e8add236c588p+2,
              mode = 14L, median = 15L, quantiles = c(q5 = 6L,
              q25 = 11L, q50 = 15L, q75 = 19L, q95 = 24L), pmf = c(0x1.35c5449a65bc3p-11,
              0x1.1a1d51c151e3p-9, 0x1.450507cabb3f2p-8, 0x1.2bd97e6a1e797p-7,
              0x1.e21023ffdc23p-7, 0x1.5fd1c50e601ddp-6, 0x1.dd456b28f3c2ap-6,
              0x1.314bc043a7464p-5, 0x1.73ed57799352fp-5, 0x1.b25f9a80b29a6p-5,
              0x1.e8abfb40e9b96p-5, 0x1.09b46813ec548p-4, 0x1.18027a3145ca4p-4,
              0x1.1e7e1cfd67b15p-4, 0x1.1cf80a21dc553p-4, 0x1.13d17c1fdba53p-4,
              0x1.03ec19687331ep-4, 0x1.dd1cfae4dd88fp-5, 0x1.aa81ebba12b0ep-5,
              0x1.734d88fb8e6a9p-5, 0x1.3ab0c1fe1473cp-5, 0x1.03859248a156ap-5,
              0x1.a03c0022ddf7fp-6, 0x1.444e44e161837p-6, 0x1.ea83ca5b43391p-7,
              0x1.67a3a86699facp-7, 0x1.fe99f910a03c1p-8, 0x1.5e69d7a170828p-8,
              0x1.d02d170e96a72p-9, 0x1.28239ecf8f462p-9, 0x1.6b3331d2c3aa9p-10,
              0x1.ab200633fbfe4p-11, 0x1.e05682bd911f4p-12, 0x1.017e5668c7fbbp-12,
              0x1.06495a7c1dfe3p-13, 0x1.f9ae0df728837p-15, 0x1.cb4395addde59p-16,
              0x1.86f4fe8eaf294p-17, 0x1.3614dac7e58d2p-18, 0x1.c711e437d536bp-20,
              0x1.325d3ed007a9fp-21, 0x1.76a36c9c4d241p-23, 0x1.9ae58723404ep-25,
              0x1.8dd7f55c7b467p-27, 0x1.4d14033ce9218p-29, 0x1.d4c97cce94c67p-32,
              0x1.0a2ae8737d044p-34, 0x1.c92e064378c4fp-38, 0x1.07eabaf8408d4p-41,
              0x1.332c738f72af1p-46)), weights = list(mean = 0x1.327e8755c10dfp-3,
              median = 0x1.8cb19efd97008p-4, quantiles = c(q5 = 0x1.bc1eeae49138p-8,
              q25 = 0x1.3e0aa09a57a3p-5, q50 = 0x1.8cb19efd97008p-4,
              q75 = 0x1.a27ff2be9b3dcp-3, q95 = 0x1.ec2f3a2dd0e3ep-2
              ), prob_exceeds = c(prob_gt_0.5 = 0x1.6ec656267c048p-5,
              prob_gt_0.9 = 0x1.55b21ccc56cbfp-9), dominance_risk = "low"),
          coclustering = list(mean = 0x1.327e8755c10dfp-3, var = 0x1.964174a2d53b2p-7,
              sd = 0x1.c812c7d47a8dcp-4, interpretation = "Low prior co-clustering: units likely in different clusters"),
          warnings = character(0)), class = "DPprior_diagnostics")), class = "DPprior_fit")
}

.v11_archived_direct_a1 <- function() {
  structure(list(a = 0x1.5555555555555p+1, b = 0x1.4dd37251d67cap+1,
      J = 0x1.9p+5, target = list(mu_K = 0x1.4p+2, var_K = 0x1.4p+3,
          type = "moments"), method = "A1", status = "success",
      scaling = "log", cJ = 0x1.f4bd2b7ac1bafp+1, var_K_used = 0x1.4p+3,
      converged = TRUE, iterations = 0L, fit = NULL, diagnostics = NULL,
      trace = NULL), class = "DPprior_fit")
}

.v11_archived_dual <- function() {
  structure(list(a = 0x1.e3ca6ee894e8bp+0, b = 0x1.44ac777a7eddcp+0,
      J = 0x1.9p+5, target = list(mu_K = 0x1.4p+2, var_K = 0x1.4p+3,
          var_K_used = 0x1.4p+3, confidence = NULL, type = "moments"),
      method = "dual-anchor", converged = TRUE, iterations = 18L,
      fit = list(mu_K = 0x1.60993808b08e1p+2, var_K = 0x1.3b746194a7fc8p+3,
          residual = 0x1.0ebd253f8a4b3p-1), dual_anchor = list(
          w1_target = list(prob = list(threshold = 0x1p-1, value = 0x1p-2)),
          lambda = 0x1p-1, loss_type = "relative", w1_achieved = list(
              mean = 0x1.e1b13230a004ep-2, prob_gt_50 = 0x1.c134ea1f33903p-2,
              prob_gt_90 = 0x1.218fdc140675p-3), K_loss = 0x1.5aa9dbd486a18p-7,
          w_loss = 0x1.23a1a7e5fd12dp-5, total_loss = 0x1.7a4c1edb1ebb3p-6,
          init = list(a = 0x1.68806f5b881e9p+0, b = 0x1.13b5813fece01p+0),
          scaling = NULL, optim = list(convergence = 0L, value = 0x1.7a4c1edb1ebb3p-6,
              counts = c(`function` = 18L, gradient = 13L)))), class = "DPprior_fit")
}

.v11_archived_a1 <- function() {
  structure(list(a = 0x1.5555555555555p+1, b = 0x1.4dd37251d67cap+1,
      J = 0x1.9p+5, target = list(mu_K = 0x1.4p+2, var_K = 0x1.4p+3,
          var_K_used = 0x1.4p+3, confidence = NULL, type = "moments"),
      method = "A1", status = "success", converged = TRUE, iterations = 0L,
      termination = NA_character_, fit = list(mu_K = 0x1.1a87eb4c30ad6p+2,
          var_K = 0x1.6792aecef706p+2, residual = 0x1.1aeb4d4eeb9c4p+2),
      solver_diagnostics = NULL, trace = NULL, diagnostics = structure(list(
          J = 50L, a = 0x1.5555555555555p+1, b = 0x1.4dd37251d67cap+1,
          alpha = list(mean = 0x1.05c1d4b4adc89p+0, sd = 0x1.4095f25b4a3a6p-1,
              cv = 0x1.3988e1409212ep-1, median = 0x1.cbbae0cb23e11p-1,
              quantiles = c(q5 = 0x1.ffc4482c1453dp-3, q25 = 0x1.1fcc51a688696p-1,
              q50 = 0x1.cbbae0cb23e11p-1, q75 = 0x1.592ed50e8f654p+0,
              q95 = 0x1.1c41001cc279dp+1)), K = list(mean = 0x1.1a87eb4c30ad6p+2,
              var = 0x1.6792aecef706p+2, sd = 0x1.2f6607aa2ef78p+1,
              mode = 3L, median = 4L, quantiles = c(q5 = 1L, q25 = 3L,
              q50 = 4L, q75 = 6L, q95 = 9L), pmf = c(0x1.46072dd559a34p-4,
              0x1.2e1c7a2889892p-3, 0x1.6962afb57ec3p-3, 0x1.5b35330ea2df3p-3,
              0x1.212ea7b0c1eadp-3, 0x1.b13bda7d01341p-4, 0x1.2a03ad639cc7dp-4,
              0x1.7d738e3f46f46p-5, 0x1.ca38d9951e38fp-6, 0x1.03dde844867f3p-6,
              0x1.17856534ffde1p-7, 0x1.1e092c9a4849ap-8, 0x1.171e75eac0db4p-9,
              0x1.042e08f3720e1p-10, 0x1.cfed4d9e05742p-12, 0x1.8bf36bc0b047dp-13,
              0x1.43b0d916f483dp-14, 0x1.fb17f16ad05dbp-16, 0x1.7ca0bef0f966cp-17,
              0x1.11c10597c29cbp-18, 0x1.7935e92ba9e02p-20, 0x1.f1afe75b39b7bp-22,
              0x1.3a314d7c9196fp-23, 0x1.7b5a829fca1a6p-25, 0x1.b59bf8b096fd3p-27,
              0x1.e1cde3fe75938p-29, 0x1.f9ad689f5f2b5p-31, 0x1.f93d42a7eb05cp-33,
              0x1.dfcd6a8b7dd63p-35, 0x1.b051026c366d1p-37, 0x1.70d96e2737334p-39,
              0x1.29527b9620ccfp-41, 0x1.c3b6d7bc36dadp-44, 0x1.4270d6f9917cfp-46,
              0x1.af2642b36ebb7p-49, 0x1.0cfaafdda0b4dp-51, 0x1.37d59223c79ddp-54,
              0x1.4e3e2a83ce79cp-57, 0x1.4952b4f7c44a9p-60, 0x1.283cade61792bp-63,
              0x1.e29c819bab861p-67, 0x1.607936f27d592p-70, 0x1.c7f9f9d03a461p-74,
              0x1.012798915f2fp-77, 0x1.ef85bada7192dp-82, 0x1.8c85bea1da1adp-86,
              0x1.fa08cdd15258ap-91, 0x1.e2d075bca6b02p-96, 0x1.3229a83e2e352p-101,
              0x1.83205dc8fd911p-108)), weights = list(mean = 0x1.13239ae0271f3p-1,
              median = 0x1.13ec043f28f2fp-1, quantiles = c(q5 = 0x1.9498f7ac85d3p-5,
              q25 = 0x1.07315e772539p-2, q50 = 0x1.13ec043f28f2fp-1,
              q75 = 0x1.a97ecd934b305p-1, q95 = 0x1.fdb74b06fca2dp-1
              ), prob_exceeds = c(prob_gt_0.5 = 0x1.11191967a1ea1p-1,
              prob_gt_0.9 = 0x1.7ad907711a623p-3), dominance_risk = "high"),
          coclustering = list(mean = 0x1.13239ae0271f3p-1, var = 0x1.f9d4cc29baccdp-5,
              sd = 0x1.fce801873a947p-3, interpretation = "High prior co-clustering: most unit pairs expected in same cluster"),
          warnings = c("HIGH DOMINANCE RISK: P(w1 > 0.5) = 53.3% exceeds 40%",
          "NEAR-DEGENERATE RISK: P(w1 > 0.9) = 18.5% exceeds 15%"
          )), class = "DPprior_diagnostics"), dominance_warning = TRUE), class = "DPprior_fit")
}

# The archived direct solver and no-diagnostics wrapper have the same
# parameter values, trace and solver diagnostics as the full wrapper.
.v11_sources <- function() {
  full <- .v11_archived_wrapper_dominance()
  bare <- full
  bare$dominance_warning <- bare$diagnostics <- NULL
  direct <- bare
  names(direct)[names(direct) == "solver_diagnostics"] <- "diagnostics"
  direct$target <- direct$target[c("mu_K", "var_K", "type")]
  list(wrapper_dominance = full, wrapper_no_dom = .v11_archived_wrapper_no_dom(),
       wrapper_nodiag = bare, direct_a2 = direct, direct_a1 = .v11_archived_direct_a1(),
       dual = .v11_archived_dual())
}

.v11_read <- function(x, allow_legacy = FALSE) {
  expect_warning(
    result <- upgrade_DPprior_object(x, verify = TRUE, allow_legacy = allow_legacy),
    class = "dpprior_legacy_object_warning"
  )
  result
}

test_that("six genuine 1.1.0 paths preserve the original and grant no current approval", {
  skip_on_cran()
  inputs <- .v11_sources()
  for (k in names(inputs)) {
    x <- inputs[[k]]
    before <- serialize(x, NULL)
    expect_identical(.dpprior_detect_schema(x), "DPprior/1.1/fit")
    for (opt in c(FALSE, TRUE)) {
      if (k == "dual") {
        err <- tryCatch(upgrade_DPprior_object(x, allow_legacy = opt), error = identity)
        expect_s3_class(err, "dpprior_legacy_object_error")
        expect_identical(err$code, "legacy_dual_read_only")
        expect_match(err$upgrade_action, "isolated DPprior 1.1.0", fixed = TRUE)
        expect_error(.dpprior_require_schema(x, "fit", allow_legacy = opt),
                     class = "dpprior_legacy_object_error")
      } else {
        z <- .v11_read(x, opt)
        expect_identical(.dpprior_validate_object(unserialize(serialize(z, NULL))), z)
        expect_identical(z$usable, k == "direct_a1" && opt)
        expect_false(z$verified)
        expect_false(.dp_parent_ready(z))
        expect_identical(.dp_effective_state(z)$scope, "history_only")
        expect_false(.dp_effective_state(z)$usable)
        expect_false(.dp_effective_state(z)$verified)
        src <- z$compatibility$views$source
        expect_identical(src$source_digest, .dpprior_legacy_digest(x))
        expect_identical(src$source_fields, names(x))
        expect_identical(src$source_parameters[c("a", "b", "J")],
                         unclass(x)[c("a", "b", "J")])
        if (k != "direct_a1") expect_null(z$parameters)
      }
      expect_identical(serialize(x, NULL), before)
    }
  }
})

test_that("v1.1 warnings, risks and numerical values survive as historical evidence", {
  skip_on_cran()
  full <- .v11_archived_wrapper_dominance()
  no_flag <- full
  no_flag$dominance_warning <- NULL
  for (x in list(full, .v11_archived_a1(), no_flag, full$diagnostics,
                 .v11_archived_wrapper_no_dom())) {
    z <- .v11_read(x, TRUE)
    a <- z$compatibility$views$source$diagnostic_archive
    d <- if (inherits(x, "DPprior_diagnostics")) x else x$diagnostics
    expect_identical(a$risk, d$weights$dominance_risk)
    expect_identical(a$warning_count, length(d$warnings))
    expect_identical(a$warnings, if (length(d$warnings)) d$warnings)
    expect_identical(a$flag, if ("dominance_warning" %in% names(x)) "present" else "unknown")
    expect_identical(a$alpha, d$alpha)
    expect_identical(a$K, d$K)
    expect_identical(a$weights, d$weights[1:4])
    expect_identical(a$coclustering, d$coclustering)
    expect_false(a$fit_eligible)
    expect_false(.dp_effective_state(z)$usable)
    expect_false(.dp_effective_state(z)$verified)
    if (inherits(x, "DPprior_diagnostics")) {
      expect_true(z$verification$passed)
      expect_identical(z$computation$resources$diagnostic_contract, "component_integration")
      expect_false(is.null(z$computation$resources$diagnostic_evidence$K))
      z$computation$resources$diagnostic_evidence <- NULL
      expect_error(.dpprior_validate_object(z), class = "dpprior_schema_error")
    } else {
      expect_false(z$usable)
      expect_false(z$verified)
    }
  }
})

test_that("invalid 1.1.0 shape, warning, support and source mutations fail closed", {
  skip_on_cran()
  full <- .v11_archived_wrapper_dominance()
  mutations <- list(
    function(x) { class(x) <- c("DPprior_fit", "extra"); x },
    function(x) { names(x)[14] <- "dominance"; x },
    function(x) { names(x)[14] <- "diagnostics"; x },
    function(x) { names(x)[c(1, 2)] <- names(x)[c(2, 1)]; x },
    function(x) { x$method <- "A1"; x },
    function(x) { x$solver_diagnostics$M <- 1.2; x },
    function(x) { x$solver_diagnostics$fallback_used <- 1; x },
    function(x) { x$solver_diagnostics <- NULL; x },
    function(x) { x$dominance_warning <- FALSE; x },
    function(x) { x$dominance_warning <- 1L; x },
    function(x) { x$dominance_warning <- NA; x },
    function(x) { x$dominance_warning <- c(TRUE, TRUE); x },
    function(x) { x$dominance_warning <- structure(TRUE, class = "flag"); x },
    function(x) { x$target$type <- "chisq"; x },
    function(x) { x$target$mu_K <- 0.4; x },
    function(x) { x$target$mu_K <- 4.5; x$target$var_K <- x$target$var_K_used <- 0.2; x },
    function(x) { x$fit$mu_K <- x$J + 1; x },
    function(x) { x$diagnostics$a <- x$a + 0.01; x },
    function(x) { class(x$diagnostics) <- NULL; x },
    function(x) { names(x$diagnostics$K)[1] <- "m"; x },
    function(x) { x$diagnostics$K$pmf <- c(0, x$diagnostics$K$pmf); x },
    function(x) { x$diagnostics$K$pmf <- rev(x$diagnostics$K$pmf); x },
    function(x) { x$diagnostics$K$mode <- 0; x },
    function(x) { x$diagnostics$weights$dominance_risk <- "low"; x },
    function(x) { x$diagnostics$weights$prob_exceeds[1] <- 0.1; x },
    function(x) { x$diagnostics$warnings <- rev(x$diagnostics$warnings); x },
    function(x) { x$diagnostics$warnings <- NULL; x },
    function(x) { x$diagnostics$warnings <- character(); x }
  )
  for (change in mutations) {
    x <- change(full)
    before <- serialize(x, NULL)
    expect_error(upgrade_DPprior_object(x, verify = FALSE, allow_legacy = TRUE),
                 class = "dpprior_serialization_error")
    expect_identical(serialize(x, NULL), before)
  }
  low <- .v11_archived_wrapper_no_dom()
  low$diagnostics$warnings <- numeric()
  expect_error(upgrade_DPprior_object(low), class = "dpprior_legacy_object_error")
  low <- .v11_archived_wrapper_no_dom()
  low$dominance_warning <- TRUE
  expect_error(upgrade_DPprior_object(low), class = "dpprior_legacy_object_error")
  for (x in list(full, full$diagnostics, .v11_archived_a1())) {
    z <- .v11_read(x)
    for (change in list(
      function(a) NULL, function(a) { a$risk <- "low"; a },
      function(a) { a$flag <- "absent"; a },
      function(a) { a$warning_count <- 0L; a },
      function(a) { a$warnings <- "changed"; a },
      function(a) { a$fit_eligible <- TRUE; a },
      function(a) { a$source_digest <- "changed"; a },
      function(a) { a$K$pmf <- rev(a$K$pmf); a }
    )) {
      forged <- z
      forged$compatibility$views$source$diagnostic_archive <-
        change(z$compatibility$views$source$diagnostic_archive)
      expect_error(.dpprior_validate_object(forged), class = "dpprior_schema_error")
    }
  }
})

test_that("upgraded A1 records identify a consistent migration destination", {
  for (opt in c(FALSE, TRUE)) {
    x <- .v11_read(.v11_archived_direct_a1(), opt)
    for (version in c("abc", "1.1.0", "9.9.9", "3.1.0")) {
      bad <- x
      bad$provenance$backend$package_version <- version
      expect_error(as.data.frame(bad), class = "dpprior_schema_error")
    }
    for (version in c("2.1.0", "3.1.0")) {
      held <- x
      held$provenance$backend$package_version <- version
      held$target$K$provenance$backend$package_version <- version
      expect_identical(as.data.frame(held)$scope, "history_only")
    }
  }
})
