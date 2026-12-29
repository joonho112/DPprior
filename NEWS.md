# DPprior 3.0.1

This version corrects numerical problems in 3.0.0. Most fits are
unchanged. If you used 3.0.0 for a weight adjustment or for a prior with
a small rate, refit it from the original inputs and compare the results.

* With a small Gamma rate, `DPprior_dual_hard()` could return parameters
  far from the best ones and report them as verified. For 6 units with
  mean 3.66879 and variance 2.93082, a limit of 0.25 on the probability
  that a weight exceeds one half gave shape 1.000 and rate 0.187 at
  `M = 160`. The solution is 0.549 and 0.0603. The default settings
  were affected as well. In other cases the function stopped although a
  solution exists.
* `DPprior_dual_soft()` and `compute_tradeoff_curve()` left some points
  unverified for the same reason. Both dual methods now search a second
  time when such a numerical check fails. The second search uses a numerical
  Laplace transform. Two separate integrals over the log concentration
  then calculate and verify the moments at the solution.
  `computation$resources$K_integration` records the methods and the reason.
* `DPprior_dual_hard()` no longer approves a solution when it has seen
  a feasible point with a smaller loss that failed a numerical check.
  With a tolerance of zero it no longer discards the solution because
  of rounding error in the constraint. A bound of zero or one that no
  Gamma prior can reach now gives an input error at that tolerance.
* `DPprior_dual_soft()` checks that its loss is no larger than the loss
  of the count fit. A worse solution could pass with a user-supplied
  `start` if the count fit had a very small rate or lay outside `log_bounds`.
* The soft search stopped slightly early. The fitted weight statistic
  could be wrong in the sixth decimal place, enough to change a decision
  at a cutoff. The first optimizer now uses `factr = 10` and
  `ndeps = 1e-5` unless `control$primary` says otherwise. Fitted
  values can change in the last digits printed.
* The smallest soft loss can belong to a fixed concentration, which no
  finite shape and rate describe. This is most common with a small
  `lambda`. 3.0.0 often stopped at an arbitrary large shape and reported
  convergence. The search now usually reaches the upper limit in
  `log_bounds`, with status `"boundary"`. The result is usable if its
  shape is at least 10,000 and fixing the concentration would hardly
  change the fitted values. `DPprior_dual_soft()` gives the exact rule.
  The message says that the prior leaves almost no uncertainty about the
  concentration.
* `DPprior_dual_soft()` could stop on a flat part of the loss, far from
  the best solution, for example where a quantile is almost one. It now
  compares the loss with values on a wide grid of parameters and searches
  again if another part of the grid has a smaller loss.
* Plots of a Gamma prior with a very large shape no longer miss its peak.
* For a target variance only slightly above its lower limit,
  `DPprior_fit()` could accept the wrong shape. For 10 units with mean
  9.99 and variance 0.00998602 it returned 245,628 instead of 962.2.
  The moments must now agree to within a small fraction of the distance
  from the limit, also in `DPprior_a2_newton()`. If rounding error hides
  that distance, the fit stops with a numerical limit error.
* Two counts can have the same largest probability. With 3 units and a
  mean of 2 this happens whenever the variance exceeds 2/3. The diagnostics
  treated such a tie as a failed check and `DPprior_fit()` stopped.
  They now report the smallest count and mark the tie. See
  `Mode_K_J_tied`, a new column in `summary()` and `as.data.frame()` for
  diagnostics, and the help for `mode_K_marginal()`.
* A result saved with `saveRDS()` on one computer often could not be read
  on another with a different operating system or processor, because the
  last digits of the two calculations differ. Such differences are now
  accepted, also in results saved by 3.0.0.
* Results saved by 3.0.0 can still be read. They keep the values and
  the status recorded at the time, including any affected by these problems.

# DPprior 3.0.0

* Install 3.0.0 in a separate library. Start a clean R session with that
  library first. See the [installation instructions](https://joonho112.github.io/DPprior/#choose-the-version-for-your-analysis).
  The package still requires R 4.0.0 or later. Running the development
  tests requires testthat 3.2.1 or later.
* Keep DPprior 2.0.0 (commit 16919d3) to
  [reproduce the paper](https://joonho112.github.io/DPprior-paper-replication/).
  Lee's paper is in press at the *Journal of Educational and Behavioral
  Statistics*. The [preprint](https://arxiv.org/abs/2602.06301v3) is
  version 3 on arXiv. Use `citation("DPprior")` to cite the method and
  the installed software separately.
* Keep the 1.1.0 library for the original Studio analysis. The
  [Explorer](https://joonho112.github.io/dpprior-explorer/) uses tables
  from 2.0.0 and independent integration in R. Check which version
  produced any results you export.

### Starting a new analysis

* With two units the count distribution cannot identify both Gamma
  parameters. Use 3 to 500 units to fit a count target. The package
  distinguishes impossible variances, limiting cases and numerical
  failures.
* For an interval, specify the family. `normal_proxy` uses a central
  normal approximation. `maxent_moments` uses the mean and variance
  of a discrete maximum entropy distribution. `maxent` retains that
  distribution. Check the probability the fitted prior assigns to
  the interval.
* `DPprior_fit()` still uses medium confidence by default. With low
  confidence and A2-MN, if the moments pass but a numerical check of
  the diagnostics fails, the function can retry once at 160 and 320
  nodes. Supplying `M` disables the retry. Integer and double inputs
  for the same scalar give the same result.
* Read `status`, `scope`, `complete`, `verified` and `usable` together
  in `as.data.frame(fit)`. A count fit can have all three flags true
  with scope `"fit_only"`. Repeat it with diagnostics before using it
  in a model. Check for scope `"verified"` and three true flags, then
  inspect the prior. Use `fit$parameters$a` and `fit$parameters$b`
  for shape and rate in place of `fit$a` and `fit$b`.

### Adjusting the weights

* Start each call to `DPprior_dual_soft()` or `DPprior_dual_hard()`
  from the original count fit. A previous adjustment cannot serve as
  the starting fit, even at a soft endpoint or when the hard constraint
  left the count fit unchanged. The older equality criterion in
  `DPprior_dual()` remains available for historical comparisons with
  a warning.
* Both methods accept named numeric scalars. In soft fits replace
  `M_f` and `M_v` with `M_fit` and `M_verify`. The exact name `M` is
  also accepted for `M_fit`. If two attempts have identical loss,
  the successful one takes precedence. Both remain in the record.
* For a hard constraint, the absolute and relative tolerances must
  each lie between 0 and 1e-6 inclusive. If the first attempt fails,
  the optimizer may try again when the constraint holds with room
  to spare and the verified count loss is nearly zero. The first
  attempt remains in the record.
* Trade-off curves now record the same metric and relation as single
  fits for `prob`, `<=` and `>=`. Use plain strings for metrics and
  relations. These may have names. For a soft fit,
  `dual_anchor_diagnostics()` retains its first three columns and adds
  `dual_status`, `dual_scope`, `dual_verified` and `dual_usable`.
* A verified hard fit is for sensitivity analysis. An active weight
  constraint can give status `"boundary"` while the parameters remain
  inside the search region. A solution at a limit of the parameter
  search requires review.

### Numerical checks and known limitations

* A direct call to `DPprior_a1()` can fail if `J`, `mu_K` or `var_K`
  retains a name. For example, extract a target mean from a named
  vector with `x[["mean"]]` or `unname(x["mean"])`.
* Independent integration now checks count moments, the probability
  of one cluster, the count distribution and weight summaries. When
  two Gauss-Laguerre orders agree on an inaccurate result, the package
  can retain an alternative calculation. For weight adjustments, an
  independent integral checks both sets of moments and the reported
  values, including solutions at a search limit. See
  `origin$independent_K` for checks on the original count fit. A result
  previously accepted at the same order can now be approximate.
* `kl_divergence_K()` verifies the fitted log probabilities before
  returning the divergence. Use `M` from 10 to 256. An unsupported
  verification order or an unresolved distribution gives an error.
* A2-KL can stop on a flat part of the objective. For 100 units, a
  target mean of 1.05 and variance of 0.09895, the default search gave
  a divergence of 0.00318423 after a change in starting values, compared
  with 0.00281084 in 2.0.0. Convergence and numerical checks do not
  establish a minimum. Compare tolerances, fitted probabilities and
  distances to the search limits.
* Checks of the largest weight now examine each independent estimate
  and its relative uncertainty. A small probability may be withheld
  even when the absolute discrepancy is small. For fixed concentration
  the integral rescales the remainder and postpones rounding of very
  small values until the final product. The printed result requires
  a consistent interval and numerical record before indicating approval.
* In `DPprior_fit()`, a warning for `estimand = "W_SB"` with
  `direction = "below"` now displays the probability that the weight
  exceeds its threshold. The comparison and the computed probability
  are unchanged. The warning policy for `"W_max"`
  returns `"indeterminate"`. See the [fitting help](https://joonho112.github.io/DPprior/reference/DPprior_fit.html).
* Expected total variation bounds include Gamma probability below the
  integration range even if the scaled endpoint rounds to zero. The
  optional Gauss-Laguerre check must agree with adaptive integration.
* Convert measurements to the intended units before passing plain
  numbers. Weight distributions, KL divergence, Stirling numbers and
  Gauss-Laguerre rules reject inputs with units. The package checks
  node counts before converting to integers and omits caller labels
  from cached values.

### Verification and saved fits

* Save binary files with `saveRDS()` and restore them with `readRDS()`.
  ASCII files can round values that must agree exactly. Keep the
  original files, scripts, software versions and independent checksums.
  Validation cannot authenticate a version label or detect every
  coordinated change to a file.
* New Newton and KL fits record the request and package version. The
  reader checks whether each target is admissible. Requests and
  derived results can use `dpprior.result/2`. Changing the format of
  a 2.0.0 result cannot supply a missing request. Some development
  versions omitted settings or integration results and require a rerun.
* Use saved 1.1 and 2.0.0 results for inspection. For a new analysis,
  refit from the original inputs. The [migration example](https://joonho112.github.io/DPprior/#read-a-result-and-migrate-saved-work)
  checks the method, explicit moments, convergence and settings before
  repeating a 2.0.0 A2-MN fit. Direct conversion of 2.0.0 sensitivity
  collections or saved conditions to a data frame is unsupported.
  Refit each scenario separately. Use `conditionMessage()` to inspect
  a saved condition.
* For previously accepted 2.0.0 Newton fits, the reader checks both
  quadrature orders, including direct 40-node fits and low-confidence
  fits without diagnostics. For some attached quadrature summaries
  it allows a rounding difference of at most 128 machine epsilons
  times the larger absolute value. Status flags and settings must
  agree exactly. If a file fails other checks after a move between
  systems, open it in the original environment.

# DPprior 2.0.0

### Canonical Schema and Decision-Ready Calibration

* Introduced the versioned `dpprior.result/1`, `dpprior.target/1`, and
  `dpprior.weight-target/1` contracts. Current results separate scientific
  claims, numerical computation, independent verification, provenance, and
  non-authoritative compatibility views.
* Added `DPprior_target_K()` for validated bounded-discrete cluster-count
  targets and added the `target_K` route to `DPprior_fit()`.
* Migrated A1, A2-MN, A2-KL, diagnostics, sensitivity analysis, visualization,
  and S3 consumers to the canonical schema. A1 is now explicitly an
  approximate proxy and is not presented as finite-design verification.
* Added `DPprior_dual_hard()` for independently verified named weight
  inequalities. The certified `wmax_tail_upper` route is limited to upper
  safety constraints; direct W-max probability calibration remains deferred.
* Added `DPprior_dual_soft()` for current fixed-input-scale trade-offs with
  explicit lambda, component losses, candidate lineage, and independent
  verification.
* Retained `DPprior_dual()` as the historical equality-loss adapter throughout
  v2.x. It will not be removed before v3.0 and a migration review. Its output
  is always labelled legacy, approximate, and unverified, and it emits one
  typed lifecycle warning.
* Standardized failed or unapproved calibration outcomes as typed conditions
  that retain the complete canonical evidence in `condition$result`.
* Added `upgrade_DPprior_object()` for conservative, fail-closed handling of
  exactly recognized 1.1 objects. Migration does not promote incomplete legacy
  evidence into a verified current calibration.
* Updated documentation and examples to use canonical nested fields and the
  hard/soft dual-anchor APIs as the primary v2 workflow.

# DPprior 1.1.0

### Minor Release: Target PMFs, Feasibility Checks, And Release Hygiene

* Added a wrapper-level custom target PMF workflow in `DPprior_fit()`.
  `target_pmf` can now be supplied without `mu_K`; the wrapper dispatches to
  `method = "A2-KL"` and stores the normalized PMF target with its implied
  moments.
* Made `target_pmf` the canonical target when it is supplied. Explicit `mu_K`
  and `var_K` values are now treated as consistency checks and conflicting
  values produce clear errors instead of being silently overwritten.
* Tightened length `J + 1` target PMF validation. Inputs are validated before
  the structural `K = 0` entry is dropped, and positive mass at `K = 0` is
  rejected because `K_J` is supported on `{1, ..., J}`.
* Standardized moment feasibility across `DPprior_fit()`, `DPprior_a1()`,
  `DPprior_a2_newton()`, `construct_target_pmf()`, and
  `DPprior_a2_kl(method = "chisq")`. Moment workflows now consistently require
  `1 < mu_K < J`, since `mu_K = J` implies zero variance and is outside the
  positive-variance elicitation workflow.
* Enforced the fixed-mean variance bound
  `var_K <= (mu_K - 1) * (J - mu_K)` consistently and surfaced
  near-boundary confidence settings with clearer feasibility errors.
* Updated `DPprior_fit()` so non-converged low-variance A2-MN calibrations are
  reported as errors rather than returned as usable wrapper fits.
* Improved base graphics behavior so `show = FALSE` plotting paths return
  without opening a graphics device or leaving default `Rplots.pdf` artifacts.
* Fixed the source-build boundary for installed vignettes. Source tarballs now
  retain the generated `inst/doc` outputs required by `R CMD check`, while
  local development artifacts remain excluded from public release outputs.
* Updated package metadata, README citation version, and release-facing
  documentation for the 1.1.0 minor release.
* Added the exact Institute of Education Sciences support acknowledgement and
  disclaimer.

# DPprior 1.0.0

### Initial Public Release

This is the first public release of the DPprior package, providing tools for
principled prior elicitation on the concentration parameter alpha in Dirichlet
Process (DP) mixture models.

### Core Features

#### Elicitation Engine

* `DPprior_fit()`: Unified interface for K-based prior elicitation
  - Supports confidence levels ("low", "medium", "high") for easy specification
  - Direct variance specification for precise control
  - Automatic algorithm selection (A1 closed-form or A2 Newton refinement)

* `DPprior_a1()`: Closed-form approximation using Negative Binomial proxy
  - Near-instantaneous computation
  - Exploits asymptotic relationship K_J | alpha ~ Poisson(alpha log J)

* `DPprior_a2_newton()`: Exact moment matching via Newton iteration
  - Typically converges in 2-4 iterations
  - Guaranteed accuracy to specified tolerance

#### Dual-Anchor Framework

* `DPprior_dual()`: Joint control of cluster counts AND weight concentration
  - Addresses "unintended prior" problem (Vicentini & Jermyn, 2025)
  - Flexible weighting between K and w1 targets via lambda parameter
  - Supports probability, quantile, and moment constraints on w1

* `prob_w1_exceeds()`: Compute P(w1 > threshold) for dominance risk assessment
* `mean_w1()`, `var_w1()`: First and second moments of the first
  stick-breaking / size-biased weight
* `quantile_w1()`: Quantiles of w1 distribution

#### Exact Computation

* `compute_log_stirling()`: Stable computation of unsigned Stirling numbers
  - Log-scale for numerical stability with large J
  - Vectorized for efficiency

* `pmf_K_given_alpha()`: Exact Antoniak distribution P(K = k | alpha)
* `mean_K_given_alpha()`, `var_K_given_alpha()`: Conditional moments of K

#### Diagnostic Tools

* `DPprior_diagnostics()`: Comprehensive prior validation
  - Checks K, w1, rho, and alpha distributions
  - Identifies dominance risk (high P(w1 > 0.5))
  - Computes effective sample sizes

* `plot.DPprior_fit()`: Four-panel diagnostic dashboard
* `summary.DPprior_fit()`: Detailed numerical summary

#### Utility Functions

* `vif_to_variance()`: Convert variance inflation factor to Var(K)
* `confidence_to_vif()`: Map confidence levels to VIF values
* `integrate_gamma()`: High-precision Gauss-Laguerre integration
* `exact_K_moments()`: Marginal moments E[K] and Var(K) under Gamma prior

### Package Infrastructure

#### CRAN Compliance

* Passes R CMD check with 0 errors, 0 warnings, 0 notes
* Complete roxygen2-managed NAMESPACE with 77 exported functions and 11 S3 methods
* All examples use `\dontrun{}` or `\donttest{}` as appropriate
* No non-standard dependencies; base R + stats + graphics only in Imports

#### Focused Public API

* 77 carefully curated exports organized across 13 functional groups:
  core elicitation, approximation algorithms, Stirling numbers, K distribution
  (conditional and marginal), weight distribution, co-clustering probability,
  diagnostics, visualization, S3 methods, numerical utilities, computation,
  and validation/verification

#### Test Suite

* 2,084 unit tests via testthat 3.0
* Coverage spans all 20 source modules (R/00 through R/18 plus DPprior-package)
* Tests verify mathematical identities, numerical accuracy, edge cases,
  S3 method contracts, and visualization output

#### Documentation

* 49 `@family` cross-reference tags across 7 conceptual families
* 27 `@references` blocks citing Lee (2026) arXiv:2602.06301
* Terminology standardized to Design-Conditional Elicitation (DCE)
  and Two-Stage Moment Matching (TSMM)

#### Numerical Robustness

* 11 named constants in `R/00_constants.R` for reproducible thresholds
* `exp()` overflow protection via `.EXP_MAX` clamping in BFGS optimization
* Singular Jacobian fallback using correct gradient direction (J^T F)
* Division-by-near-zero guards in relative error computation
* PMF normalization guards for zero/non-finite sums

#### Comprehensive Vignettes

12 vignettes organized into two tracks:

**Applied Researchers Track:**
- Introduction: Why prior elicitation matters
- Quick Start: Your first prior in 5 minutes
- Applied Guide: Complete elicitation workflow
- Dual-Anchor: Control counts AND weights
- Diagnostics: Verify prior behavior
- Case Studies: Multisite trials and meta-analysis

**Methodological Researchers Track:**
- Theory Overview: Mathematical foundations
- Stirling Numbers: Antoniak distribution details
- Approximations: A1 closed-form theory
- Newton Algorithm: A2 exact moment matching
- Weight Distributions: w1, rho, and dual-anchor framework
- API Reference: Complete function documentation

#### pkgdown Website

* Full pkgdown site at <https://joonho112.github.io/DPprior/>
* Reference index organized into 13 sections matching the public API
* Articles index with Applied and Methodological tracks
* Search functionality enabled
* Favicons and PWA manifest configured

### Methodological Foundation

This package implements the Design-Conditional Elicitation (DCE) methodology,
extending the original DORO approach (Dorazio, 2009) with:

1. **A1 closed-form approximation**: Instant initial estimates using the
   asymptotic Negative Binomial distribution of K_J under a Gamma prior on alpha
   (Zito et al., 2024)

2. **A2 Newton refinement**: Exact moment matching using numerically stable
   computation of Stirling numbers and Gauss-Laguerre quadrature

3. **Dual-anchor extension**: Joint control of K and w1 distributions,
   addressing the sample-size-independent concerns raised by
   Vicentini & Jermyn (2025)

### References

* Dorazio, R. M. (2009). On selecting a prior for the precision parameter of
  Dirichlet process mixture models. *Journal of Statistical Planning and
  Inference*, 139(10), 3384-3390.

* Lee, J. (2026). Design-conditional prior elicitation for Dirichlet process
  mixtures. *arXiv preprint* arXiv:2602.06301.

* Lee, J., Che, J., Rabe-Hesketh, S., Feller, A., & Miratrix, L. (2025).
  Improving the estimation of site-specific effects and their distribution
  in multisite trials. *Journal of Educational and Behavioral Statistics*,
  50(5), 731-764.

* Vicentini, C., & Jermyn, I. H. (2025). Prior selection for the precision
  parameter of Dirichlet process mixtures. *arXiv:2502.00864*.

* Zito, A., Rigon, T., & Dunson, D. B. (2024). Bayesian nonparametric modeling
  of latent partitions via Stirling-gamma priors. *arXiv:2306.02360*.

### Acknowledgments

This research was supported by the Institute of Education Sciences, U.S. Department of Education, through Grant R305D240078 to the University of Alabama.

The opinions expressed are those of the author and do not represent views of the Institute or the U.S. Department of Education.
