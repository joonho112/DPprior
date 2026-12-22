# DPprior <img src="man/figures/logo.png" align="right" height="139" alt="DPprior logo" />

<!-- badges: start -->
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/license/mit)
<!-- badges: end -->

Suppose we expect the 50 sites in a trial to fall into about five
clusters. How likely is it that one component accounts for more than
half the population of sites?

DPprior helps us choose a Gamma prior for the concentration parameter
of a Dirichlet process mixture. We start with the number of sites,
the number of clusters we expect and our uncertainty about that
count. We then examine what the prior implies for the population
shares of the components.

[First fit](#start-with-a-count) ·
[Installation](#choose-the-version-for-your-analysis) ·
[Saved analyses](#read-a-result-and-migrate-saved-work) ·
[Reproduce the JEBS paper](https://joonho112.github.io/DPprior-paper-replication/)

## Start with a count

For this example, suppose the mean of the count is five and its
variance is **eight**. We make both judgments about the 50 sites
before seeing their outcomes.

```r
library(DPprior)
stopifnot(packageVersion("DPprior") == "3.0.0")
fit <- DPprior_fit(J = 50L, mu_K = 5, var_K = 8)
fields <- c("status", "scope", "complete", "verified", "usable")
state <- as.data.frame(fit)
state[fields]
stopifnot(state$scope == "verified", state$complete,
          state$verified, state$usable)
fit$achieved$K[c("mean", "variance")]
a <- fit$parameters$a
b <- fit$parameters$b
c(shape = a, rate = b)
prob_wsb_exceeds(threshold = 0.5, a = a, b = b)
```

The default method, A2-MN, matches the two moments at the specified
number of sites. The fitted Gamma shape is about 2.0361 and the
**rate** is about 1.6051. Under this prior, a randomly drawn site
has probability 0.4815 of belonging to a component that accounts
for more than half the population of sites.

We could instead ask whether *any* component accounts for more than
half the population. That probability is about 0.6377. Neither
calculation counts how often more than 25 of the 50 sites fall in
the same cluster.

```r
largest <- prob_wmax_exceeds(threshold = 0.5, a = a, b = b)
stopifnot(largest$estimate_usable)
largest$estimate
```

Do these implications make sense for the study? The
[diagnostics guide](https://joonho112.github.io/DPprior/articles/diagnostics.html)
shows how to examine them. If we use this prior in a model, we pass
`a` and `b` at their original precision. The
[quick start](https://joonho112.github.io/DPprior/articles/quick-start.html)
illustrates that step with a different variance. Omitting `var_K`
in our first call uses `confidence = "medium"` and sets the variance
to 2.5 × (5 − 1) = **10**.

## Examine a weight restriction

Lee (in press) considered 50 sites with a target mean of five and a
variance of ten. The chance that a randomly drawn site belongs to a
majority component is then about 0.4967. A probability above **0.40**
prompted a comparison of alternative priors. How much would the
expected count change if we brought the probability below that limit?

```r
count <- DPprior_fit(50L, 5, 10, M = 160L)
s <- as.data.frame(count)
stopifnot(s$scope == "verified", s$complete, s$verified, s$usable)
prob_wsb_exceeds(0.5, a = count$parameters$a, b = count$parameters$b)

soft <- DPprior_dual_soft(
  count, target = list(metric = "wsb_tail", threshold = 0.5,
                       relation = "target", value = 0.25),
  lambda = 0.30, M_fit = 160L
)
hard <- DPprior_dual_hard(
  count, constraint = list(metric = "wsb_tail", threshold = 0.5,
                           relation = "<=", bound = 0.25),
  M = 160L
)
comparison <- rbind(soft = as.data.frame(soft), hard = as.data.frame(hard))
comparison[fields]
comparison[c("achieved_mu_K", "weight_achieved_value")]
hard$constraint[c("satisfied", "residual")]
```

The soft fit balances two goals. We would like to retain the count
moments and move the probability toward **0.25**. The call above
evaluates one candidate. The
[selection rule in the paper](https://joonho112.github.io/DPprior-paper-replication/03-prior-elicitation.html)
examined 29 candidates. Of the 22 that met the study criteria, the
one with the largest weight on the count (λ = 0.30) gave a probability
of 0.3984. The expected count rose from 5 to 5.884.

For this soft fit, `"verified"` covers the count moments, the weight
calculation and local checks on the loss. We still have to compare
the probability with 0.40. To examine the probability of each possible
cluster count, run `DPprior_diagnostics()` on the selected fit.

For the hard fit, 0.25 is an upper limit. The expected count rises
to 7.488. That fit has scope `"sensitivity_only"`. Both the 0.40
threshold and the 0.25 target are specific to this analysis. The
[worked comparison](https://joonho112.github.io/DPprior/articles/dual-anchor.html)
repeats the selection in version 3.0.0. For a model using the selected
prior, take the shape and rate from `primary`, the fit retained in
that comparison. Fitting `soft` on its own can give slightly different
values because the grid uses earlier fits as starting values.

## Choose the version for your analysis

For a new analysis with **3.0.0**, start in the directory containing
the source archive with its dependencies installed. These commands
create a separate library in a POSIX shell. Choose a new directory
name if the one below already exists.

```sh
lib="$PWD/DPprior-lib-3.0.0"
mkdir "$lib" &&
  R CMD INSTALL -l "$lib" DPprior_3.0.0.tar.gz &&
  R_LIBS="$lib" R --vanilla
```

For an unpacked copy, replace the archive name with the path to the
source directory. To reopen this library from the same directory, use
`R_LIBS="$PWD/DPprior-lib-3.0.0" R --vanilla`. Check
`find.package("DPprior")` and `packageVersion("DPprior")` before loading
a saved analysis.

Alternatively, start a fresh R session in the archive directory.
On Windows, building dependencies from source may require Rtools.

```R
lib <- file.path(getwd(), "DPprior-lib-3.0.0")
stopifnot(!"DPprior" %in% loadedNamespaces(), dir.create(lib))
install.packages("DPprior_3.0.0.tar.gz", lib = lib, repos = NULL,
                 type = "source", dependencies = FALSE)
.libPaths(c(lib, .libPaths()))
stopifnot(identical(normalizePath(find.package("DPprior")),
                    normalizePath(file.path(lib, "DPprior"))),
          packageVersion("DPprior") == "3.0.0")
```

To reuse this installation, set `lib` to the same directory in a new
session and repeat the `.libPaths()` and version checks. With a built source
archive the first analysis is available offline through
`vignette("quick-start", package = "DPprior")`. A development checkout
may lack the built vignettes.

For the **paper**, use the
[replication project](https://joonho112.github.io/DPprior-paper-replication/01-start.html)
with DPprior **2.0.0** at
[commit 16919d3](https://github.com/joonho112/DPprior/commit/16919d3a36f97cad1d257c3610d9e022ecf0f0ab).
Follow its checks for the library and other packages. The
[Explorer](https://joonho112.github.io/dpprior-explorer/) uses reference
tables from 2.0.0 and independent integration in R. The original Studio
analysis was tested with
[version 1.1.0](https://github.com/joonho112/DPprior/commit/a775e050844bf3560a6a047bff6a202f431565c8).
Keep each version in its own library.

## Read a result and migrate saved work

Read `scope` together with `status` and the three flags. A fit with
`check_diagnostics = FALSE` can have three true flags and scope
`"fit_only"`. Repeat the count fit with diagnostics before using that
prior in a model. A hard fit is for sensitivity analysis. For
`"boundary_review"`, examine the search limits. An incomplete or
blocked fit cannot supply a prior for a new analysis. The scopes
`"initialization_only"` and `"conditional_only"` cover starting values
and checks at a given parameter pair, respectively. Neither verifies
the fit for use in a model.

A1 supplies starting values. A2-MN matches count moments. A2-KL fits
a distribution and can stop on a flat part of the objective, so
compare the fitted probabilities with the target. For a low-confidence
A2-MN fit, a failed numerical check of the diagnostics can prompt one
retry at 160 and 320 nodes after the moments pass verification. This
requires omitting `M`. See `fit$request_state$previous` and
[the fitting help](https://joonho112.github.io/DPprior/reference/DPprior_fit.html).

With two sites, the count takes only two values. Its distribution
cannot identify both Gamma parameters.

```r
problem <- tryCatch(
  DPprior_fit(2L, 1.4, 0.24),
  dpprior_inverse_domain_error = function(e) e$code
)
stopifnot(identical(problem, "j2_nonidentifiable"))
```

A variance below the finite-sample lower limit is also infeasible.
When a search stops at a numerical limit, feasibility may still be
open. Inspect `conditionMessage()` and any attached `condition$result`.

### Which records can we reuse?

Keep the original script, binary RDS file, checksum and software
versions. Use `saveRDS()` with its binary default to preserve the
precision of numerical checks. For a new analysis, refit from the
original judgments. A result labeled `"history_only"` allows inspection.

| Earlier code or record | How to proceed |
|:---|:---|
| `fit$a`, `fit$b` or `fit$converged` | Read `as.data.frame(fit)` first. The parameters are `fit$parameters$a` and `fit$parameters$b`. |
| `prob_w1_exceeds(t, a, b)` | Use `prob_wsb_exceeds(threshold = t, a = a, b = b)` for a size-biased draw. |
| `M_f` and `M_v` | In a soft fit use `M_fit` and `M_verify`. The exact argument name `M` is also accepted in place of `M_fit`. |
| `DPprior_dual()` | This older equality criterion gives a warning. For new work choose a soft target with positive λ and fixed scales, or a hard inequality. The old adaptive scales and λ = 0 have no automatic conversion. |
| 1.1 records | [Inspect a converted record](https://joonho112.github.io/DPprior/reference/upgrade_DPprior_object.html) when supported. Some records lack parameters or cannot be converted. Open 1.1 dual fits in their original environment. |
| 2.0.0 records | Recover the original request. For sensitivity collections, open the original report and refit each scenario. Direct conversion of collections or saved conditions with `as.data.frame()` can fail. |

For a saved condition, use `conditionMessage(old)` and inspect
`old$result` if present. Resolve the problem before refitting.

### Refit a 2.0.0 example with explicit moments

Suppose `old` holds a saved 2.0.0 A2-MN fit. The example covers
converged fits with explicit moments, 80 or 160 nodes, an
automatic start and default solver settings. For fits saved by
`DPprior_fit()`, the example requires `check_diagnostics = TRUE`.
If you passed `check_diagnostics = FALSE` to `DPprior_fit()`, refit
from the original script. A direct call to `DPprior_a2_newton()`
has no such argument.

Check the original script for the exact inputs and settings. Version
2.0.0 did not record them all. Load version 3.0.0 before running
this example.

```R
stopifnot(inherits(old, "DPprior_fit"),
          identical(old$provenance$backend$package_version, "2.0.0"),
          identical(old$method, "A2-MN"), identical(old$mode, "a2_moment"),
          identical(as.data.frame(old)$scope, "history_only"),
          identical(old$status, "converged"), isTRUE(old$verified), isTRUE(old$usable))
settings <- old$computation
controls <- settings$request$controls
nodes <- settings$orders$M_requested
stopifnot(nodes %in% c(80L, 160L),
          identical(settings$orders$M_verification_used, 2L * nodes),
          identical(settings$resources$initialization_method, "A1"),
          is.null(settings$resources$wrapper) ||
            isTRUE(settings$resources$wrapper$check_diagnostics),
          controls$max_iter == 20L, controls$tol_step == 1e-10,
          isTRUE(controls$damping), isTRUE(controls$use_fallback))
k <- old$target$K
fields <- c("J", "mu_K", "var_K")
stopifnot(identical(k$kind, "moments"),
          identical(names(k$request), fields),
          identical(k$request, k$used[fields]))
fresh <- DPprior_fit(J = k$request$J, mu_K = k$request$mu_K,
                     var_K = k$request$var_K, method = "A2-MN",
                     M = nodes)
state <- as.data.frame(fresh)
stopifnot(identical(state$scope, "verified"), isTRUE(state$complete),
          isTRUE(state$verified), isTRUE(state$usable),
          abs(fresh$parameters$a - old$parameters$a) <= 1e-8,
          abs(fresh$parameters$b - old$parameters$b) <= 1e-8)
state
```

Inspect the diagnostics of `fresh`. Small rounding differences in
some stored summaries can be accepted for historical display across
systems. Other checks require exact agreement. If validation fails,
open the original file in its 2.0.0 environment.

For intervals, confidence ratings, A1, A2-KL, custom settings or
weight adjustments, return to the original script. Substituting
derived moments can change the prior. See the
[function index](https://joonho112.github.io/DPprior/reference/index.html)
and the [change history](https://joonho112.github.io/DPprior/news/index.html).

## Citation

Lee, J. (in press). Design-Conditional Prior Elicitation for Dirichlet
Process Mixtures: A Unified Framework for Cluster Counts and Weight Control.
*Journal of Educational and Behavioral Statistics*.
[Preprint, arXiv:2602.06301v3](https://arxiv.org/abs/2602.06301v3) ·
[Preprint DOI](https://doi.org/10.48550/arXiv.2602.06301).

Cite the method and the software version used in your analysis.

```r
citation("DPprior")
toBibtex(citation("DPprior"))
```

## Support

This research was supported by the Institute of Education Sciences, U.S.
Department of Education, through Grant R305D240078 to the University of
Alabama. The opinions expressed are those of the author and do not represent
views of the Institute or the U.S. Department of Education.

## License

MIT © [JoonHo Lee (jlee296@ua.edu)](https://github.com/joonho112)
