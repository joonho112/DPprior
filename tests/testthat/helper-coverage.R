# GitHub Actions runs the complete numerical comparisons with NOT_CRAN=true.
.full_comparisons <- function() identical(Sys.getenv("NOT_CRAN"), "true")

.comparison_cases <- function(x, keep) {
  if (.full_comparisons()) x else x[keep]
}
