# A name inherited from x["a"] is not part of a scalar estimand. Keep
# integer storage in the input record and reject unit-bearing decorations.
.dp_input_scalar <- function(x, name) {
  if (is.null(x) || is.object(x) || !is.null(dim(x)) ||
      !typeof(x) %in% c("integer", "double", "logical") || length(x) != 1L)
    return(x) # existing argument-specific validation handles non-scalars
  if (length(setdiff(names(attributes(x)), "names"))) {
    .dpprior_abort_invalid(
      sprintf("%s cannot carry units or other non-name attributes.", name),
      "dpprior_type_error", name, x, "an ordinary scalar", "scalar_attributes"
    )
  }
  unname(x)
}

# Only validated finite moments can cross integer/double storage classes.
# Leave the support, J, PMF, units, field order and all attributes untouched.
.dp_equal_moment_fields <- function(x, y, fields) {
  if (!is.list(x) || !is.list(y) || !identical(names(x), names(y)) ||
      anyDuplicated(names(x)) || !all(fields %in% names(x))) return(FALSE)
  for (field in fields) {
    a <- x[[field]]
    b <- y[[field]]
    if (!.dpprior_schema_is_finite_scalar(a) || !.dpprior_schema_is_finite_scalar(b))
      return(FALSE)
    x[[field]] <- as.double(a)
    y[[field]] <- as.double(b)
  }
  identical(x, y)
}
