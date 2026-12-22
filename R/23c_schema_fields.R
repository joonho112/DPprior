# Shared scalar and record checks. These functions use the schema error
# helpers at call time and perform no work at package load.

.dpprior_schema_is_scalar_character <- function(x, allow_empty = FALSE) {
  is.character(x) && !is.object(x) && is.null(attributes(x)) &&
    length(x) == 1L && !is.na(x) && (allow_empty || nzchar(x))
}


.dpprior_schema_is_scalar_logical <- function(x) {
  is.logical(x) && !is.object(x) && is.null(attributes(x)) &&
    length(x) == 1L && !is.na(x)
}


.dpprior_schema_is_finite_scalar <- function(x) {
  is.numeric(x) && !is.object(x) && is.null(attributes(x)) && length(x) == 1L &&
    !is.na(x) && is.finite(x)
}


.dpprior_schema_is_count <- function(x, minimum = 0L) {
  .dpprior_schema_is_finite_scalar(x) && x == floor(x) &&
    x >= minimum && x <= .Machine$integer.max
}


.dpprior_schema_is_integer_scalar <- function(x) {
  .dpprior_schema_is_finite_scalar(x) && x == floor(x) &&
    abs(x) <= .Machine$integer.max
}


.dpprior_schema_validate_plain_record_value <- function(x, path,
                                                         numeric_only = FALSE) {
  if (is.null(x)) {
    return(invisible(TRUE))
  }
  if (typeof(x) == "list" && is.list(x)) {
    .dpprior_schema_validate_named_list(x, path)
    for (field in names(x)) {
      .dpprior_schema_validate_plain_record_value(
        x[[field, exact = TRUE]], paste0(path, ".", field), numeric_only
      )
    }
    return(invisible(TRUE))
  }
  allowed <- is.numeric(x) || (!numeric_only && (is.logical(x) ||
    is.character(x)))
  allowed_attributes <- if (is.null(names(x))) character() else "names"
  .dpprior_schema_require(
    allowed && !is.object(x) && is.null(dim(x)) &&
      .dpprior_schema_has_only_attributes(x, allowed_attributes) &&
      length(x) > 0L &&
      !anyNA(x) && (!is.numeric(x) || all(is.finite(x))),
    "record_value", path,
    if (numeric_only) "a finite ordinary numeric vector" else
      "a finite ordinary numeric/logical/character vector",
    x
  )
  if (!is.null(names(x))) {
    .dpprior_schema_require(
      !anyDuplicated(names(x)) && all(!is.na(names(x))) &&
        all(nzchar(names(x))),
      "record_names", path, "unique non-empty vector names", names(x)
    )
  }
  invisible(TRUE)
}


.dpprior_schema_validate_plain_data_frame <- function(x, path) {
  .dpprior_schema_require(
    is.data.frame(x) && identical(class(x), "data.frame"),
    "data_frame", path, "an ordinary base data.frame", class(x)
  )
  .dpprior_schema_validate_attributes(
    x, path, c("names", "class", "row.names"),
    c("names", "class", "row.names")
  )
  .dpprior_schema_require(
    !is.null(names(x)) && !anyDuplicated(names(x)) && all(nzchar(names(x))),
    "data_frame_names", path,
    "unique non-empty column names", names(x)
  )
  for (field in names(x)) {
    column <- x[[field, exact = TRUE]]
    allowed_attributes <- if (is.null(names(column))) character() else "names"
    .dpprior_schema_require(
      (is.numeric(column) || is.logical(column) || is.character(column)) &&
        !is.object(column) && is.null(dim(column)) &&
        .dpprior_schema_has_only_attributes(column, allowed_attributes),
      "data_frame_column", paste0(path, ".", field),
      "an ordinary atomic vector column without noncanonical attributes",
      column
    )
    .dpprior_schema_require(
      length(column) == nrow(x), "data_frame_rows",
      paste0(path, ".", field),
      "a column length equal to the data-frame row count", length(column)
    )
  }
  row_names <- attr(x, "row.names", exact = TRUE)
  .dpprior_schema_require(
    (is.integer(row_names) || is.character(row_names)) &&
      !is.object(row_names) && is.null(attributes(row_names)) &&
      length(row.names(x)) == nrow(x) && !anyNA(row.names(x)) &&
      !anyDuplicated(row.names(x)),
    "data_frame_rows", paste0(path, ".<row.names>"),
    "ordinary unique row names coherent with the row count", row_names
  )
  invisible(TRUE)
}


.dpprior_schema_exact_names <- function(x, expected, path) {
  .dpprior_schema_require(
    typeof(x) == "list" && is.list(x) && !is.object(x) && is.null(dim(x)),
    "type", path,
    "an ordinary unclassed list", class(x)
  )
  .dpprior_schema_validate_attributes(
    x, path, "names", if (length(expected) > 0L) "names" else character()
  )
  .dpprior_schema_require(
    !anyDuplicated(names(x)), "duplicate_names", path,
    "unique field names", names(x)
  )
  .dpprior_schema_require(
    identical(names(x), expected), "field_names", path,
    paste(expected, collapse = ", "), names(x)
  )
  invisible(TRUE)
}


.dpprior_schema_validate_named_list <- function(x, path, allow_empty = TRUE) {
  .dpprior_schema_require(
    typeof(x) == "list" && is.list(x) && !is.object(x) && is.null(dim(x)),
    "type", path,
    "an ordinary unclassed named list", class(x)
  )
  .dpprior_schema_validate_attributes(
    x, path, "names",
    if (length(x) > 0L || !allow_empty) "names" else character()
  )
  .dpprior_schema_require(
    !anyDuplicated(names(x)), "duplicate_names", path,
    "unique names", names(x)
  )
  if (length(x) > 0L || !allow_empty) {
    .dpprior_schema_require(
      !is.null(names(x)) && all(!is.na(names(x))) && all(nzchar(names(x))),
      "names", path, "non-empty names for every element", names(x)
    )
  }
  invisible(TRUE)
}


.dpprior_schema_validate_character_vector <- function(x, path,
                                                       named = FALSE) {
  allowed_attributes <- if (named && !is.null(names(x))) "names" else
    character()
  .dpprior_schema_require(
    is.character(x) && !is.object(x) && is.null(dim(x)) &&
      .dpprior_schema_has_only_attributes(x, allowed_attributes) && !anyNA(x),
    "type", path, "a non-missing character vector", x
  )
  if (length(x) > 0L) {
    .dpprior_schema_require(
      all(nzchar(x)), "empty_value", path, "non-empty values", x
    )
  }
  if (named && length(x) > 0L) {
    .dpprior_schema_require(
      !is.null(names(x)) && !anyDuplicated(names(x)) &&
        all(!is.na(names(x))) && all(nzchar(names(x))),
      "names", path, "unique non-empty names", names(x)
    )
  }
  invisible(TRUE)
}


.dpprior_schema_validate_scalar_character <- function(x, path,
                                                       allow_empty = FALSE) {
  .dpprior_schema_require(
    .dpprior_schema_is_scalar_character(x, allow_empty),
    "type", path,
    if (allow_empty) "one non-missing character value" else
      "one non-empty character value",
    x
  )
  invisible(TRUE)
}


.dpprior_schema_validate_scalar_logical <- function(x, path) {
  .dpprior_schema_require(
    .dpprior_schema_is_scalar_logical(x), "type", path,
    "one non-missing logical value", x
  )
  invisible(TRUE)
}


.dpprior_schema_validate_finite_scalar <- function(x, path,
                                                    lower = -Inf,
                                                    upper = Inf,
                                                    lower_open = FALSE,
                                                    upper_open = FALSE) {
  .dpprior_schema_require(
    .dpprior_schema_is_finite_scalar(x), "type", path,
    "one finite numeric value", x
  )
  lower_ok <- if (lower_open) x > lower else x >= lower
  upper_ok <- if (upper_open) x < upper else x <= upper
  .dpprior_schema_require(
    lower_ok && upper_ok, "bounds", path,
    sprintf(
      "%s%s, %s%s",
      if (lower_open) "(" else "[", format(lower), format(upper),
      if (upper_open) ")" else "]"
    ),
    x
  )
  invisible(TRUE)
}


.dpprior_schema_validate_nullable_character <- function(x, path) {
  if (!is.null(x)) {
    .dpprior_schema_validate_scalar_character(x, path)
  }
  invisible(TRUE)
}


.dpprior_schema_validate_count_or_null <- function(x, path,
                                                   minimum = 1L) {
  if (!is.null(x)) {
    .dpprior_schema_require(
      .dpprior_schema_is_count(x, minimum), "count", path,
      sprintf("NULL or an integer at least %d", minimum), x
    )
  }
  invisible(TRUE)
}
