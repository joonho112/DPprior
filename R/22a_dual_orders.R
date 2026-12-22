# Match against a dots-only signature at the public entry point. This keeps
# the spelling of forwarded arguments, even when R has partially matched a
# name to an order or moved an unnamed argument to the next vacant formal.
.dp_dual_check_orders <- function(call, present, soft) {
  nm <- names(call)[-1L]
  if (is.null(nm)) return(invisible(NULL))

  if (soft) {
    orders <- c("M_fit", "M_verify")
    keys <- c(M_fit = "M_fit", M = "M_fit", M_f = "M_fit",
              M_verify = "M_verify", M_v = "M_verify")
  } else {
    orders <- c("M", "M_verify")
    keys <- c(M = "M", M_verify = "M_verify", M_v = "M_verify")
  }
  classes <- c("dpprior_dual_control_error",
               if (soft) "dpprior_dual_soft_invalid_input")
  named <- nm[startsWith(nm, "M")]
  if (!length(named)) return(invisible(NULL))
  unknown <- setdiff(named, names(keys))
  if (length(unknown)) {
    .dpprior_v2_abort_invalid(
      sprintf("Unknown quadrature argument %s. Use %s.",
              paste(unknown, collapse = ", "), paste(orders, collapse = " and ")),
      unknown, NULL, orders, "dual_unknown_order",
      c(classes, "dpprior_unknown_control_error")
    )
  }

  # R first fills named formals and then consumes unnamed arguments in
  # order. Remove the named slots to recover the original two positions.
  # missing() in the caller also recognizes forwarded empty arguments.
  aliases <- setdiff(names(keys), orders)
  taken <- pmatch(setdiff(nm[nzchar(nm)], aliases), names(present))
  unnamed <- present[!seq_along(present) %in% taken]
  supplied <- c(unnamed, FALSE, FALSE)[1:2]
  mapped <- c(orders[supplied], unname(keys[named]))
  duplicate <- anyDuplicated(mapped)
  if (duplicate) {
    slot <- mapped[[duplicate]]
    .dpprior_v2_abort_invalid(
      sprintf("Supply the %s order only once, by position or by name.", slot),
      slot, NULL, "one argument per quadrature order", "dual_duplicate_order",
      c(classes, "dpprior_conflicting_input")
    )
  }

  old <- intersect(named, c("M_f", "M_v"))
  if (length(old)) {
    new <- unname(keys[old])
    .dpprior_warn(
      paste("Deprecated order names.", paste(sprintf("Use %s instead of %s.", new, old),
                                            collapse = " ")),
      "dpprior_deprecated_warning", old, NULL, new, "deprecated_dual_order"
    )
  }
  invisible(NULL)
}
