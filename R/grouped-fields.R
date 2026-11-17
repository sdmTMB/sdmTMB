# Grouped spatiotemporal random walks (`experimental = list(groups = "col")`).
# Each level of a factor column gets its own random walk spatiotemporal field
# (`upsilon_stg`: vertex by time by group by component), sharing the range and
# marginal SD (`ln_tau_E`) of the usual spatiotemporal field, which it
# replaces.

# Check `experimental$groups` and return the group levels (or NULL).
check_experimental_groups <- function(groups, data, has_two_components,
                                      is_multi_family, spatiotemporal) {
  if (is.null(groups)) return(NULL)
  if (!(is.character(groups) && length(groups) == 1L)) {
    cli_abort("`experimental$groups` must be a single column name (character).")
  }
  if (!groups %in% names(data)) {
    cli_abort("`experimental$groups` must match a column in `data`.")
  }
  if (!is.factor(data[[groups]])) {
    cli_abort("The `experimental$groups` column in `data` must be a factor.")
  }
  if (anyNA(data[[groups]])) {
    cli_abort("The `experimental$groups` column in `data` cannot contain `NA` values.")
  }
  if (has_two_components) {
    cli_abort("`experimental$groups` is not supported for delta models yet.")
  }
  if (is_multi_family) {
    cli_abort("`experimental$groups` is not supported for multi-family models yet.")
  }
  if (!all(spatiotemporal == "rw")) {
    cli_abort("`experimental$groups` currently requires `spatiotemporal = 'rw'` for all model components.")
  }
  levels(data[[groups]])
}

# Zero-based group index of factor `x`. With `prev_levels` (prediction), `x`
# may use a subset of the fitted levels, in any order.
make_groups <- function(x, prev_levels = NULL) {
  assert_that(is.factor(x), msg = "Group column is not a factor.")
  if (anyNA(x)) cli_abort("Group column cannot contain `NA` values.")
  if (is.null(prev_levels)) {
    if (length(setdiff(levels(x), as.character(x)))) {
      cli_abort("Extra factor levels found in group column; remove with `droplevels()`.")
    }
    return(as.integer(x) - 1L)
  }
  new_levels <- setdiff(levels(x), prev_levels)
  if (length(new_levels)) {
    cli_abort(c(
      "Extra factor levels found in group column that were not present in the fitted data.",
      "x" = paste0("Extra levels: ", paste(new_levels, collapse = ", "), "."),
      "i" = "Drop unused levels in `newdata` with `droplevels()`."
    ))
  }
  match(as.character(x), prev_levels) - 1L
}

# Zero-based group index of the rows of `newdata` for a fitted model.
predict_groups <- function(object, newdata) {
  group_column <- object$groups
  if (!group_column %in% names(newdata)) {
    cli_abort(c(
      "Prediction data are missing a required grouping column.",
      "x" = paste0("Missing column `", group_column, "` referenced by `experimental$groups`.")
    ))
  }
  make_groups(newdata[[group_column]], prev_levels = object$group_levels)
}
