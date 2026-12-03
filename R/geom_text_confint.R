# geom_text_confint(): the label of an area with its confidence interval,
# from a result of confint(). geom_text_ci is the same function.

geom_text_confint <- function(data, ...) {
  UseMethod("geom_text_confint")
}

geom_text_ci <- geom_text_confint

geom_text_confint.confint.roc <- function(data, x = NULL, ...) {
  roc_utils_stop_if_ci_argument("geom_text_confint", "geom_text_confint", x, ...)
  ci <- roc_utils_confint_area(data, "geom_text_confint")
  ggroc_text_area(roc_utils_ci_area(ci), ci = ci, x = x, ...)
}

geom_text_confint.list <- function(data, pattern = NULL, name = FALSE, ...) {
  roc_utils_stop_if_ci_argument("geom_text_confint", "geom_text_confint", pattern, ...)
  ggroc_text_list(data, geom_text_confint, pattern, name, ...)
}

# The objects of ci() are not drawn (those that are lists would be taken for
# lists of results), nor are the areas and curves, which geom_text_auc labels
geom_text_confint.default <- geom_text_confint.ci <- function(data, ...) {
  roc_utils_stop_not_confint("geom_text_confint", data, NULL)
}
