# The result of confint with the rows 'i' only, as computed at these points.
# A part taken with `[` is a bare data frame, which the helpers do not draw.
confint_rows <- function(x, i) {
  part <- pROC:::roc_utils_confint_bare(x)[i, , drop = FALSE]
  record <- attributes(x)
  attributes(part) <- c(attributes(part)[c("names", "row.names")], record[setdiff(names(record), c("names", "row.names"))])
  part
}

# The warning of chkDots() for the arguments '...'
disregarded <- function(...) {
  sprintf("extra argument%s %s will be disregarded", if (...length() > 1) "s" else "", paste(sQuote(c(...)), collapse = ", "))
}
