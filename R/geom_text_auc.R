geom_text_auc <- function(data, ...) {
  UseMethod("geom_text_auc")
}

geom_text_auc.auc <- function(data, x = NULL, y = NULL, pattern = NULL, hjust = 0, vjust = 1, mapping = NULL, ...) {
  roc_utils_stop_if_ci_argument("geom_text_auc", "geom_text_confint", x, ...)
  ggroc_text_area(data, x = x, y = y, pattern = pattern, hjust = hjust, vjust = vjust, mapping = mapping, ...)
}

# The label layer of the area 'data' with its CI 'ci' (geom_text_confint).
# The label of a PR area ends at x (geom_text_auc.aupr).
ggroc_text_area <- function(data, ci = NULL, x = NULL, y = NULL, pattern = NULL,
                            hjust = if (inherits(data, c("aupr", "auprg"))) 1 else 0,
                            vjust = 1, mapping = NULL, ...) {
  load.ggplot2()
  extras <- list(...)
  names(extras) <- sub("color", "colour", names(extras))
  percent <- attr(data, "percent")
  one <- if (percent) 100 else 1
  if (is.null(x)) {
    x <- one / 2
  }
  if (is.null(y)) {
    y <- one / 2
  }
  label <- roc_utils_auc_label(data, ci, pattern)
  ggroc_text_layer(data.frame(x = x, y = y, label = label, vjust = vjust), hjust, extras, mapping)
}

geom_text_auc.roc <- function(data, ...) {
  roc_utils_stop_if_no_auc(data, "data")
  geom_text_auc(data$auc, ...)
}

geom_text_auc.smooth.roc <- geom_text_auc.roc

# (the label ends at x, as in text.aupr)
geom_text_auc.aupr <- geom_text_auc.auprg <- function(data, x = NULL, y = NULL, pattern = NULL,
                                                      hjust = 1, vjust = 1, mapping = NULL, ...) {
  geom_text_auc.auc(data, x = x, y = y, pattern = pattern, hjust = hjust, vjust = vjust, mapping = mapping, ...)
}

# The label of a confidence interval is that of geom_text_confint
geom_text_auc.confint.roc <- geom_text_auc.ci <- function(data, ...) {
  stop(sprintf(
    "geom_text_auc() draws the label of an area, not an object of class '%s': draw the confidence interval of confint() with geom_text_confint().",
    class(data)[1]
  ), call. = FALSE)
}

geom_text_auc.list <- function(data, pattern = NULL, name = FALSE, ...) {
  roc_utils_stop_if_ci_argument("geom_text_auc", "geom_text_confint", pattern, ...)
  ggroc_text_list(data, geom_text_auc, pattern, name, ...)
}

# One text layer for all the elements of the list 'data', each labelled by
# 'geom', so that the labels sharing a panel can be stacked
ggroc_text_list <- function(data, geom, pattern, name, ...) {
  if (length(data) == 0) {
    return(new_ggroc_layer(make_layers = function(plot) list()))
  }
  data <- ggroc_name_list(data)
  texts <- lapply(data, function(d) geom(d, pattern = pattern, ...)$text)
  df <- do.call(rbind, lapply(texts, `[[`, "df"))
  df$name <- factor(names(data), levels = names(data))
  if (name) {
    df$label <- paste(names(data), df$label)
  }
  ggroc_text_layer(df, texts[[1]]$hjust, texts[[1]]$extras, texts[[1]]$mapping)
}

# The text layer of geom_text_auc and geom_text_confint. The labels that
# share a panel are stacked 1.5 lines apart below the first one, so that
# facets show one label per panel at (x, y) and a plot without facets shows
# them all.
ggroc_text_layer <- function(df, hjust, extras, mapping) {
  layer <- new_ggroc_layer(
    behind = FALSE,
    make_layers = function(plot) {
      stat <- ggplot2::ggproto("StatRocStackText", ggplot2::Stat,
        compute_panel = function(data, scales) {
          if (nrow(data) > 1) {
            if (!is.numeric(data$vjust)) {
              stop("Labels sharing a panel are stacked from a numeric 'vjust'.")
            }
            data$vjust <- data$vjust + 1.5 * (seq_len(nrow(data)) - 1)
          }
          data
        }
      )
      .data <- rlang::.data
      aes <- ggroc_add_mapping(
        ggplot2::aes(x = .data$x, y = .data$y, label = .data$label, vjust = .data$vjust),
        mapping
      )
      list(do.call(
        ggplot2::geom_text,
        c(
          list(mapping = aes, data = df, stat = stat, inherit.aes = FALSE),
          if (is.null(mapping$hjust)) list(hjust = hjust),
          extras
        )
      ))
    }
  )
  layer$text <- list(df = df, hjust = hjust, extras = extras, mapping = mapping)
  layer
}
