# Five curves on parts of aSAH, with ties and steps at the same specificity,
# for average_roc and its plots
fold <- rep(1:5, length.out = nrow(aSAH))
fold.rocs <- lapply(1:5, function(k) {
  roc(aSAH$outcome[fold == k], aSAH$s100b[fold == k], levels = c("Good", "Poor"), direction = "<")
})
fold.rocs.percent <- lapply(fold.rocs, function(r) {
  roc(r$original.response, r$original.predictor, levels = r$levels, direction = r$direction, percent = TRUE)
})
# 'n' curves on parts of aSAH
folds_of_aSAH <- function(n) {
  fold <- rep(seq_len(n), length.out = nrow(aSAH))
  lapply(seq_len(n), function(k) {
    roc(aSAH$outcome[fold == k], aSAH$s100b[fold == k], levels = c("Good", "Poor"), direction = "<")
  })
}
