# Multiclass fixtures: 3 classes of 20, 15 and 25 observations, with one
# column of scores per class (mc.scores, rows summing to 1), a single marker
# (mc.marker) and observation weights (mc.weights). Deterministic, without
# the random number generator.
mc.response <- factor(rep(c("a", "b", "c"), c(20, 15, 25)))
mc.scores <- sapply(c(a = 1, b = 2, c = 3), function(k) {
  1 + sin(seq_len(60) * (k + 0.5)) + 1.2 * (as.integer(mc.response) == k)
})
mc.scores <- mc.scores / rowSums(mc.scores)
mc.marker <- round(as.integer(mc.response) + 1.5 * cos(seq_len(60) * 1.7), 1)
mc.weights <- 1 + (seq_len(60) %% 4) / 2

mc.ovo <- multiclass.roc(mc.response, mc.scores)
mc.ovr <- multiclass.roc(mc.response, mc.scores, versus = "rest")
mc.uv.ovo <- multiclass.roc(mc.response, mc.marker, quiet = TRUE)
mc.uv.ovr <- multiclass.roc(mc.response, mc.marker, versus = "rest", quiet = TRUE)
