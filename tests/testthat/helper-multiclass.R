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

# Ordered classes: the marker increases from a to c, with ties, and a second
# marker on the same observations
mc.ordered <- multiclass.roc(mc.response, mc.marker, direction = "<", ordered = TRUE)
mc.marker2 <- round(as.integer(mc.response) + 2 * sin(seq_len(60) * 2.3), 1)
mc.ordered2 <- multiclass.roc(mc.response, mc.marker2, direction = "<", ordered = TRUE)

# The VUS over all the tuples, with the ties of Nakas & Yiannoutsos (2004,
# p. 3440): 'x' is a list of the values of each class, in increasing order
vus_brute_force <- function(x) {
  kernel <- apply(as.matrix(expand.grid(x)), 1, function(tuple) {
    if (is.unsorted(tuple)) 0 else 1 / prod(factorial(rle(tuple)$lengths))
  })
  mean(kernel)
}

# One curve per pair on the difference of the scores of its classes (AUCmu)
mc.mu <- multiclass.roc(mc.response, mc.scores, score = "difference")

# Scores with ties that are exact in floating point (multiples of 1/8), and a
# second set of scores on the same observations
mc.scores.ties <- round(mc.scores * 8) / 8
mc.ties <- multiclass.roc(mc.response, mc.scores.ties)
mc.scores2 <- mc.scores^2 / rowSums(mc.scores^2)
mc.ovo2 <- multiclass.roc(mc.response, mc.scores2)

# The HUM over all the tuples, with the rule R_III of Li & Fine (2008,
# p. 569): the assignment of the observations of a tuple to the classes with
# the smallest sum of squared distances to the vertices of the classes.
# Assignments at the same smallest distance share the tuple.
hum_brute_force <- function(scores, response, levels = colnames(scores)) {
  vertices <- diag(length(levels))
  permutations <- hum_permutations(length(levels))
  tuples <- as.matrix(expand.grid(lapply(levels, function(level) which(response == level))))
  mean(apply(tuples, 1, function(tuple) {
    distances <- apply(permutations, 1, function(classes) sum((scores[tuple, levels] - vertices[classes, ])^2))
    (distances[1] == min(distances)) / sum(distances == min(distances))
  }))
}
