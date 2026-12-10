# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2026 Xavier Robin
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

# Hypervolume under the manifold (HUM) of Li & Fine (2008) of a multiclass
# curve with one column of scores per class: the probability that M
# observations, one of each class, are all assigned to their class by the
# assignment with the smallest sum of squared distances between the scores of
# an observation and the vertex of its class (rule R_III, p. 569). The object
# mirrors 'vus'.

hum <- function(roc) {
  UseMethod("hum")
}

hum.mv.multiclass.roc <- function(roc) {
  data <- hum_data(roc)
  volume <- hum_value(data, multiclass_rows(roc)) * ifelse(roc$percent, 100, 1)
  attr(volume, "percent") <- roc$percent
  attr(volume, "roc") <- roc_utils_bare_curve(roc)
  class(volume) <- "hum"
  volume
}

hum.multiclass.roc <- function(roc) {
  stop("'hum' needs a multiclass ROC curve with one column of predictions per class. See vus() for a single predictor on ordered classes.", call. = FALSE)
}

# The 'direction' a multivariate multiclass curve was built with: ">" if the
# observations of a class have higher values in its column
multiclass_direction <- function(mc) {
  if (mc$versus == "rest") {
    # the class of the column is the cases of the curve
    return(ifelse(mc$rocs[[1]]$direction == ">", "<", ">"))
  }
  if (multiclass_two_per_pair(mc)) mc$rocs[[1]][[1]]$direction else mc$rocs[[1]]$direction
}

# All the permutations of 1..n, one per row, the identity first
hum_permutations <- function(n) {
  if (n == 1) {
    return(matrix(1L, 1, 1))
  }
  shorter <- hum_permutations(n - 1L)
  do.call(rbind, lapply(seq_len(n), function(first) cbind(first, matrix(seq_len(n)[-first][shorter], ncol = n - 1L))))
}

# The data of the HUM of a multiclass curve:
# - rows: the rows of the observations of each level, with all their scores;
# - vector: the index of the scores of each of these rows among the distinct
#   vectors of scores of the level;
# - kernel: an array with one dimension per level, over these vectors:
#   whether each tuple of one vector per class is correctly assigned.
# The sum of squared distances of an assignment is a constant minus twice the
# sum of the scores of the observations in the column of the class they are
# assigned to: the tuple is correct if no other assignment has a higher sum
# (a lower one with direction "<") than that of each observation in its own
# class. When t assignments have that same highest sum, the correct one
# included, it counts 1/t: 1/2 for two classes, as a tie in the AUC.
# The sums are compared through the gain of each observation in the column of
# another class: with two classes, the comparison of the AUC of
# score = "difference", which rounds the two differences. The sign of a sum
# of gains that is within its rounding error of 0 is computed exactly, from
# the scores.
hum_data <- function(mc) {
  if (!is.null(mc$weights)) {
    stop("'hum' is not available for multiclass ROC curves with observation 'weights'.", call. = FALSE)
  }
  levels <- as.character(mc$levels)
  scores <- as.matrix(mc$predictor[, levels, drop = FALSE])
  storage.mode(scores) <- "double"
  if (multiclass_direction(mc) == "<") {
    scores <- -scores
  }
  complete <- stats::complete.cases(scores)
  rows <- lapply(levels, function(level) which(mc$response %in% level & complete))
  distinct <- lapply(rows, function(class.rows) hum_distinct(scores[class.rows, , drop = FALSE]))
  vectors <- lapply(seq_along(levels), function(class) scores[rows[[class]][distinct[[class]]$first], , drop = FALSE])
  # the gain of each vector of each class in the columns of the others
  gains <- lapply(seq_along(levels), function(class) vectors[[class]] - vectors[[class]][, class])
  sizes <- vapply(vectors, nrow, integer(1))
  beaten <- array(FALSE, sizes)
  ties <- array(1, sizes)
  permutations <- hum_permutations(length(levels))
  tuples.sum <- function(values) Reduce(function(a, b) outer(a, b, "+"), values)
  largest <- lapply(vectors, function(vector) do.call(pmax, c(list(0), lapply(seq_along(levels), function(col) abs(vector[, col])))))
  bound <- tolerance_hum_sum * length(levels) * tuples.sum(largest)
  for (p in seq_len(nrow(permutations))[-1]) {
    gain <- tuples.sum(lapply(seq_along(levels), function(class) gains[[class]][, permutations[p, class]]))
    close <- which(abs(gain) <= bound)
    if (length(close) > 0) {
      # the scores of these tuples in the assignment, minus those in their class
      tuples <- arrayInd(close, sizes)
      terms <- do.call(cbind, lapply(seq_along(levels), function(class) {
        vector <- vectors[[class]][tuples[, class], , drop = FALSE]
        cbind(vector[, permutations[p, class]], -vector[, class])
      }))
      gain[close] <- hum_sum_sign(terms)
    }
    beaten <- beaten | gain > 0
    ties <- ties + (gain == 0)
  }
  list(rows = rows, vector = lapply(distinct, `[[`, "id"), kernel = array((!beaten) / ties, sizes))
}

# The distinct rows of a matrix of scores: the index of the distinct row of
# each row ('id') and the first row of each distinct one ('first')
hum_distinct <- function(scores) {
  n <- nrow(scores)
  if (n == 0) {
    return(list(id = integer(0), first = integer(0)))
  }
  order <- do.call(base::order, lapply(seq_len(ncol(scores)), function(col) scores[, col]))
  sorted <- scores[order, , drop = FALSE]
  new <- c(TRUE, rowSums(sorted[-1, , drop = FALSE] != sorted[-n, , drop = FALSE]) > 0)
  id <- integer(n)
  id[order] <- cumsum(new)
  list(id = id, first = order[new])
}

# The exact sign of the sum of each row of 'terms'. Each pass replaces two
# neighbours by their rounded sum and its rounding error, itself a double,
# which keeps the sum of the row: the algorithm TwoSum of Knuth, as given by
# Ogita, Rump & Oishi (2005, SIAM J. Sci. Comput. 26:1955-1988, algorithm 3.1
# and theorem 3.4, p. 1961-1962), applied to a vector as their algorithm 4.3
# (VecSum, p. 1965). When a pass changes nothing, each term is at most half a unit in the last place of
# the next one: the last term has the sign of the sum. A sum of scores that
# overflows gives NA.
hum_sum_sign <- function(terms) {
  # a few passes are enough: one more than the terms in every case tried
  for (pass in seq_len(10 * ncol(terms))) {
    before <- terms
    for (j in seq_len(ncol(terms))[-1]) {
      a <- terms[, j]
      b <- terms[, j - 1]
      sum <- a + b
      rounded.b <- sum - a
      terms[, j - 1] <- (a - (sum - rounded.b)) + (b - rounded.b)
      terms[, j] <- sum
    }
    if (identical(terms, before)) {
      return(sign(terms[, ncol(terms)]))
    }
  }
  stop("The exact comparison of the assignments of 'hum' did not end.")
}

# The HUM of the rows 'idx' of the data of a curve, in fraction: the mean of
# the kernel of hum_data() over the tuples of these rows (Li & Fine 2008,
# eq. 2.2), each counted as many times as it is drawn. NA if a class has no
# observation.
hum_value <- function(data, idx) {
  if (any(lengths(data$rows) == 0)) {
    return(NA_real_)
  }
  volume <- data$kernel
  for (class in rev(seq_along(data$rows))) {
    counts <- tabulate(data$vector[[class]][match(idx, data$rows[[class]])], dim(data$kernel)[class])
    volume <- matrix(volume, ncol = length(counts)) %*% counts / sum(counts)
  }
  if (is.nan(volume)) NA_real_ else as.numeric(volume)
}
