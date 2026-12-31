# ROCFIT (one curve, rating data) against smooth(method = "binormal")
source("tools/program_comparison/lib.R")
set.seed(20261229)
N <- 600
res <- vector("list", N)
for (i in seq_len(N)) {
  nn <- sample(c(8, 15, 30, 60, 150, 400), 1)
  np <- sample(c(8, 15, 30, 60, 150, 400), 1)
  K <- sample(3:11, 1)
  d <- drop_empty(sim_rating(nn, np, K, runif(1, 0, 3), exp(runif(1, log(0.5), log(2.5)))))
  if (length(d$neg) < 3) {
    res[[i]] <- list(skip = TRUE)
    next
  }
  inp <- file.path(sw, "rocfit.in")
  out <- file.path(sw, "rocfit.out")
  writeLines(rocfit_block("SIM", d), inp)
  system2(file.path(bin, "rocfit"), stdin = inp, stdout = out, stderr = out)
  f <- parse_rocfit(readLines(out, warn = FALSE))
  r <- from_counts(d$neg, d$pos)
  p <- proc_fit(r)
  res[[i]] <- list(d = d, rocfit = f, proc = p, merged = if (p$error) NA else p$value[["ncut"]] + 1 < length(d$neg))
}
saveRDS(res, file.path(sw, "rocfit.rds"))
res <- Filter(function(x) is.null(x$skip), res)
st <- sapply(res, function(x) x$rocfit$status)
pe <- sapply(res, function(x) x$proc$error)
pw <- sapply(res, function(x) length(x$proc$warnings) > 0)
cat("datasets", length(res), "\n")
print(table(ROCFIT = st, pROC = ifelse(pe, "error", ifelse(pw, "warning", "ok"))))
both <- res[st == "ok" & !pe]
D <- t(sapply(both, function(x) abs(x$rocfit$v - x$proc$value[names(x$rocfit$v)])))
mg <- sapply(both, function(x) x$merged)
cat("\nmax abs difference, no merged categories (n =", sum(!mg), "):\n")
print(signif(apply(D[!mg, , drop = FALSE], 2, max), 3))
cat("max abs difference, merged categories (n =", sum(mg), "):\n")
print(signif(apply(D[mg, , drop = FALSE], 2, max), 3))
cat("\npROC errors:\n")
print(table(substr(sapply(res[pe], function(x) x$proc$value), 1, 110), st[pe]))
cat("\npROC warnings:\n")
print(table(substr(unlist(lapply(res[pw & !pe], function(x) unique(x$proc$warnings))), 1, 110)))
cat("\nROCFIT messages:\n")
print(table(substr(unlist(lapply(res[st != "ok"], function(x) x$rocfit$msg)), 1, 120)))
res <- Filter(function(x) is.null(x$skip), readRDS(file.path(sw, "rocfit.rds")))
st <- sapply(res, function(x) x$rocfit$status)
pe <- sapply(res, function(x) x$proc$error)
both <- res[st == "ok" & !pe]
mg <- sapply(both, function(x) x$merged)
show <- function(x) {
  cat("neg", x$d$neg, "| pos", x$d$pos, "\n")
  print(signif(rbind(ROCFIT = x$rocfit$v, pROC = x$proc$value[names(x$rocfit$v)]), 7))
}
D <- t(sapply(both, function(x) abs(x$rocfit$v - x$proc$value[names(x$rocfit$v)])))
cat("unmerged: datasets with any of a,b,auc,se,logl differing by more than 1.5e-4:", sum(apply(D[!mg, c("a", "b", "auc", "se", "logl")] > 1.5e-4, 1, any)), "of", sum(!mg), "\n")
cat("unmerged: quantiles of |diff a|:", signif(quantile(D[!mg, "a"], c(.5, .9, .99, 1)), 3), "\n")
o <- order(-D[, "a"] * !mg)
for (i in o[1:4]) show(both[[i]])
cat("\nmerged: quantiles of |diff se|:", signif(quantile(D[mg, "se"], c(.5, .9, .99, 1)), 3), " |diff va|:", signif(quantile(D[mg, "va"], c(.5, .9, .99, 1)), 3), "\n")
o <- order(-D[, "se"] * mg)
for (i in o[1:3]) show(both[[i]])
cat("\nROCFIT no convergence, pROC ok:\n")
for (x in res[st == "noconv"]) {
  cat("neg", x$d$neg, "| pos", x$d$pos, "\n")
  print(signif(x$proc$value, 5))
}
# Variance from the expected and from the observed information, with every
# category and with merged categories, for three of the tables above
ns <- asNamespace("pROC")
vc <- function(fit, k, l, observed) {
  d <- ns$binormal_derivatives(c(fit$a, fit$b, fit$cutpoints), k, l, observed = observed)
  v <- solve(ns$binormal_schur(d)$complement)
  fg <- c(ns$f.full(fit$a, fit$b), ns$g.full(fit$a, fit$b))
  c(var.a = v[1, 1], cov = v[1, 2], var.b = v[2, 2], se.auc = sqrt(sum(fg * (v %*% fg))))
}
one <- function(neg, pos, rocfit) {
  s <- smooth(from_counts(neg, pos))
  m <- s$binormal
  full <- ns$binormal_fit(neg, pos, c(a = m$a, b = m$b))
  cat("\nneg", neg, "| pos", pos, "\n  a, b: every category", round(c(full$a, full$b), 5), "(converged", full$converged, ") ; merged", round(c(m$a, m$b), 5), "\n")
  print(signif(rbind(
    "ROCFIT (printed)" = rocfit, "every category, expected information" = vc(full, neg, pos, FALSE), "merged (pROC), expected information" = vc(m, m$categories$controls, m$categories$cases, FALSE),
    "every category, observed information" = vc(full, neg, pos, TRUE), "merged, observed information" = vc(m, m$categories$controls, m$categories$cases, TRUE)
  ), 5))
}
one(c(11, 7, 0, 6, 36), c(0, 0, 2, 1, 147), c(0.3671, NA, NA, 0.1810))
one(c(21, 39, 9, 0, 0), c(1, 4, 10, 4, 26), c(0.0984, 0.0322, 0.0271, 0.0270))
one(c(3, 3, 0, 0, 2, 0, 0, 0), c(0, 1, 1, 10, 19, 12, 6, 11), c(NA, NA, NA, 0.0692))
