# Monte Carlo error of the bootstrap and permutation methods as a function of
# boot.n: generates the numbers of the FAQ entry on boot.n (vignettes/FAQ.Rmd).
# Maintainer only. Run it with the version of pROC to check installed:
#
#   Rscript tools/boot_n_simulation.R <output directory> [cores]
#
# For each case, 'runs' independent runs of max(boot.n) replicates of the aSAH
# data are drawn. A run with a lower boot.n is a slice of these replicates, so
# there are more runs for the lower values. Takes about 1.5 h of CPU time.

library(pROC)
options(pROCProgress = FALSE)
args <- commandArgs(TRUE)
out <- args[1]
cores <- if (length(args) > 1) as.integer(args[2]) else 2L
runs <- 200
boot.n <- c(100, 200, 500, 1000, 2000, 5000, 10000)
B <- max(boot.n)

RNGkind("L'Ecuyer-CMRG")
set.seed(42)

build <- function(x) roc(aSAH$outcome, x, levels = c("Good", "Poor"), direction = "<")
s100b <- build(aSAH$s100b)
ndka <- build(aSAH$ndka)
wfns <- build(aSAH$wfns)
partial <- function(roc) auc(roc, partial.auc = c(1, 0.8))

# One column per run
draw <- function(FUN) {
  simplify2array(parallel::mclapply(seq_len(runs), function(i) FUN(), mc.cores = cores))
}
# The AUCs of the two curves in each replicate: 2 x B x runs
draw_aucs <- function(x, y) {
  draw(function() attr(cov(x, y, method = "bootstrap", paired = TRUE, boot.n = B, boot.return = TRUE), "resampled.values"))
}
# Apply FUN to consecutive slices of n replicates within each run. With 'y',
# the replicates of a second statistic, FUN takes both.
slices <- function(x, n, FUN, y = NULL) {
  start <- seq(1, length(x), by = n)
  vapply(start, function(i) {
    at <- i:(i + n - 1)
    if (is.null(y)) FUN(x[at]) else FUN(x[at], y[at])
  }, numeric(1))
}
summarise <- function(case, x, FUN, y = NULL) {
  do.call(rbind, lapply(boot.n, function(n) {
    v <- slices(x, n, FUN, y)
    data.frame(
      case = case, boot.n = n, mean = mean(v), sd = sd(v),
      low = quantile(v, 0.025, names = FALSE), high = quantile(v, 0.975, names = FALSE),
      significant = mean(v < 0.05)
    )
  }))
}
bound <- function(p) function(x) quantile(x, p, names = FALSE)
# roc.test(method = "bootstrap"): D = difference / SD of the replicates
p_value <- function(d) function(x) 2 * pnorm(-abs(d) / sd(x))

results <- list()
add <- function(...) results[[length(results) + 1]] <<- summarise(...)

aucs <- draw_aucs(auc(s100b), auc(ndka))
add("AUC, 95% CI, lower", aucs[1, , ], bound(0.025))
add("AUC, 95% CI, upper", aucs[1, , ], bound(0.975))
add("AUC, 99% CI, lower", aucs[1, , ], bound(0.005))
add("AUC, 99% CI, upper", aucs[1, , ], bound(0.995))
add("var", aucs[1, , ], stats::var)
add("cov", aucs[1, , ], stats::cov, y = aucs[2, , ])
add("Test, S100B/NDKA, AUC", aucs[1, , ] - aucs[2, , ], p_value(auc(s100b) - auc(ndka)))

aucs <- draw_aucs(partial(s100b), partial(ndka))
add("Partial AUC, 95% CI, lower", aucs[1, , ], bound(0.025))
add("Partial AUC, 95% CI, upper", aucs[1, , ], bound(0.975))
add("Test, S100B/NDKA, partial AUC", aucs[1, , ] - aucs[2, , ], p_value(partial(s100b) - partial(ndka)))

aucs <- draw_aucs(auc(ndka), auc(wfns))
add("Test, NDKA/WFNS, AUC", aucs[1, , ] - aucs[2, , ], p_value(auc(ndka) - auc(wfns)))

# One statistic of the S100B curve, with the internals of confint
sorted <- pROC:::roc_utils_sort_for_resampling(s100b, TRUE)
draw_statistic <- function(statistic, ...) {
  draw(function() {
    pROC:::bootstrap.replicates(B, pROC:::bootstrap.replicate,
      roc = sorted, stratified = TRUE, statistic = statistic, ...,
      na = NA_real_, FUN.VALUE = NA_real_
    )
  })
}
add_ci <- function(case, x) {
  add(paste0(case, ", 95% CI, lower"), x, bound(0.025))
  add(paste0(case, ", 95% CI, upper"), x, bound(0.975))
}
# confint(s100b, "se", specificities = 0.9) and "sp", sensitivities = 0.9
add_ci("Sensitivity", draw_statistic(pROC:::bootstrap.se, sp = 0.9))
add_ci("Specificity", draw_statistic(pROC:::bootstrap.sp, se = 0.9))
# confint(s100b, "coords", x = "best", ret = "threshold")
best_threshold <- function(curve) {
  pROC:::bootstrap.coords(curve,
    x = "best", input = "threshold", ret = "threshold",
    best.method = "youden", best.weights = c(1, 0.5), best.policy = "random"
  )[1, 1]
}
add_ci("Best threshold", draw_statistic(best_threshold))
# confint(aupr(s100b))
add_ci("AUPR", draw_statistic(pROC:::bootstrap.pr.statistic, type = "aupr"))

# Venkatraman's test: which permutations are at least as extreme as the data
venkatraman <- function(x, y) {
  draw(function() {
    stats <- pROC:::venkatraman.paired.test(x, y, B)
    as.numeric(stats[[2]] >= stats[[1]])
  })
}
add("Venkatraman, ties", venkatraman(s100b, ndka), mean)
# The same data, with the ties broken once, before the runs
set.seed(42)
s100b.untied <- build(rank(aSAH$s100b, ties.method = "random"))
ndka.untied <- build(rank(aSAH$ndka, ties.method = "random"))
add("Venkatraman, no ties", venkatraman(s100b.untied, ndka.untied), mean)

results <- do.call(rbind, results)
results[-(1:2)] <- signif(results[-(1:2)], 4)
write.csv(results, file.path(out, "FAQ_boot_n.csv"), row.names = FALSE, quote = 1)
print(results)
