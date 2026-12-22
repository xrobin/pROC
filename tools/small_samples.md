---
output:
    github_document:
        toc: false
params:
    datasets: 100000
    boot.n: 2000
    cores: 4
---

<!-- small_samples.md is generated from small_samples.Rmd. Please edit that file -->



# Bias of the variance of the AUC in small samples

This report reproduces Figure 1 of Tcheuko et al. (2016, p. 92) with pROC:
the bias of the variance of the AUC estimated by `var()` with
`method = "unbiased"`, `"delong"` and `"hanley.mcneil"`, with the bootstrap
(`method = "bootstrap"`) added. It writes
`vignettes/small_samples.svg`. It is maintainer-only: knit it from the package
root with the version of pROC to check installed:


``` r
rmarkdown::render("tools/small_samples.Rmd", params = list(cores = 10))
# a preview, in a few minutes:
rmarkdown::render("tools/small_samples.Rmd", params = list(datasets = 1000, boot.n = 200))
# or on one core (Windows):
rmarkdown::render("tools/small_samples.Rmd", params = list(cores = 1))
# without pandoc, with all the parameters:
params <- list(datasets = 100000, boot.n = 2000, cores = 10)
knitr::opts_chunk$set(cache.path = "tools/small_samples_cache/")
knitr::knit("tools/small_samples.Rmd", output = "tools/small_samples.md")
```

The bootstrap takes most of the time: about 0.3 seconds per dataset with
`boot.n = 2000`, that is about 200 hours of CPU for the
1e+05 datasets of the 24 sizes. The
simulation is cached for `datasets` and `boot.n` (not `cores`): knit again with
the same values to redraw the figure without it, or delete
`tools/small_samples_cache` to run it again. Its results are also written to
`tools/small_samples_<datasets>_<boot.n>.csv`.

## Design

As in Tcheuko et al. (2016, section 7.1, p. 92), the cases are drawn from
N(1.47, 1) and the controls from N(0, 1), or the cases from an exponential
distribution of rate 0.9 and the controls of rate 5.1, both with an AUC of
about 0.85. There are n = 3m/2 controls for m cases, and the pooled sample size
n + m is between 5 and 60: here the multiples of 5, where n and m are whole
numbers. For each size, 1e+05 datasets
are simulated, and the bootstrap uses `boot.n = ` 2000
replicates. The true variance of the AUC is the variance of their AUCs, and
the bias of an estimate is its mean minus the true variance, in percent of the
true variance.

The paper's "Hanley variance" is `method = "hanley.mcneil"`, with Q1 and Q2
counted from the data: `"hanley.mcneil.exp"` (Q1 and Q2 of the exponential
model) is far from it, e.g. at 50 in the normal panel (see the table below).

With continuous data (no ties), the variance of the stratified bootstrap tends
to that of `"hanley.mcneil"` as `boot.n` grows: the two sets of points should
coincide.

The Monte Carlo error of the bias is computed by the delta method from the
error of the mean estimate and of the true variance, and printed in the table
below (`se`, in percent). Most of it comes from the true variance, which all the
methods share: their points move up and down together. The figure shows it as
a band for the bootstrap, whose estimates also vary with the random
resampling.


``` r
library(pROC)
library(parallel)

methods <- c("unbiased", "delong", "hanley.mcneil", "hanley.mcneil.exp")

estimates <- function(controls, cases) {
  r <- roc(controls = controls, cases = cases, direction = "<", quiet = TRUE)
  c(
    auc = as.numeric(r$auc),
    vapply(methods, function(method) var(r, method = method), 0),
    bootstrap = var(r, method = "bootstrap", boot.n = params$boot.n, progress = "none")
  )
}

distributions <- list(
  normal = function(n, m) list(controls = rnorm(n), cases = rnorm(m, 1.47)),
  exponential = function(n, m) list(controls = rexp(n, 5.1), cases = rexp(m, 0.9))
)

# The relative bias of each estimate and its standard error: the
# influence of each dataset on mean(v) / var(auc) - 1
relative_bias <- function(res) {
  auc <- res["auc", ]
  true <- var(auc)
  t(apply(res[-1, , drop = FALSE], 1, function(v) {
    ratio <- mean(v) / true
    influence <- (v - mean(v)) / true - ratio * ((auc - mean(auc))^2 - true) / true
    c(bias = 100 * (ratio - 1), se = 100 * sd(influence) / sqrt(length(v)))
  }))
}

RNGkind("L'Ecuyer-CMRG")
set.seed(2016)
chunks <- lengths(splitIndices(params$datasets, params$cores))
results <- list()
for (distribution in names(distributions)) {
  for (N in seq(5, 60, 5)) {
    m <- N / 2.5
    n <- N - m
    res <- do.call(cbind, mclapply(chunks, function(k) {
      replicate(k, do.call(estimates, distributions[[distribution]](n, m)))
    }, mc.cores = params$cores))
    # Progress on the console, not in the report
    cat(format(Sys.time()), distribution, N, "\n", file = stderr())
    b <- relative_bias(res)
    results[[length(results) + 1]] <- data.frame(
      distribution = distribution, N = N, controls = n, cases = m,
      method = rownames(b), b
    )
  }
}
results <- do.call(rbind, results)
write.csv(results, sprintf("small_samples_%d_%d.csv", params$datasets, params$boot.n), row.names = FALSE)
```

## Results


``` r
# The symbols of the paper
styles <- list(
  unbiased = list(label = "Unbiased variance", pch = 1),
  delong = list(label = "DeLong variance", pch = 8),
  hanley.mcneil = list(label = "Hanley variance", pch = 17),
  bootstrap = list(label = "Bootstrap variance", pch = 5)
)
band <- "#c6dbef"
titles <- c(normal = "Normal", exponential = "Exponential")

draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 0.8), oma = c(3, 0, 0, 0), las = 1)
  shown <- results[results$method %in% names(styles), ]
  boot <- shown[shown$method == "bootstrap", ]
  ylim <- range(shown$bias, boot$bias - 1.96 * boot$se, boot$bias + 1.96 * boot$se)
  for (distribution in names(titles)) {
    d <- shown[shown$distribution == distribution, ]
    plot(NA, xlim = c(5, 60), ylim = ylim, xlab = "Pooled sample size", ylab = "Bias %",
         main = titles[[distribution]], font.main = 1)
    # The 95% Monte Carlo error of the bootstrap first, in the background
    b <- d[d$method == "bootstrap", ]
    polygon(c(b$N, rev(b$N)), c(b$bias - 1.96 * b$se, rev(b$bias + 1.96 * b$se)), col = band, border = NA)
    box()
    for (method in names(styles)) {
      s <- d[d$method == method, ]
      points(s$N, s$bias, pch = styles[[method]]$pch)
    }
  }
  # One legend for both panels, below them
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", c(vapply(styles, `[[`, "", "label"), "Bootstrap, 95% Monte Carlo error"),
         pch = c(vapply(styles, `[[`, 0, "pch"), 15), col = c(rep("black", length(styles)), band),
         pt.cex = c(rep(1, length(styles)), 2), ncol = 3, bty = "n", cex = 0.85)
}

# A vector image: svg() draws with cairo, without a display
svg("../vignettes/small_samples.svg", width = 9, height = 4.7)
draw()
invisible(dev.off())
knitr::include_graphics("../vignettes/small_samples.svg")
```

![plot of chunk figure](../vignettes/small_samples.svg)


``` r
knitr::kable(reshape(results[c("distribution", "N", "method", "bias", "se")], idvar = c("distribution", "N"),
                     timevar = "method", direction = "wide"), digits = 1, row.names = FALSE)
```



|distribution |  N| bias.unbiased| se.unbiased| bias.delong| se.delong| bias.hanley.mcneil| se.hanley.mcneil| bias.hanley.mcneil.exp| se.hanley.mcneil.exp| bias.bootstrap| se.bootstrap|
|:------------|--:|-------------:|-----------:|-----------:|---------:|------------------:|----------------:|----------------------:|--------------------:|--------------:|------------:|
|normal       |  5|          -0.9|         0.6|        23.4|       0.7|              -21.1|              0.5|                  -23.4|                  0.5|          -21.1|          0.5|
|normal       | 10|           0.0|         0.5|        14.0|       0.6|               -1.7|              0.5|                    0.0|                  0.5|           -1.7|          0.5|
|normal       | 15|           0.3|         0.5|        10.1|       0.5|                1.6|              0.5|                    7.2|                  0.5|            1.6|          0.5|
|normal       | 20|          -0.4|         0.5|         7.1|       0.5|                1.5|              0.5|                    9.6|                  0.5|            1.5|          0.5|
|normal       | 25|           0.4|         0.5|         6.5|       0.5|                2.5|              0.5|                   12.4|                  0.5|            2.5|          0.5|
|normal       | 30|          -0.1|         0.5|         5.1|       0.5|                1.9|              0.5|                   13.0|                  0.5|            1.9|          0.5|
|normal       | 35|           0.7|         0.5|         5.2|       0.5|                2.6|              0.5|                   14.6|                  0.5|            2.6|          0.5|
|normal       | 40|           0.2|         0.5|         4.1|       0.5|                2.0|              0.5|                   14.8|                  0.5|            2.0|          0.5|
|normal       | 45|           0.3|         0.5|         3.8|       0.5|                2.0|              0.5|                   15.4|                  0.5|            2.0|          0.5|
|normal       | 50|           0.2|         0.5|         3.4|       0.5|                1.8|              0.5|                   15.8|                  0.5|            1.8|          0.5|
|normal       | 55|           0.9|         0.5|         3.8|       0.5|                2.4|              0.5|                   16.8|                  0.5|            2.4|          0.5|
|normal       | 60|          -0.3|         0.5|         2.3|       0.5|                1.1|              0.5|                   15.7|                  0.5|            1.1|          0.5|
|exponential  |  5|          -0.4|         0.6|        19.4|       0.7|              -28.3|              0.4|                  -35.4|                  0.4|          -28.3|          0.4|
|exponential  | 10|           0.7|         0.5|        11.9|       0.6|               -6.9|              0.5|                  -14.4|                  0.4|           -6.9|          0.5|
|exponential  | 15|          -0.9|         0.5|         6.7|       0.5|               -4.2|              0.5|                  -10.3|                  0.4|           -4.2|          0.5|
|exponential  | 20|           0.3|         0.5|         6.2|       0.5|               -1.4|              0.5|                   -6.5|                  0.4|           -1.5|          0.5|
|exponential  | 25|          -0.4|         0.5|         4.4|       0.5|               -1.4|              0.5|                   -5.6|                  0.4|           -1.4|          0.5|
|exponential  | 30|           0.2|         0.5|         4.2|       0.5|               -0.4|              0.5|                   -4.1|                  0.5|           -0.4|          0.5|
|exponential  | 35|           0.0|         0.5|         3.5|       0.5|               -0.4|              0.5|                   -3.7|                  0.4|           -0.4|          0.5|
|exponential  | 40|           0.3|         0.5|         3.3|       0.5|                0.0|              0.5|                   -2.9|                  0.4|            0.0|          0.5|
|exponential  | 45|           0.0|         0.5|         2.7|       0.5|               -0.2|              0.5|                   -2.9|                  0.5|           -0.2|          0.5|
|exponential  | 50|           0.5|         0.5|         2.9|       0.5|                0.3|              0.5|                   -2.1|                  0.5|            0.3|          0.5|
|exponential  | 55|           0.2|         0.5|         2.4|       0.5|                0.1|              0.5|                   -2.0|                  0.5|            0.1|          0.5|
|exponential  | 60|          -0.4|         0.5|         1.6|       0.5|               -0.5|              0.5|                   -2.4|                  0.4|           -0.5|          0.5|



## Reference

Lucas Tcheuko, Brandon Gallas and Frank Samuelson (2016) "Using
ANOVA/random-effects variance estimates to compute a two-sample U-statistic of
order (1,1) estimate of variance". *Journal of Statistical Theory and Practice*
**10**, 87--99. DOI:
[10.1080/15598608.2015.1077759](https://doi.org/10.1080/15598608.2015.1077759).
