
<!-- small_samples.md is generated from small_samples.Rmd. Please edit that file -->

# Bias of the variance of the AUC in small samples

This report reproduces Figure 1 of Tcheuko et al. (2016, p. 92) with
pROC: the bias of the variance of the AUC estimated by `var()` with
`method = "unbiased"`, `"delong"` and `"hanley.mcneil"`. It writes
`vignettes/small_samples.png`. It is maintainer-only: knit it from the
package root with the version of pROC to check installed:

``` r
rmarkdown::render("tools/small_samples.Rmd")
# or on one core (Windows):
rmarkdown::render("tools/small_samples.Rmd", params = list(cores = 1))
```

It takes about 15 minutes on 4 cores. The simulation is cached: delete
`tools/small_samples_cache` to run it again.

## Design

As in Tcheuko et al. (2016, section 7.1, p. 92), the cases are drawn
from N(1.47, 1) and the controls from N(0, 1), or the cases from an
exponential distribution of rate 0.9 and the controls of rate 5.1, both
with an AUC of about 0.85. There are n = 3m/2 controls for m cases, and
the pooled sample size n + m is between 5 and 60: here the multiples of
5, where n and m are whole numbers. For each size, 100,000 datasets are
simulated. The true variance of the AUC is the variance of their AUCs,
and the bias of an estimate is its mean minus the true variance, in
percent of the true variance.

The paper’s “Hanley variance” is `method = "hanley.mcneil"`, with Q1 and
Q2 counted from the data: `"hanley.mcneil.exp"` (Q1 and Q2 of the
exponential model) is far from it, e.g. at 50 in the normal panel (see
the table below).

The grey band is the 95% Monte Carlo error of the bias (delta method),
the largest of the methods at each size. Most of it comes from the true
variance, which all the methods share: their points move up and down
together within the band. A bias inside the band cannot be told from 0.

``` r
library(pROC)
#> Type 'citation("pROC")' for a citation.
#> 
#> Attaching package: 'pROC'
#> The following objects are masked from 'package:stats':
#> 
#>     cov, smooth, var
#> The following objects are masked from 'package:graphics':
#> 
#>     arrows, polygon
library(parallel)

methods <- c("unbiased", "delong", "hanley.mcneil", "hanley.mcneil.exp")

estimates <- function(controls, cases) {
  r <- roc(controls = controls, cases = cases, direction = "<", quiet = TRUE)
  c(auc = as.numeric(r$auc), vapply(methods, function(method) var(r, method = method), 0))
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
chunks <- rep(params$datasets %/% params$cores, params$cores)
results <- list()
for (distribution in names(distributions)) {
  for (N in seq(5, 60, 5)) {
    m <- N / 2.5
    n <- N - m
    res <- do.call(cbind, mclapply(chunks, function(k) {
      replicate(k, do.call(estimates, distributions[[distribution]](n, m)))
    }, mc.cores = params$cores))
    b <- relative_bias(res)
    results[[length(results) + 1]] <- data.frame(
      distribution = distribution, N = N, controls = n, cases = m,
      method = rownames(b), b
    )
  }
}
results <- do.call(rbind, results)
```

## Results

``` r
# The symbols of the paper
styles <- list(
  unbiased = list(label = "Unbiased variance", pch = 1),
  delong = list(label = "DeLong variance", pch = 8),
  hanley.mcneil = list(label = "Hanley variance", pch = 17)
)
titles <- c(normal = "Normal", exponential = "Exponential")

draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 0.8), oma = c(1.4, 0, 0, 0), las = 1)
  shown <- results[results$method %in% names(styles), ]
  ylim <- range(shown$bias, 1.96 * shown$se, -1.96 * shown$se)
  for (distribution in names(titles)) {
    d <- shown[shown$distribution == distribution, ]
    plot(NA, xlim = c(5, 60), ylim = ylim, xlab = "Pooled sample size", ylab = "Bias %",
         main = titles[[distribution]], font.main = 1)
    # The Monte Carlo error first, in the background
    error <- 1.96 * tapply(d$se, d$N, max)
    sizes <- as.numeric(names(error))
    polygon(c(sizes, rev(sizes)), c(error, -rev(error)), col = "#e3e3e3", border = NA)
    abline(h = 0, col = "#999999", lty = 2)
    box()
    for (method in names(styles)) {
      s <- d[d$method == method, ]
      points(s$N, s$bias, pch = styles[[method]]$pch)
    }
    legend("topright", vapply(styles, `[[`, "", "label"), pch = vapply(styles, `[[`, 0, "pch"),
           bg = "white", cex = 0.85)
  }
  mtext(sprintf("%s simulated datasets per size. Grey band: 95%% Monte Carlo error of the bias.",
                format(params$datasets, big.mark = ",")), side = 1, outer = TRUE, line = 0.2,
        cex = 0.75, col = "#666666")
}

png("../vignettes/small_samples.png", width = 1000, height = 480, res = 110)
draw()
invisible(dev.off())
knitr::include_graphics("../vignettes/small_samples.png")
```

![](../vignettes/small_samples.png)<!-- -->

``` r
knitr::kable(reshape(results[c("distribution", "N", "method", "bias")], idvar = c("distribution", "N"),
                     timevar = "method", direction = "wide"), digits = 1, row.names = FALSE)
```

| distribution |   N | bias.unbiased | bias.delong | bias.hanley.mcneil | bias.hanley.mcneil.exp |
|:-------------|----:|--------------:|------------:|-------------------:|-----------------------:|
| normal       |   5 |           0.1 |        24.4 |              -20.6 |                  -23.1 |
| normal       |  10 |          -0.6 |        13.3 |               -2.4 |                   -0.8 |
| normal       |  15 |          -0.2 |         9.6 |                1.2 |                    6.9 |
| normal       |  20 |           0.2 |         7.8 |                2.2 |                   10.4 |
| normal       |  25 |           0.5 |         6.7 |                2.6 |                   12.6 |
| normal       |  30 |          -0.4 |         4.8 |                1.7 |                   12.7 |
| normal       |  35 |          -0.5 |         4.0 |                1.5 |                   13.5 |
| normal       |  40 |           0.6 |         4.5 |                2.4 |                   15.4 |
| normal       |  45 |          -0.2 |         3.2 |                1.5 |                   14.9 |
| normal       |  50 |          -0.2 |         2.9 |                1.4 |                   15.2 |
| normal       |  55 |          -0.1 |         2.7 |                1.4 |                   15.8 |
| normal       |  60 |          -0.2 |         2.4 |                1.2 |                   15.8 |
| exponential  |   5 |          -0.5 |        19.5 |              -28.2 |                  -35.3 |
| exponential  |  10 |           0.7 |        11.9 |               -7.0 |                  -14.5 |
| exponential  |  15 |           0.4 |         8.1 |               -2.9 |                   -9.1 |
| exponential  |  20 |           0.6 |         6.6 |               -1.1 |                   -6.2 |
| exponential  |  25 |          -0.3 |         4.5 |               -1.3 |                   -5.6 |
| exponential  |  30 |           0.1 |         4.1 |               -0.6 |                   -4.3 |
| exponential  |  35 |           0.3 |         3.7 |               -0.2 |                   -3.5 |
| exponential  |  40 |          -0.1 |         2.9 |               -0.4 |                   -3.3 |
| exponential  |  45 |           0.0 |         2.7 |               -0.2 |                   -2.8 |
| exponential  |  50 |           0.1 |         2.5 |               -0.1 |                   -2.5 |
| exponential  |  55 |          -0.1 |         2.2 |               -0.2 |                   -2.4 |
| exponential  |  60 |          -1.0 |         1.0 |               -1.1 |                   -3.1 |

## Reference

Lucas Tcheuko, Brandon Gallas and Frank Samuelson (2016) “Using
ANOVA/random-effects variance estimates to compute a two-sample
U-statistic of order (1,1) estimate of variance”. *Journal of
Statistical Theory and Practice* **10**, 87–99. DOI:
[10.1080/15598608.2015.1077759](https://doi.org/10.1080/15598608.2015.1077759).
