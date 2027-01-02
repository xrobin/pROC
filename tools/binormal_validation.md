
- [Validation of the maximum-likelihood binormal
  fit](#validation-of-the-maximum-likelihood-binormal-fit)
  - [Design](#design)
  - [Small datasets (D&B Tables 1, 3, 4 and
    5)](#small-datasets-db-tables-1-3-4-and-5)
  - [Large datasets (D&B Table 2)](#large-datasets-db-table-2)
  - [Standard error of the AUC (delta
    method)](#standard-error-of-the-auc-delta-method)
  - [Categories of continuous data (MH&S Tables I and
    II)](#categories-of-continuous-data-mhs-tables-i-and-ii)
  - [Discussion](#discussion)

<!-- binormal_validation.md is generated from binormal_validation.Rmd. Please edit that file -->

# Validation of the maximum-likelihood binormal fit

This report checks `smooth(method = "binormal")`, the maximum-likelihood
fit of the binormal model $\Phi^{-1}(TPF) = a + b \Phi^{-1}(FPF)$,
against the published results of ROCFIT, the maximum-likelihood program
of Metz, and the standard error of its AUC by the delta method
(`var(method = "ml")`). On continuous data, it checks the categories of
the fit against those of LABROC4, the program of Metz for such data. It
is maintainer-only: knit it from the package root with the version of
pROC to check installed:

``` r
rmarkdown::render("tools/binormal_validation.Rmd")
# or on one core (Windows):
rmarkdown::render("tools/binormal_validation.Rmd", params = list(cores = 1))
```

It takes a few minutes on 4 cores.

The simulated datasets depend on the number of cores, printed below: each
worker has its own random stream.

Sources:

- **D&A**: Dorfman DD, Alf E (1969) Maximum-likelihood estimation of
  parameters of signal-detection theory and determination of confidence
  intervals — rating-method data. *J Math Psychol* 6:487–496.
- **MH&S**: Metz CE, Herman BA, Shen J-H (1998) Maximum likelihood
  estimation of receiver operating characteristic (ROC) curves from
  continuously-distributed data. *Stat Med* 17:1033–1053.
- **D&B**: Dorfman DD, Berbaum KS (1995) Degeneracy and discrete
  receiver operating characteristic rating data. *Acad Radiol*
  2:907–915.
- **O&M**: Obuchowski NA, McClish DK (1997) Sample size determination
  for diagnostic accuracy studies involving binormal ROC curve indices.
  *Stat Med* 16:1529–1542.
- **Pepe**: Pepe MS (2003) *The Statistical Evaluation of Medical Tests
  for Classification and Prediction*. Oxford University Press.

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
B <- params$B
cores <- params$cores
RNGkind("L'Ecuyer-CMRG")
set.seed(20261106)
c(pROC = as.character(packageVersion("pROC")), R = R.version.string, cores = cores)
#>                           pROC                              R 
#>                    "1.19.9999" "R version 4.3.3 (2024-02-29)" 
#>                          cores 
#>                            "4"
```

## Design

D&B (p. 909) sample five-category datasets from the population of Metz:
the binormal curve with $a = 1.5$ and $b = 0.8$, with the operating
points (FPF, TPF) = (0.00025, 0.10), (0.000328, 0.25), (0.03040, 0.50)
and (0.28114, 0.85). The FPF 0.000328 is not on the curve: a TPF of 0.25
needs an FPF of 0.00328. The cut-points are taken from the TPFs, as in
the report of the proper fit. Each dataset is fitted with
`method = "binormal"`; the least-squares line on normal-deviate axes
(the binormal smoothing of pROC 1.19, and the start of the fit) is shown
for comparison.

ROCFIT gives an exact fit with infinite parameters for degenerate
datasets and “does not compute diagnostic accuracy in such situations”
(D&B p. 907); D&B report its means on the non-degenerate datasets separately.
pROC refuses the same data with an error (a single point, or points all
on one horizontal or vertical binormal curve), so its means are taken
over the datasets it fits.

``` r
a <- 1.5
b <- 0.8
cuts <- sort((a - qnorm(c(0.10, 0.25, 0.50, 0.85))) / b)
true <- c(a = a, b = b, auc = pnorm(a / sqrt(1 + b^2)))
fpf.at <- c(0.05, 0.10, 0.20)
pa.bounds <- c(0, 0.25, 0.5, 0.75, 1)
# partial areas under TPF = pnorm(a + b * qnorm(FPF)) between the FPF bounds
partial.areas <- function(a, b) {
  vapply(1:4, function(i) {
    integrate(function(x) pnorm(a + b * qnorm(x)), pa.bounds[i], pa.bounds[i + 1])$value
  }, numeric(1))
}
one <- function(n.controls, n.cases) {
  r <- roc(
    controls = findInterval(rnorm(n.controls), cuts), cases = findInterval(rnorm(n.cases, a / b, 1 / b), cuts),
    direction = "<", quiet = TRUE
  )
  s <- tryCatch(smooth(r, method = "binormal"), error = function(e) NULL)
  if (is.null(s)) {
    return(rep(NA_real_, 14))
  }
  ci <- confint(s, "auc", scale = "logit")
  ml <- s$binormal
  df <- data.frame(sp = qnorm(r$specificities), se = qnorm(r$sensitivities))
  df <- df[is.finite(df$sp) & is.finite(df$se), ]
  # NA where the points inside the unit square have no least-squares line
  ls <- if (pROC:::binormal_no_ls(df)) c(a = NA_real_, b = NA_real_) else pROC:::binormal_ls(df)
  c(
    a = ml$a, b = ml$b, auc = as.numeric(auc(s)),
    tpf = pnorm(ml$a + ml$b * qnorm(fpf.at)), pa = partial.areas(ml$a, ml$b),
    ls.a = ls[["a"]], ls.b = ls[["b"]],
    se = sqrt(var(s)), covered = ci$lower <= true[["auc"]] && true[["auc"]] <= ci$upper
  )
}
summarize <- function(x, true, published, published.rmse) {
  fitted <- !is.na(x[, 1])
  data.frame(
    true = true, mean = colMeans(x[fitted, , drop = FALSE]), published = published,
    rmse = sqrt(colMeans(sweep(x[fitted, , drop = FALSE], 2, true)^2)), published.rmse = published.rmse
  )
}
```

## Small datasets (D&B Tables 1, 3, 4 and 5)

1000 datasets of 30 negative and 40 positive cases in D&B; 2000 here.

``` r
small <- do.call(rbind, mclapply(seq_len(B), function(i) one(30, 40), mc.cores = cores))
refused <- is.na(small[, 1])
c(refused = mean(refused), rocfit.degenerate = 419 / 1000)
#>           refused rocfit.degenerate 
#>            0.4025            0.4190
```

pROC refuses 40.2% of the datasets; ROCFIT classified 419 of 1000 as
degenerate (D&B Table 1, p. 911).

The parameters and the area (D&B Table 3, p. 911, “Metz nondegenerate
samples (n = 581)”), the TPF at fixed FPFs (Table 4, p. 912) and the
partial areas (Table 5, p. 912), with ROCFIT’s means and RMSEs on its
581 non-degenerate datasets:

``` r
knitr::kable(summarize(small[, 1:10],
  true = c(true, pnorm(a + b * qnorm(fpf.at)), partial.areas(a, b)),
  published = c(1.631, 0.948, 0.869, 0.528, 0.656, 0.785, 0.163, 0.221, 0.238, 0.246),
  published.rmse = c(0.5474, 0.3505, 0.0500, 0.1171, 0.1020, 0.0868, 0.0226, 0.0170, 0.0111, 0.0053)
), digits = 4)
```

|      |   true |   mean | published |   rmse | published.rmse |
|:-----|-------:|-------:|----------:|-------:|---------------:|
| a    | 1.5000 | 1.6317 |     1.631 | 0.5512 |         0.5474 |
| b    | 0.8000 | 0.9380 |     0.948 | 0.3511 |         0.3505 |
| auc  | 0.8793 | 0.8704 |     0.869 | 0.0468 |         0.0500 |
| tpf1 | 0.5730 | 0.5346 |     0.528 | 0.1127 |         0.1171 |
| tpf2 | 0.6825 | 0.6605 |     0.656 | 0.0969 |         0.1020 |
| tpf3 | 0.7958 | 0.7882 |     0.785 | 0.0828 |         0.0868 |
| pa1  | 0.1692 | 0.1637 |     0.163 | 0.0216 |         0.0226 |
| pa2  | 0.2225 | 0.2216 |     0.221 | 0.0161 |         0.0170 |
| pa3  | 0.2398 | 0.2384 |     0.238 | 0.0103 |         0.0111 |
| pa4  | 0.2479 | 0.2466 |     0.246 | 0.0049 |         0.0053 |

The least-squares line on the datasets that have one:

``` r
knitr::kable(summarize(small[, 11:12], true = true[1:2], published = c(NA, NA), published.rmse = c(NA, NA))[, c("true", "mean", "rmse")], digits = 4)
```

|     | true |   mean |   rmse |
|:----|-----:|-------:|-------:|
| a   |  1.5 | 1.7679 | 0.7254 |
| b   |  0.8 | 1.0921 | 0.5640 |

## Large datasets (D&B Table 2)

2000 negative and 2000 positive cases (D&B Table 2, p. 911: 1000
datasets).

``` r
large <- do.call(rbind, mclapply(seq_len(B), function(i) one(2000, 2000), mc.cores = cores))
sum(is.na(large[, 1]))
#> [1] 0
knitr::kable(summarize(large[, 1:3],
  true = true, published = c(1.499, 0.799, 0.879), published.rmse = c(0.0541, 0.0398, 0.0059)
), digits = 4)
```

|     |   true |   mean | published |   rmse | published.rmse |
|:----|-------:|-------:|----------:|-------:|---------------:|
| a   | 1.5000 | 1.5002 |     1.499 | 0.0545 |         0.0541 |
| b   | 0.8000 | 0.8002 |     0.799 | 0.0386 |         0.0398 |
| auc | 0.8793 | 0.8791 |     0.879 | 0.0060 |         0.0059 |

## Standard error of the AUC (delta method)

`var()` and `confint()` of the fit use the delta method: O&M Eq. 6
(p. 1531), with the variances and covariance of $a$ and $b$ from the
inverse of the expected information at the maximum (D&A p. 490), and
`confint(scale = "logit")` computes a normal CI on the logit scale (Pepe
p. 107). The mean and median of the estimated SE are compared with the
empirical SD of the AUC estimates, with the coverage of the 95% CI, on
the datasets fitted above:

``` r
se.table <- function(x) {
  x <- x[!is.na(x[, 1]), , drop = FALSE]
  data.frame(
    datasets = nrow(x), sd = sd(x[, "auc"]), mean.se = mean(x[, "se"]), median.se = median(x[, "se"]),
    coverage = mean(x[, "covered"])
  )
}
knitr::kable(rbind(small = se.table(small), large = se.table(large)), digits = 4)
```

|       | datasets |    sd | mean.se | median.se | coverage |
|:------|---------:|------:|--------:|----------:|---------:|
| small |     1195 | 0.046 |  0.0472 |    0.0471 |   0.9607 |
| large |     2000 | 0.006 |  0.0062 |    0.0062 |   0.9540 |

## Categories of continuous data (MH&S Tables I and II)

The fit of continuous data takes each run of controls or of cases in the
sorted values as a category (MH&S pp. 1036–1037, as LABROC4). MH&S
report the mean and SD of the number of these categories in 3600
datasets of each size (Tables I and II, last column), sampled from the
binormal curve with $a = 1.5$ and $b = 0.85$ (p. 1041), with 50% of
cases (Table I) or 10% of “actually-positive cases” (Table II caption,
$L:K = 1:9$); 2000 datasets of each size here. Table II is simulated
both with 10% and with 90% of cases.

``` r
mhs.a <- 1.5
mhs.b <- 0.85
n.categories <- function(n.controls, n.cases) {
  unlist(mclapply(seq_len(B), function(i) {
    r <- roc(controls = rnorm(n.controls), cases = rnorm(n.cases, mhs.a / mhs.b, 1 / mhs.b), direction = "<", quiet = TRUE)
    length(pROC:::binormal_categories(r)$controls)
  }, mc.cores = cores))
}
sizes <- c(100, 200, 400, 600, 800, 1000)
max.runs <- 0
categories <- function(fraction.cases, published.mean, published.sd) {
  do.call(rbind, lapply(seq_along(sizes), function(i) {
    n.cases <- fraction.cases * sizes[i]
    x <- n.categories(sizes[i] - n.cases, n.cases)
    max.runs <<- max(max.runs, x)
    data.frame(
      cases = n.cases, controls = sizes[i] - n.cases, mean = mean(x), sd = sd(x),
      published.mean = published.mean[i], published.sd = published.sd[i]
    )
  }))
}
table1 <- categories(0.5, c(29.92, 58.52, 115.91, 173.03, 230.45, 282.63), c(5.3, 7.4, 10.3, 12.8, 14.8, 35.1))
table2 <- c(14.77, 28.42, 55.94, 83.12, 110.11, 138.11)
table2.sd <- c(2.8, 4.0, 5.7, 7.0, 8.1, 8.7)
table2.cases10 <- categories(0.1, table2, table2.sd)
table2.cases90 <- categories(0.9, table2, table2.sd)
knitr::kable(table1, digits = 2, caption = "Table I, 50% of cases")
```

| cases | controls |   mean |    sd | published.mean | published.sd |
|------:|---------:|-------:|------:|---------------:|-------------:|
|    50 |       50 |  29.99 |  5.37 |          29.92 |          5.3 |
|   100 |      100 |  58.86 |  7.38 |          58.52 |          7.4 |
|   200 |      200 | 116.76 | 10.61 |         115.91 |         10.3 |
|   300 |      300 | 174.08 | 13.07 |         173.03 |         12.8 |
|   400 |      400 | 231.95 | 15.15 |         230.45 |         14.8 |
|   500 |      500 | 289.09 | 16.61 |         282.63 |         35.1 |

Table I, 50% of cases

``` r
knitr::kable(table2.cases10, digits = 2, caption = "Table II, 10% of cases")
```

| cases | controls |   mean |   sd | published.mean | published.sd |
|------:|---------:|-------:|-----:|---------------:|-------------:|
|    10 |       90 |  13.36 | 3.02 |          14.77 |          2.8 |
|    20 |      180 |  25.45 | 4.23 |          28.42 |          4.0 |
|    40 |      360 |  49.73 | 5.87 |          55.94 |          5.7 |
|    60 |      540 |  73.94 | 7.28 |          83.12 |          7.0 |
|    80 |      720 |  98.33 | 8.46 |         110.11 |          8.1 |
|   100 |      900 | 122.56 | 9.51 |         138.11 |          8.7 |

Table II, 10% of cases

``` r
knitr::kable(table2.cases90, digits = 2, caption = "Table II, 90% of cases")
```

| cases | controls |   mean |   sd | published.mean | published.sd |
|------:|---------:|-------:|-----:|---------------:|-------------:|
|    90 |       10 |  14.71 | 2.71 |          14.77 |          2.8 |
|   180 |       20 |  28.51 | 4.04 |          28.42 |          4.0 |
|   360 |       40 |  55.89 | 5.81 |          55.94 |          5.7 |
|   540 |       60 |  83.49 | 6.99 |          83.12 |          7.0 |
|   720 |       80 | 110.63 | 8.12 |         110.11 |          8.1 |
|   900 |      100 | 138.19 | 9.16 |         138.11 |          8.7 |

Table II, 90% of cases

## Discussion

**Degenerate data.** pROC refuses about as many datasets as ROCFIT
classifies as degenerate (40.2% against 41.9%, 0.9 SE apart). ROCFIT’s
classes of degeneracy are only given in its code (D&B p. 907), and D&B
may have generated the counts at the published operating points rather
than at the cut-points of the curve.

**Small datasets.** On the datasets pROC fits, the means of $a$, $b$,
the area, the TPFs and the partial areas agree with ROCFIT’s on its
non-degenerate datasets within 1.6 SE (counting the simulation error of
both, and the rounding of the published means). With so few cases both
overestimate $a$ and $b$ and slightly underestimate the area. The RMSEs
of $a$, $b$ and the area are within 7% of ROCFIT’s.

**Large datasets.** The means and RMSEs agree with ROCFIT’s.

**Categories of continuous data.** With 50% of cases, the SDs agree up
to 800 cases, and the means are within 0.7% of LABROC4’s, but pROC’s are
higher from 400 cases on (by 2.9 to 3.6 SE). With 1000 cases, LABROC4’s
mean is 2% lower and its SD twice as large. MH&S give no reason for
either, and these datasets are far from the 400 runs above which LABROC4
would use LABROC5 and its 20 categories (pp. 1039–1040; at most 344 runs
here). Table II only matches 90% of cases, where the means are within
2.3 SE; they are 10% to 11% lower than LABROC4’s with 10% of cases, as
the caption says. So the 1:9 data of MH&S appear to have 9 cases per
control.

**Standard error.** The mean SE of the delta method is within 2.6% of
the empirical SD of the AUC estimates, and the coverage of the 95% CI is
0.961 on the small datasets and 0.954 on the large ones.

**Least squares.** The least-squares line, the binormal smoothing of
pROC 1.19 and the start of the fit, overestimates $a$ and $b$ more
(means 1.768 and 1.092), with larger RMSEs (0.725 and 0.564). It is not
a maximum-likelihood estimate: D&A (p. 491) note that an “eyeball” fit
on normal-deviate axes “would not coincide with the fit based upon the
MLE”.
