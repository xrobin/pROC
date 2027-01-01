# Comparison of pROC with other ROC programs

This report compares pROC with the programs that implemented the same
methods before it: the Fortran programs of Charles Metz and colleagues at
the University of Chicago (ROCFIT, LABROC4, INDROC, CORROC2, CLABROC), the
ROC-kit library of the same group, and other programs from the download
page of the Cleveland Clinic's Department of Quantitative Health Sciences
(`delong.for`, PARTAREA, DESIGNROC, OBUMRM, `multivariateRoc.s`). Each
program and pROC were run on the same simulated datasets, and on the
example files of the programs.

No difference was found that is an error in pROC. The differences that
remain come from choices that are listed under
[Differences](#differences).

The report is not generated from code in this package. The numbers below
were obtained on
2026-12-31 with pROC 1.19.9999 (the `develop` branch with the paired fit
at the bound of a correlation), R 4.3.3, gfortran 13.3.0 and OpenJDK 21
on Linux x86-64. The Fortran programs were compiled with gfortran
(`-std=legacy -fno-automatic -finit-local-zero`), after edits to a
declaration, a routine name and a character constant of CORROC2 and
CLABROC, the `OPEN` statements of CLABROC and the input format of
`delong.for`. The ROC-kit library is
compiled: it was called through a wrapper that prints 5 to 7 decimals,
which limits the agreement reported for it.

## Comparisons

| Program | pROC |
|---|---|
| ROCFIT: one curve, rating data | `smooth(method = "binormal")`, `vcov`, `var` |
| LABROC4: one curve, continuous data | same |
| INDROC: two independent curves, rating data | unpaired `roc.test(method = "ml")` and `"metz.kronman"` |
| CORROC2: two paired curves, rating data | paired `roc.test(method = "ml")` |
| CLABROC: two paired curves, continuous data | same |
| ROC-kit library: LabROC (binormal), PropROC (proper) | `smooth(method = "binormal")`, `"proper"`, partial AUC, `coords` |
| `delong.for`, ROC-kit nonparametric functions, `multivariateRoc.s`, OBUMRM | `var`, `cov`, `roc.test` (DeLong, unbiased), `confint(method = "clopper.pearson")` |
| PARTAREA, DESIGNROC | binormal partial AUC, `power.roc.test` |

## Results

"Refuses" means that the program stops with a message instead of fitting
(degenerate data, too few operating points), or, for ROC-kit, returns no
variance. Differences are absolute,
and given as the largest over the datasets unless stated.

### Summary

| Program | Datasets | Both fit | Both refuse | Only pROC fits | Only the program fits | Agreement where both fit |
|---|---|---|---|---|---|---|
| ROCFIT | 593 rating tables | 464 | 126 | 3 | 0 | a, b within 0.002, AUC 2e-4 |
| LABROC4 | 500 continuous | 476 | 22 | 2 | 0 | a, b within 5e-4, AUC 7e-5 |
| INDROC | 300 pairs | 220 | 80 | 0 | 0 | Z within 0.006 on the same categories |
| CORROC2 | 396 paired rating | 285 | 107 | 4 | 0 | Z within 5e-4 on the same categories, 0.005 at the bound |
| CLABROC | 300 paired continuous | 300 | 0 | 0 | 0 | Z within 0.005 on the same categories |
| ROC-kit binormal | 150 | 131 | 11 | 8 | 0 | a, b within 2e-5, AUC 5e-6 (compared at 5 decimals) |
| ROC-kit proper | 70 | 68 | 0 | 2 | 0 | AUC within 5e-4 |

"On the same categories" is explained in
[Differences, 1](#1-categories-of-the-fit).

### One curve

**ROCFIT** (600 simulated tables of 3 to 11 categories, 8 to 400
observations per class; 593 have at least 3 categories).

- The 126 tables that ROCFIT calls degenerate are the 126 that pROC
  refuses.
- ROCFIT does not converge on 3 tables that pROC fits.
- Where pROC merges no category (206 tables): a within 0.0021, b 0.0017,
  AUC 2.0e-4, SE of the AUC 2.4e-4, log-likelihood 1.4e-4. 191 of the 206
  agree within 1.5e-4 on all of these (ROCFIT prints 4 decimals).
- Where pROC merges categories (258 tables): a within 3.3e-4, b 2.4e-4,
  AUC 7e-5, but the SE of the AUC differs by up to 0.018 (median 5e-5,
  99% of the tables within 0.0034). See
  [Differences, 1](#1-categories-of-the-fit).

**LABROC4** (500 simulated datasets of 8 to 320 observations per class,
rounded to 0, 1 or 4 decimals, some log-normal, some with small values
positive).

- Where both fit (476): a within 4.1e-4, b 5.1e-4, their standard errors
  3.7e-4, AUC 7e-5, SE of the AUC 6e-5. The trapezoidal AUC and its
  standard error (`var(method = "hanley.mcneil.exp")` in pROC) are equal
  to the 4 printed decimals.
- LABROC4 fails on 2 datasets that pROC fits: one ends with "DOES NOT
  CONVERGE", and one never ends (stopped after 10 seconds).
- Above 400 truth-state runs, LABROC4 fits 20 categories instead (12
  more datasets of 500 or 800 per class): a differs by up to 0.020, b
  0.028, AUC 0.0068.

**ROC-kit, binormal** (150 datasets of 10 to 250 per class: continuous,
tied or ratings).

- Where both give a result (131): a within 1.4e-5, b 1.7e-5, AUC 5e-6,
  variance of the AUC 6e-8, partial areas over a range of FPF or of TPF
  6e-7.
- pROC refuses 11 datasets. For these, ROC-kit returns parameters (with
  b = 0.0001, 10000 or 0) and −666 as their variances.
- For the 8 fits with an AUC below 0.5, ROC-kit returns a variance of
  the AUC of 0 and no partial area. pROC returns both.
- TPF at a given FPF: within 0.0018. This is the grid of `coords`
  ([Differences, 4](#4-coords-of-fitted-curves)).

**ROC-kit, proper binormal** (the first 70 of these datasets).

- Regular fits (28): d_a within 4.1e-5, c 1.2e-5, AUC 9e-6, variance of
  the AUC 2.4e-7.
- Fits with a flat likelihood (40): AUC within 4.5e-4 and its variance
  3e-6, but d_a differs by up to 0.86 and c by 0.17, and `vcov` is NA in
  pROC ([Differences, 3](#3-vcov-of-proper-fits-with-d_a-near-0)). In
  the dataset with the largest difference, the log-likelihood of the two
  solutions is the same to 6 decimals (−184.457506).
- ROC-kit returns no variance for the 2 other datasets (an AUC of 0.5,
  and perfect performance). pROC returns a variance of the AUC with a
  warning (0 at perfect performance), and NA for `vcov`.

### Two curves

**INDROC** (300 pairs of simulated tables).

- The 80 pairs that INDROC refuses are the 80 that pROC refuses.
- Where pROC merges no category (50 pairs): Z of the area test within
  0.0060, chi-square of the bivariate test 0.021, p-values 0.0023.
  INDROC prints a two-tailed and a one-tailed p-value for Z; the
  comparison used twice the one-tailed value.
- Where pROC merges categories (170 pairs): Z within 0.042, chi-square
  0.63, p-values 0.023.

**CORROC2** (400 simulated pairs of ratings of 3 to 8 categories, 20 to
200 per class, correlations −0.3 to 0.9; 396 have at least 3 categories
in both tests).

- The 107 pairs that CORROC2 refuses are the 107 that pROC refuses.
- CORROC2 fails on 4 pairs that pROC fits (matrix inversion twice, no
  convergence twice). pROC fits every pair that CORROC2 fits; 2 of them
  at the bound of a correlation
  ([Differences, 2](#2-paired-fit-when-a-correlation-has-no-maximum)).
- Where pROC merges no category (157 pairs): the four parameters of the
  curves within 1.6e-4, the correlations 9e-5, the AUCs 5e-5, Z 5e-4 and
  p 1.4e-4. The exception is the one fit at the bound (b 0.0018, Z
  0.0052, p 0.0010).
- Where pROC merges categories (124 pairs): the correlations differ by
  up to 0.28 (95% within 0.09), the AUCs by 0.006, Z by 0.087 (95%
  within 0.042) and p by 0.028.
- 4 other pairs are left out: the p-value could not be read from the
  output of CORROC2.
- pROC warns that the test "can be misleading" for 30 pairs (high
  correlation and few observations; Metz, Herman & Roe 1998, p. 118).

**CLABROC** (300 simulated pairs of continuous values, 20 to 200 per
class).

- pROC on the categories that CLABROC forms (read from its output and
  reproduced for all 300), where pROC merges none (111 pairs): parameters
  within 1.5e-4, AUCs 5e-5, Z 0.0047, p 1.4e-4. Where pROC merges some
  of them (189 pairs): the correlations differ by up to 0.58, Z by 0.17
  and p by 0.085.
- pROC on the raw values, as a user calls it: Z differs by 0.13 in median
  and by up to 0.69, p by up to 0.33, and the decision at 5% in 11 of the
  300 pairs ([Differences, 5](#5-clabroc-on-continuous-data)).

### Nonparametric programs

- **`delong.for`** (150 datasets of 2 to 6 tests): AUCs and covariance
  matrix equal to `var` and `cov` of pROC to the printed digits (4 and 6
  decimals).
- **ROC-kit**, functions `rocZhouAndGatsonis` and `rocGallas` (150
  pairs, 100 with missing values): the AUCs, variances and covariance of
  the first are equal to the DeLong values of pROC, and the variances of
  the second to the `"unbiased"` variances, to machine precision (1e-15).
  The covariance of the second is equal to the `"unbiased"` covariance on
  the 50 complete pairs only: with missing values, `cov(method =
  "unbiased")` uses the patients in both curves, as documented, and
  differs.
- **ROC-kit**, exact binomial interval (all counts for n up to 60):
  within 4.3e-4 of `binom.test`. ROC-kit reports an error for n = 1.
- **`multivariateRoc.s`**: its prostate example (5 readers, chi-square
  6.6417, 2 d.f., p = 0.0361) and 200 simulated datasets with random
  contrasts are equal to `roc.test(list, contrast = )` to machine
  precision.
- **OBUMRM**: the reader-specific AUCs, standard errors and p-values of
  its two example outputs (`formAordin`, `formAcont`) are within 5.3e-5
  of those of pROC (4 printed decimals; one p-value differs by one unit
  of the last). Its multireader analysis has
  no counterpart in pROC.

### Partial area and sample size

- **PARTAREA** (200 binormal curves): its partial area is within 3.1e-4
  of numerical integration; that of pROC within 1.3e-15.
- **DESIGNROC** (137 designs): its sample size divided by that of
  `power.roc.test` is 0.9998 to 1.0004 for the full area, and 0.9955 to
  1.0019 for a partial area. The power at its sample size is within
  0.002.

### Example files of ROC-kit

15 curves (the LABROC example, the two modalities of the ROCKIT example,
6 readers with and without CAD of the LABMRMC example) and 7 pairs.

- Binormal fits: parameters and AUC equal to 5 decimals, SE within 1e-6.
- Proper fits: within 1e-5 for 10 curves; the 5 others have a flat
  likelihood (AUC within 1e-5, different d_a, `vcov` NA in pROC).
- Nonparametric estimates of the 7 pairs, which all have missing values:
  AUCs, DeLong variances and covariance and `"unbiased"` variances equal
  to machine precision; the `"unbiased"` covariance differs, as above
  (reader 2: 0.00216 in pROC, 0.00127 in ROC-kit).
- LABROC4 on the LABROC example gives A = 1.2801 and B = 0.5929, as
  pROC.

## Differences

### 1. Categories of the fit

The programs do not fit the same categories:

| Program | Categories |
|---|---|
| ROCFIT, INDROC, CORROC2 | every rating category, as entered |
| LABROC4 | truth-state runs (neighbouring values of one truth state are one category; Metz, Herman & Shen 1998, p. 1036); above 400 runs, 20 categories, or 10 unless both classes have more than 40 observations (pp. 1039–1040) |
| CLABROC | 10 categories per test, or 20 when both classes have at least 100 observations (header of the program) |
| ROC-kit library | truth-state runs (its user guide), with a maximum of 400 categories passed to the fit |
| pROC | truth-state runs, for ratings as for continuous data, without limit |

**One curve.** Merging the neighbouring categories of one truth state
leaves a, b and the AUC unchanged (within 3.3e-4 of ROCFIT, above); the
log-likelihoods are not comparable (they differ by up to 436). The
variance from the expected information changes. In the table of the
largest difference, pROC with every category reproduces ROCFIT (variance
of a 0.36711 against 0.3671), and with runs it gives the variance that
ROC-kit returns for this table (0.40509). The observed information gives
the same variance both ways (0.38041). It was computed for three tables.

**Two paired curves.** With merged categories, the two correlations are
estimated less precisely. A simulation measures it on ratings on an
8-point scale,
fitted to every category by CORROC2 and to runs by pROC:

| Scenario | RMSE of the correlations, every category | RMSE, runs | Rejection at 5%, every category | Rejection, runs | Decisions that differ |
|---|---|---|---|---|---|
| Equal AUCs, 40 per class, correlation 0.6 | 0.118, 0.118 | 0.125, 0.122 | 4.9% | 4.8% | 5 of 968 |
| AUCs 0.86 and 0.74, 40 per class, 0.6 | 0.118, 0.119 | 0.122, 0.123 | 65.7% | 65.4% | 7 of 921 |
| Equal AUCs, 100 per class, 0.6 | 0.071, 0.076 | 0.074, 0.077 | 5.0% | 5.0% | 0 of 478 |
| Equal AUCs, 40 per class, 0.85 | 0.059, 0.057 | 0.064, 0.062 | 5.5% | 5.4% | 5 of 949 |

The correlations are estimated up to 8% better from every category, and
the test is the same in practice (the two Z statistics have a correlation
of 0.9993 or more and differ by 0.21 at most).

**Decision:** pROC keeps the runs for all data. `roc.test.Rd` says that
the estimates can differ from those of programs that fit every rating
category.

### 2. Paired fit when a correlation has no maximum

The likelihood of the paired model can increase up to a correlation of 1
or −1, and then has no maximum. In the simulation below, this happened
only to controls or cases that no pair orders differently in the two
tests (all 256 groups at the bound), but not to all of them (94 such
groups have a maximum below the bound). CORROC2 and CLABROC hold the
correlations at 0.9999 where they compute the likelihood
(`IF (RHO.GT.0.9999) RHO=0.9999`). pROC stopped with "did not converge".

**Decision:** pROC now also holds the correlations at 0.9999, and warns.
It is what a proper fit already does at perfect performance (the fit is
the limit, with a warning).

A simulation of 600 small datasets (12 to 30 per class, 4 categories,
correlations of 0.9, 0.97 or −0.9):

| Outcome in pROC | Datasets |
|---|---|
| Fitted | 339 |
| Fitted at the bound, with a warning | 199 |
| Degenerate data (refused) | 55 |
| "Did not converge" | 7 |

CORROC2 answers for 151 of the 199 fits at the bound. Z is within 0.03
for 95% of them, and within 0.28 for all. In the dataset of the largest
difference (12 per class), the two fits differ (a of the first curve:
1.57 in pROC, 1.37 in CORROC2) with nearly the same log-likelihood
(−34.642 and −34.644). For the 209 fits below the bound that CORROC2
answers, Z is within 0.14.

Known limits:

- A fit can still stop with "did not converge" (the 7 datasets above).
  In each of them, the last iteration has a correlation between 0.9990
  and 0.99987 in absolute value, below the bound.
- A predictor paired with itself (aSAH's s100b) is fitted at the bound
  with an AUC of 0.746, against 0.733 alone.
- At the bound, the variance is that of the parameters that are
  estimated. CORROC2 inverts the matrix of all the parameters. An earlier
  version of the fix did the same, and stopped on a numerically singular
  matrix for 7 of the 600 datasets. This choice has no published source.

### 3. `vcov` of proper fits with d_a near 0

`vcov()` of a proper fit is NA, with a warning, when the information
matrix is singular: 40 of the 70 simulated datasets, 5 of the 15 example
curves, and aSAH's s100b. 38 of the 40 have a d_a below 0.2: "When the
d_a parameter is sufficiently small, it becomes essentially redundant"
(Pesce & Metz 2007, p. 820). ROC-kit returns variances for these fits.

- The matrix of ROC-kit is close to the pseudo-inverse that Pesce & Metz
  describe (2007, p. 821: the eigenvector of the smallest eigenvalue is
  left out of the inverse). For the 38 fits, its var(c) is within 2% of
  the pseudo-inverse of the information of pROC, and its var(d_a) within
  22% (median 2.5%). The code of the library could not be read.
- pROC uses this pseudo-inverse for the variance of the AUC, which agrees
  with ROC-kit (see above).
- For s100b, the matrix of ROC-kit gives a standard error of 0.09 for
  d_a, but the profile likelihood of d_a is flat from 0 to 0.3 and falls
  by 1.92 (the 95% limit) only near 1.3. Pesce & Metz (p. 821):
  "Estimated variances of the ROC curve parameters themselves were less
  reliable, however", and "relying upon PBM curve parameters to compare
  datasets may be ineffective".

**Decision:** pROC keeps NA.

### 4. `coords` of fitted curves

`coords()` of a smoothed curve interpolates linearly between its `n = 512`
points, which are equally spaced in sensitivity for a binormal curve. On
139 binormal fits,
against the value from a and b:

| Request | Median error | 95% within | Largest |
|---|---|---|---|
| Sensitivity at a specificity of 0.001 to 0.999 | 3e-5 or less | 0.0013 | 0.0014 |
| Specificity at a sensitivity of 0.01 to 0.99 | 2e-5 or less | 0.0002 | 0.0006 |
| Specificity at a sensitivity of 0.995 | 0.0001 | 0.002 | 0.005 |
| Specificity at a sensitivity of 0.999 | 0.0006 | 0.30 | 0.42 |
| Specificity at a sensitivity of 0.001 | 1e-7 | 0.002 | 0.021 |

The error is large only within one step of the grid from the ends of the
curve. The release (1.19.1) does the same, and a larger `n` reduces it.

**Decision:** no change; computing these coordinates from the fitted
parameters is the feature request of issue #270.

### 5. CLABROC on continuous data

CLABROC bins continuous data into 10 or 20 categories per test, and pROC
fits the runs. On the categories of CLABROC the two agree (above); on the
raw values, Z differs by 0.13 in median and the decision at 5% in 11 of
300 pairs. The difference decreases with the sample size (largest
difference of Z: 0.69 with 20 in the smaller class, 0.18 with 200).

**Decision:** no change (as 1).

### Failures of the other programs

For the record, on data that pROC fits:

- LABROC4 does not end on one dataset, and does not converge on another.
- ROCFIT does not converge on 3 tables.
- CORROC2 fails on 4 pairs, and on 3 of the 3600 pairs of the simulation
  of [1](#1-categories-of-the-fit).
- PARTAREA is accurate to 3 decimals only.
- ROC-kit returns a variance of 0 for a binormal AUC below 0.5.

## Not compared

- The SAS programs (`delong_sas.sas`, `rocpower.sas`,
  `Multireader_power.sas`, `create_roc.sas`, `roc_masterpiece.sas`) and
  `rocPlot.s`: no SAS or S-PLUS graphics here.
- The tests of a TPF at a fixed FPF of INDROC, CORROC2 and CLABROC. pROC
  has this test by bootstrap only (`roc.test(method = "specificity")`).
- The multireader analysis of OBUMRM, the programs for clustered data
  (`cluster.for`, `clusterbi.for`) and for a non-binary gold standard
  (`ROC_ORDGOLD.for`, `ROC_CONTGS.for`): no counterpart in pROC.
- ROCKIT, the program of Metz, Herman & Roe (1998), whose "analysis of
  continuous data is based on [...] 'truth-state runs'" (p. 113): it was
  not available. None of the programs compared fits paired data on runs,
  so the paired fit of pROC with merged categories has no reference
  beyond the simulation of [1](#1-categories-of-the-fit).
